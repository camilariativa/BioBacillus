#!/usr/bin/env python3
"""
Interfaz Web Local para BioBacillus v1.2.0 experimental
Permite cargar genomas ensamblados (.fasta / .fna / .gz), configurar parámetros
y ejecutar biobacillus_pipeline_3.py en local con monitoreo en tiempo real.
"""

import os
import json
import sys
import re
import uuid
import threading
import subprocess
from pathlib import Path
from flask import Flask, request, jsonify, render_template_string, send_from_directory

BASE_DIR = Path(__file__).resolve().parent
UPLOAD_DIR = BASE_DIR / "uploads_web"
RUNS_DIR = BASE_DIR / "ejecuciones_web"
REFS_DIR = BASE_DIR / "referencias_bacillus"
PIPELINE_SCRIPT = BASE_DIR / "biobacillus_pipeline_3.py"

UPLOAD_DIR.mkdir(parents=True, exist_ok=True)
RUNS_DIR.mkdir(parents=True, exist_ok=True)

app = Flask(__name__)
app.config["MAX_CONTENT_LENGTH"] = 500 * 1024 * 1024  # Límite 500 MB

# Estado en memoria de las ejecuciones
JOBS = {}

HTML_UI = """<!DOCTYPE html>
<html lang="es" class="bg-slate-950 text-slate-100">
<head>
    <meta charset="UTF-8">
    <title>BioBacillus Web — Lanzador Local</title>
    <script src="https://cdn.tailwindcss.com"></script>
</head>
<body class="min-h-screen flex flex-col justify-between p-6 max-w-4xl mx-auto font-sans">
    <div class="space-y-6">
        <header class="bg-slate-900 border border-slate-800 rounded-2xl p-6 flex justify-between items-center">
            <div>
                <span class="text-xs font-bold uppercase tracking-wider text-emerald-400 bg-emerald-500/10 px-2.5 py-1 rounded">BioBacillus v1.2.0 experimental — Interfaz Local</span>
                <h1 class="text-2xl font-extrabold text-white mt-2">Minería Genómica en <em class="text-emerald-400">Bacillus</em></h1>
                <p class="text-xs text-slate-400 mt-1">Carga tu ensamblaje genómico para ejecutar FastANI, antiSMASH 8.0, BiG-SCAPE 2.0 y ARTS 2.0</p>
            </div>
            <div class="text-right text-xs text-slate-400">
                <p class="font-semibold text-slate-200">UNAL — Sede Medellín</p>
                <p>Modo Servidor Local</p>
            </div>
        </header>

        <form id="uploadForm" class="bg-slate-900 border border-slate-800 rounded-2xl p-6 space-y-5">
            <!-- Zona Drag & Drop -->
            <div id="dropZone" class="border-2 border-dashed border-slate-700 hover:border-emerald-500 rounded-xl p-8 text-center cursor-pointer transition bg-slate-950/50">
                <input type="file" id="genomeFile" name="genome_file" accept=".fasta,.fna,.fa,.gz,.fsa_nt" class="hidden" required>
                <p class="text-sm font-semibold text-slate-200">Arrastra y suelta tu archivo genómico aquí, o <span class="text-emerald-400 underline">haz clic para seleccionarlo</span></p>
                <p class="text-xs text-slate-400 mt-1">Formatos soportados: .fasta, .fna, .fa, .fsa_nt, .gz</p>
                <p id="fileNameDisplay" class="text-xs font-mono text-emerald-400 mt-3 font-bold"></p>
            </div>

            <!-- Parámetros -->
            <div class="grid grid-cols-1 sm:grid-cols-3 gap-4">
                <div>
                    <label class="block text-xs font-semibold text-slate-300 mb-1">Enfoque Biotecnológico</label>
                    <select name="interest" class="w-full bg-slate-950 border border-slate-700 rounded-lg px-3 py-2 text-xs text-slate-200">
                        <option value="antimicrobial" selected>Antimicrobianos (NRPS/PKS/RiPPs)</option>
                        <option value="pgpr">Promoción Vegetal (PGPR)</option>
                        <option value="enzymes">Enzimas y Otros Metabolitos</option>
                        <option value="all">Todos los Clústeres</option>
                    </select>
                </div>
                <div>
                    <label class="block text-xs font-semibold text-slate-300 mb-1">Rigurosidad antiSMASH</label>
                    <select name="strictness" class="w-full bg-slate-950 border border-slate-700 rounded-lg px-3 py-2 text-xs text-slate-200">
                        <option value="relaxed" selected>Relaxed (Recomendado)</option>
                        <option value="strict">Strict</option>
                    </select>
                </div>
                <div>
                    <label class="block text-xs font-semibold text-slate-300 mb-1">Hilos de CPU</label>
                    <input type="number" name="threads" value="8" min="1" max="32" class="w-full bg-slate-950 border border-slate-700 rounded-lg px-3 py-2 text-xs text-slate-200">
                </div>
            </div>

            <div><label class="block text-xs font-semibold text-slate-300 mb-1">Modalidad ARTS</label>
            <select name="arts_mode" class="w-full bg-slate-950 border border-slate-700 rounded-lg px-3 py-2 text-xs text-slate-200">
              <option value="rapido" selected>Rápido (duplicación, proximidad, HMM; sin filogenía)</option>
              <option value="exhaustivo">Exhaustivo (incluye filogenía; QC pendiente)</option>
            </select></div>
            <div><label class="block text-xs font-semibold text-slate-300 mb-1">Organismo confirmado externamente (obligatorio en exhaustivo)</label>
            <input name="arts_orgname" placeholder="Bacillus velezensis" maxlength="120" class="w-full bg-slate-950 border border-slate-700 rounded-lg px-3 py-2 text-xs text-slate-200">
            <p class="text-xs text-slate-400">No inferir el nombre de la referencia más cercana. En modo rápido el nombre es opcional y no activa filogenía.</p></div>
            <button type="submit" id="submitBtn" class="w-full bg-emerald-600 hover:bg-emerald-500 text-white font-bold py-2.5 px-4 rounded-xl text-sm transition shadow-lg shadow-emerald-950">
                Iniciar Análisis Genómico
            </button>
        </form>

        <!-- Consola de Ejecución en Tiempo Real -->
        <section id="consoleSection" class="hidden bg-slate-900 border border-slate-800 rounded-2xl p-6 space-y-4">
            <div class="flex justify-between items-center">
                <div class="flex items-center gap-2">
                    <span id="statusDot" class="h-3 w-3 rounded-full bg-amber-400 animate-pulse"></span>
                    <h2 id="statusText" class="text-sm font-bold text-white">Ejecutando pipeline...</h2>
                </div>
                <div class="flex gap-2"><a id="viewReportBtn" href="#" target="_blank" class="hidden bg-cyan-600 hover:bg-cyan-500 text-white text-xs font-bold px-4 py-2 rounded-lg transition">Abrir HTML &rarr;</a><a id="viewPdfBtn" href="#" target="_blank" class="hidden bg-rose-600 hover:bg-rose-500 text-white text-xs font-bold px-4 py-2 rounded-lg transition">Descargar PDF &darr;</a></div>
            </div>
            <pre id="logOutput" class="bg-slate-950 border border-slate-800 rounded-xl p-4 text-xs font-mono text-slate-300 h-80 overflow-y-auto whitespace-pre-wrap"></pre>
        </section>
    </div>

    <script>
        const dropZone = document.getElementById('dropZone');
        const fileInput = document.getElementById('genomeFile');
        const fileDisplay = document.getElementById('fileNameDisplay');

        dropZone.addEventListener('click', () => fileInput.click());
        dropZone.addEventListener('dragover', (e) => { e.preventDefault(); dropZone.classList.add('border-emerald-500'); });
        dropZone.addEventListener('dragleave', () => dropZone.classList.remove('border-emerald-500'));
        dropZone.addEventListener('drop', (e) => {
            e.preventDefault();
            dropZone.classList.remove('border-emerald-500');
            if (e.dataTransfer.files.length) {
                fileInput.files = e.dataTransfer.files;
                fileDisplay.textContent = "Archivo listo: " + e.dataTransfer.files[0].name;
            }
        });
        fileInput.addEventListener('change', () => {
            if (fileInput.files.length) {
                fileDisplay.textContent = "Archivo listo: " + fileInput.files[0].name;
            }
        });

        document.getElementById('uploadForm').addEventListener('submit', async (e) => {
            e.preventDefault();
            if (!fileInput.files.length) return alert("Por favor adjunta un archivo FASTA/GZ.");

            const btn = document.getElementById('submitBtn');
            btn.disabled = true;
            btn.textContent = "Subiendo archivo e iniciando...";

            const formData = new FormData(e.target);
            const res = await fetch('/run', { method: 'POST', body: formData });
            const data = await res.json();

            if (data.error) {
                alert(data.error);
                btn.disabled = false;
                btn.textContent = "Iniciar Análisis Genómico";
                return;
            }

            document.getElementById('consoleSection').classList.remove('hidden');
            for (const id of ['viewReportBtn','viewPdfBtn']) {
                const link=document.getElementById(id); link.classList.add('hidden'); link.removeAttribute('href');
            }
            document.getElementById('statusText').textContent = 'Ejecutando análisis ' + data.job_id;
            pollJob(data.job_id);
        });

        async function pollJob(jobId) {
            const logBox = document.getElementById('logOutput');
            const statusText = document.getElementById('statusText');
            const statusDot = document.getElementById('statusDot');
            const reportBtn = document.getElementById('viewReportBtn');
            const submitBtn = document.getElementById('submitBtn');

            const interval = setInterval(async () => {
                const res = await fetch('/status/' + jobId);
                const info = await res.json();

                logBox.textContent = info.logs;
                logBox.scrollTop = logBox.scrollHeight;

                if (info.status === 'completed' || info.status === 'partial') {
                    clearInterval(interval);
                    statusDot.className = info.status === "partial" ? "h-3 w-3 rounded-full bg-amber-400" : "h-3 w-3 rounded-full bg-emerald-400";
                    statusText.textContent = info.status === "partial" ? "Informe disponible: integración incompleta; revisa estados y log." : "Integración completada; revisar QC y evidencias.";
                    if (info.taxonomy) {
                        statusText.textContent += ' Identificación provisional: ' + (info.taxonomy.species || 'No determinada');
                    }
                    if (info.functional_profile && Number.isInteger(info.functional_profile.n_regions_with_association)) {
                        statusText.textContent += " | Perfil funcional: " + info.functional_profile.n_regions_with_association + " regiones con asociaciones bibliográficas.";
                    }
                    reportBtn.href = info.report_url;
                    reportBtn.classList.remove('hidden');
                    const pdfBtn = document.getElementById('viewPdfBtn');
                    if (info.pdf_url) {
                        pdfBtn.href = info.pdf_url;
                        pdfBtn.classList.remove('hidden');
                    } else {
                        pdfBtn.classList.add('hidden');
                    }
                    submitBtn.disabled = false;
                    submitBtn.textContent = "Analizar Otro Genoma";
                } else if (info.status === 'failed') {
                    clearInterval(interval);
                    statusDot.className = "h-3 w-3 rounded-full bg-rose-500";
                    statusText.textContent = "Error durante la ejecución (revisa el log)";
                    submitBtn.disabled = false;
                    submitBtn.textContent = "Reintentar Análisis";
                }
            }, 2500);
        }
    </script>
</body>
</html>
"""

def execute_pipeline_worker(job_id: str, input_path: Path, out_dir: Path, interest: str, strictness: str, threads: int, orgname: str = "", arts_mode: str = "rapido"):
    cmd = [
        sys.executable, "-u", str(PIPELINE_SCRIPT),
        "-i", str(input_path),
        "-r", str(REFS_DIR),
        "-o", str(out_dir),
        "--interest", interest,
        "--strictness", strictness,
        "-t", str(threads), "--arts_mode", arts_mode
    ]
    if orgname: cmd += ["--arts_orgname",orgname]
    JOBS[job_id]["logs"] += f"Comando: {' '.join(cmd)}\n\n"

    out_dir.mkdir(parents=True, exist_ok=True)
    with (out_dir / "pipeline_execution.log").open("w",encoding="utf-8") as log:
        log.write(JOBS[job_id]["logs"]); log.flush()
        try:
            with subprocess.Popen(cmd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,bufsize=1,errors="replace") as process:
                for line in process.stdout:
                    JOBS[job_id]["logs"] += line
                    log.write(line); log.flush()
                process.wait()
        except OSError as exc:
            msg=f"Error iniciando pipeline: {exc}\n"
            JOBS[job_id]["logs"]+=msg; log.write(msg)
            JOBS[job_id]["status"]="failed"; return
    if process.returncode == 0 and (out_dir / "Reporte_BioBacillus.html").exists():
        try:
            manifest=json.loads((out_dir / "manifest_run.json").read_text())
            JOBS[job_id]["module_states"]=manifest.get("module_states",{})
            JOBS[job_id]["taxonomy"]=manifest.get("taxonomy",{})
            JOBS[job_id]["functional_profile"]=manifest.get("functional_profile",{})
            complete=manifest.get("integration_complete") is True and (out_dir / "Reporte_BioBacillus.pdf").is_file()
        except (OSError,ValueError):
            complete=False
        JOBS[job_id]["status"] = "completed" if complete else "partial"
        JOBS[job_id]["report_url"] = f"/results/{job_id}/Reporte_BioBacillus.html"
        if (out_dir / "Reporte_BioBacillus.pdf").exists():
            JOBS[job_id]["pdf_url"] = f"/results/{job_id}/Reporte_BioBacillus.pdf"
    else:
        JOBS[job_id]["status"] = "failed"


@app.route("/")
def index():
    return render_template_string(HTML_UI)


@app.route("/run", methods=["POST"])
def run_job():
    if "genome_file" not in request.files:
        return jsonify({"error": "No se adjuntó ningún archivo."}), 400

    file = request.files["genome_file"]
    if not file.filename:
        return jsonify({"error": "Nombre de archivo vacío."}), 400

    arts_mode = request.form.get("arts_mode", "rapido")
    orgname = request.form.get("arts_orgname", "").strip()
    from biobacillus_pipeline_3 import validate_arts_mode
    try:
        arts_mode, orgname = validate_arts_mode(arts_mode, orgname)
        threads = int(request.form.get("threads", 8))
        if not 1 <= threads <= 32: raise ValueError("Hilos entre 1 y 32")
        interest = request.form.get("interest", "antimicrobial")
        strictness = request.form.get("strictness", "relaxed")
        if interest not in ("all","antimicrobial","pgpr","enzymes") or strictness not in ("relaxed","strict"):
            raise ValueError("Parámetros de análisis inválidos")
    except ValueError as exc:
        return jsonify({"error":str(exc)}),400
    job_id = uuid.uuid4().hex[:8]
    safe_name = Path(file.filename).name
    saved_input = UPLOAD_DIR / f"{job_id}_{safe_name}"
    file.save(saved_input)

    out_dir = RUNS_DIR / f"resultado_{job_id}_{Path(safe_name).stem}"

    JOBS[job_id] = {
        "status": "running",
        "logs": f"[INFO] Archivo recibido: {safe_name}\n[INFO] Carpeta de salida: {out_dir}\n",
        "report_url": "", "pdf_url": ""
    }

    t = threading.Thread(
        target=execute_pipeline_worker,
        args=(job_id, saved_input, out_dir, interest, strictness, threads, orgname, arts_mode),
        daemon=True
    )
    t.start()

    return jsonify({"job_id": job_id})


@app.route("/status/<job_id>")
def job_status(job_id):
    job = JOBS.get(job_id)
    if not job:
        return jsonify({"error": "Job no encontrado"}), 404
    return jsonify(job)


@app.route("/results/<job_id>/<path:filename>")
def serve_results(job_id, filename):
    if not re.fullmatch(r"[a-f0-9]{8}",job_id): return "ID inválido",404
    matching_dirs = list(RUNS_DIR.glob(f"resultado_{job_id}_*"))
    if len(matching_dirs)!=1:
        return "Resultados no encontrados", 404
    download_name=f"{job_id}_{filename}" if filename in ("Reporte_BioBacillus.html","Reporte_BioBacillus.pdf") else None
    response=send_from_directory(matching_dirs[0], filename, max_age=0, download_name=download_name)
    response.headers["Cache-Control"]="no-store"
    return response


if __name__ == "__main__":
    print("=" * 60)
    print("  BioBacillus Web Local iniciado en: http://127.0.0.1:5000")
    print("=" * 60)
    app.run(host="127.0.0.1", port=5000, debug=False)
