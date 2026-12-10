#!/usr/bin/env python3
"""
BioBacillus v1.2.0 experimental - Pipeline Bioinformático para Identificación Taxonómica
y Exploración del Potencial Biosintético en el género Bacillus.

Autores: Sebastian Rodríguez Castañeda & Camila Riátiva Alarcón
Asignatura: Fundamentos de Programación para las Ciencias Biológicas
"""

import os
import sys
import gzip
import json
import glob
import shutil
import argparse
import subprocess
import re
from pathlib import Path
import pandas as pd
import numpy as np


# ==============================================================================
# 1. PREPARACIÓN Y VALIDACIÓN DE INTEGRIDAD DEL GENOMA (FASTA / GZIP)
# ==============================================================================
from interpretacion_funcional import build_profile, export_profile, render_html, pdf_flowables

def prepare_fasta_input(input_path: str, output_dir: str) -> str:
    """
    Detecta si el archivo de entrada está comprimido con GZIP (por firma binaria
    o extensión .gz). Si lo está, lo descomprime en output_dir y devuelve la
    ruta del archivo FASTA listo para FastANI, antiSMASH y BLAST+.
    """
    src = Path(input_path)
    if not src.exists():
        raise FileNotFoundError(f"No se encontró el archivo de entrada: {src}")

    # Verifica los primeros 2 bytes (firma mágica de GZIP: 1f 8b)
    with open(src, "rb") as f:
        is_gzipped = f.read(2) == b"\x1f\x8b"

    if not is_gzipped:
        return str(src)

    out_path = Path(output_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    # Limpia extensiones como .fsa_nt.gz o .fna.gz -> nombre_base.fasta
    clean_name = src.name
    for ext in [".gz", ".fsa_nt", ".fna", ".fasta", ".fa"]:
        if clean_name.endswith(ext):
            clean_name = clean_name[: -len(ext)]
    decompressed_file = out_path / f"{clean_name}.fasta"

    print(f"[INFO] Archivo GZIP detectado ({src.name}). Descomprimiendo en {decompressed_file}...")
    with gzip.open(src, "rb") as f_in, open(decompressed_file, "wb") as f_out:
        shutil.copyfileobj(f_in, f_out)

    return str(decompressed_file)


def validate_fasta(fasta_path: Path) -> dict:
    """Valida que el archivo FASTA exista, no esté vacío y contenga nucleótidos válidos."""
    if not fasta_path.exists():
        raise FileNotFoundError(f"No se encontró el archivo FASTA: {fasta_path}")

    headers = []
    seq_lengths = []
    gc_count = 0
    total_bases = 0
    valid_chars = set("ATCGNRYKMSWBDHVatcgnrykmswbdhv")

    current_len = 0
    with open(fasta_path, "r", encoding="utf-8") as fh:
        for line_num, raw_line in enumerate(fh, 1):
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current_len > 0:
                    seq_lengths.append(current_len)
                if not line[1:].split() or (headers and current_len == 0):
                    raise ValueError(f"Encabezado vacío o contig sin secuencia: línea {line_num}")
                header = line[1:].split()[0]
                if header in headers:
                    raise ValueError(f"Identificador FASTA duplicado: {header}")
                headers.append(header)
                current_len = 0
            else:
                if not headers:
                    raise ValueError(f"Formato FASTA inválido en línea {line_num}: secuencia antes de encabezado '>'")
                invalid = set(line) - valid_chars
                if invalid:
                    raise ValueError(f"Caracteres no nucleotídicos detectados en línea {line_num}: {invalid}")
                upper_line = line.upper()
                current_len += len(upper_line)
                total_bases += len(upper_line)
                gc_count += upper_line.count("G") + upper_line.count("C")

        if current_len > 0:
            seq_lengths.append(current_len)

    if not headers or total_bases == 0 or current_len == 0:
        raise ValueError("El archivo FASTA está vacío o no contiene secuencias válidas.")

    # Cálculo de N50
    sorted_lengths = sorted(seq_lengths, reverse=True)
    cum_len = 0
    n50 = 0
    for length in sorted_lengths:
        cum_len += length
        if cum_len >= total_bases / 2:
            n50 = length
            break

    return {
        "file_name": fasta_path.name,
        "contigs": len(headers),
        "total_bp": total_bases,
        "size_mb": round(total_bases / 1e6, 2),
        "gc_percent": round((gc_count / total_bases) * 100, 2),
        "n50_bp": n50,
    }


# ==============================================================================
# 2. EJECUCIÓN DE HERRAMIENTAS EN ENTORNOS CONDA AISLADOS
# ==============================================================================
def run_conda_cmd(env_name: str, cmd_list: list, step_name: str, track_antismash: bool = False):
    """
    Ejecuta un comando dentro de un entorno Conda específico.
    Si track_antismash=True, lee la salida en tiempo real y muestra el porcentaje de progreso.
    """
    full_cmd = ["conda", "run", "--no-capture-output", "-n", env_name] + cmd_list
    print(f"\n[EJECUTANDO - {step_name}] {' '.join(full_cmd)}")

    if not track_antismash:
        result = subprocess.run(full_cmd, capture_output=True, text=True)
        if result.returncode != 0:
            print(f"[ADVERTENCIA / ERROR en {step_name}]:\n{result.stderr}")
            raise RuntimeError(f"Falló la ejecución de {step_name} (código {result.returncode}).")
        return result.stdout

    # Hitos reales del log de antiSMASH mapeados a porcentaje estimado
    milestones = [
        ("importing", 10, "Leyendo genoma FASTA"),
        ("prodigal", 25, "Prediciendo genes (Prodigal)"),
        ("hmmdetection", 45, "Detectando dominios biosintéticos (HMM)"),
        ("knownclusterblast", 65, "Comparando contra MIBiG (KnownClusterBlast)"),
        ("clusterblast", 78, "Ejecutando ClusterBlast general"),
        ("subclusterblast", 85, "Analizando subclusters"),
        ("pfam2go", 92, "Anotando dominios Pfam2GO"),
        ("writing", 97, "Generando archivos JSON/GenBank"),
    ]

    process = subprocess.Popen(
        full_cmd,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        bufsize=1
    )

    current_pct = 5
    current_stage = "Iniciando entorno antiSMASH"
    error_lines = []

    print(f"      [{current_pct:3d}%] {current_stage}...", flush=True)

    for raw_line in process.stdout:
        line = raw_line.strip()
        if not line:
            continue
        error_lines.append(line)
        lower_line = line.lower()

        for keyword, pct, label in milestones:
            if keyword in lower_line and pct > current_pct:
                current_pct = pct
                current_stage = label
                print(f"      [{current_pct:3d}%] {current_stage}...", flush=True)
                break

    process.wait()
    if process.returncode != 0:
        tail_log = "\n".join(error_lines[-20:])
        print(f"[ERROR en {step_name}]:\n{tail_log}")
        raise RuntimeError(f"Falló la ejecución de {step_name} (código {process.returncode}).")

    print("      [100%] antiSMASH completado.", flush=True)
    return ""


def run_fastani(query_fasta: Path, ref_dir: Path, out_dir: Path, threads: int = 4) -> pd.DataFrame:
    """Identificación taxonómica mediante FastANI contra genomas de referencia Bacillus."""
    ref_files = list(ref_dir.glob("*.fna")) + list(ref_dir.glob("*.fasta")) + list(ref_dir.glob("*.fa"))
    if not ref_files:
        raise FileNotFoundError(f"No se encontraron genomas de referencia (.fasta/.fna) en: {ref_dir}")

    ref_list_txt = out_dir / "bacillus_refs_list.txt"
    with open(ref_list_txt, "w", encoding="utf-8") as f:
        for rf in ref_files:
            f.write(str(rf.resolve()) + "\n")

    ani_out = out_dir / "fastani_results.tsv"
    run_conda_cmd(
        "genoma_basico",
        ["fastANI", "-q", str(query_fasta), "--rl", str(ref_list_txt), "-o", str(ani_out), "-t", str(threads)],
        "FastANI (Identificación Taxonómica)"
    )

    cols = ["query", "reference", "ani", "fragments_mapped", "total_fragments"]
    if not ani_out.exists() or ani_out.stat().st_size == 0:
        return pd.DataFrame(columns=cols+["reference_name","alignment_fraction"])

    df_ani = pd.read_csv(ani_out, sep="\t", names=cols)
    df_ani["reference_name"] = df_ani["reference"].apply(lambda x: Path(x).stem)
    df_ani["alignment_fraction"] = np.round((df_ani["fragments_mapped"] / df_ani["total_fragments"]) * 100, 2)
    df_ani = df_ani.sort_values(by="ani", ascending=False).reset_index(drop=True)
    return df_ani


def run_blast_markers(query_fasta: Path, ref_dir: Path, out_dir: Path) -> pd.DataFrame:
    """Alineamiento BLASTn contra genes marcadores o secuencias de referencia de Bacillus."""
    marker_db = ref_dir / "bacillus_markers.fasta"
    blast_out = out_dir / "blast_markers.tsv"
    cols = ["qseqid", "sseqid", "pident", "length", "evalue", "bitscore"]

    if not marker_db.exists():
        print(f"[INFO] No se encontró {marker_db}; omitiendo BLAST de marcadores específicos.")
        return pd.DataFrame(columns=cols)

    run_conda_cmd(
        "genoma_basico",
        [
            "blastn", "-query", str(query_fasta), "-subject", str(marker_db),
            "-outfmt", "6 qseqid sseqid pident length evalue bitscore",
            "-evalue", "1e-10", "-out", str(blast_out)
        ],
        "NCBI BLAST+ (Genes Marcadores)"
    )

    if not blast_out.exists() or blast_out.stat().st_size == 0:
        return pd.DataFrame(columns=cols)

    return pd.read_csv(blast_out, sep="\t", names=cols)


def run_antismash(query_fasta: Path, out_dir: Path, strictness: str = "relaxed", threads: int = 4) -> Path:
    """Detección de BGCs y comparación con MIBiG usando antiSMASH con reporte de progreso."""
    asmash_dir = out_dir / "antismash_out"
    if asmash_dir.exists():
        shutil.rmtree(asmash_dir)

    run_conda_cmd(
        "antismash",
        [
            "antismash", str(query_fasta),
            "--output-dir", str(asmash_dir),
            "--genefinding-tool", "prodigal",
            "--hmmdetection-strictness", strictness,
            "--cb-general", "--cb-knownclusters", "--cb-subclusters",
            "--asf", "--pfam2go",
            "-c", str(threads)
        ],
        "antiSMASH 8.0 + MIBiG",
        track_antismash=True
    )
    return asmash_dir


def run_bigscape(asmash_dir: Path, out_dir: Path, pfam_dir: Path, threads: int = 4) -> Path:
    """Agrupamiento de BGCs en Familias Biosintéticas (GCFs) con BiG-SCAPE 2.0."""
    bigscape_dir = out_dir / "bigscape_out"
    if bigscape_dir.exists():
        shutil.rmtree(bigscape_dir)

    pfam_file = pfam_dir / "Pfam-A.hmm"
    run_conda_cmd(
        "bigscape",
        [
            "bigscape", "cluster",
            "-i", str(asmash_dir),
            "-o", str(bigscape_dir),
            "-p", str(pfam_file),
            "--include-singletons",
            "-c", str(threads)
        ],
        "BiG-SCAPE 2.0 (Familias Biosintéticas)"
    )
    return bigscape_dir


def prepare_arts_gbk(asmash_dir, destination, orgname=None):
    """Copy only: add legacy cluster features with globally unique IDs; verify round trip."""
    from Bio import SeqIO
    from Bio.SeqFeature import SeqFeature
    import hashlib
    gbks=sorted(p for p in Path(asmash_dir).glob("*.gbk") if not re.search(r"\.(?:region|cluster)\d+\.gbk$",p.name,re.I))
    if len(gbks)!=1: raise ValueError("GenBank completo no inequívoco")
    original=gbks[0]; records=list(SeqIO.parse(original,"genbank"))
    if not records: raise ValueError("GenBank vacío")
    regions=parse_antismash_json(Path(asmash_dir)); mapping=[]
    def signature(recs):
        return [(r.id, str(r.seq), [(str(f.location), f.qualifiers) for f in r.features if f.type=="CDS"]) for r in recs]
    original_signature=signature(records)
    if orgname and (not re.fullmatch(r"Bacillus [A-Za-z][A-Za-z0-9 ._-]*",orgname.strip()) or orgname.split()[1].lower().rstrip(".") in {"sp","spp","unknown"}):
        raise ValueError("Nombre confirmado esperado: Bacillus especie [cepa]")
    for i,r in enumerate(records,1):
        if any(f.type.lower()=="cluster" or any("Cluster number:" in n for n in f.qualifiers.get("note",[])) for f in r.features):
            raise ValueError("GenBank ya contiene anotaciones legacy; no duplicar")
        if orgname:
            r.annotations["organism"]=orgname.strip(); r.annotations["source"]=orgname.strip()
        new=[]
        for f in r.features:
            if f.type!="region": continue
            rn=int(f.qualifiers["region_number"][0]); st,en=int(f.location.start),int(f.location.end)
            match=regions[(regions.contig==r.id)&(regions.region_number==rn)&(regions.start==st)&(regions.end==en)]
            if len(match)!=1 or f.location.__class__.__name__=="CompoundLocation": raise ValueError("Región GBK/JSON no inequívoca o circular")
            row=match.iloc[0]; cid=int(row.bgc_id.split("_")[-1]); products=f.qualifiers.get("product",[])
            if not products: raise ValueError("Región sin producto")
            new.append(SeqFeature(location=f.location,type="cluster",qualifiers={"note":[f"Cluster number: {cid}"],"product":list(products)}))
            mapping.append(dict(cluster_id=f"cluster-{cid}",region_key=row.region_key,bgc_id=row.bgc_id,contig=r.id,scaffold=f"scaffold_{i}",start=st,end=en,products=products))
        r.features.extend(new)
    if len(mapping)!=len(regions) or len({x["cluster_id"] for x in mapping})!=len(regions): raise ValueError("Regiones GBK y JSON no coinciden")
    destination=Path(destination); SeqIO.write(records,destination,"genbank")
    roundtrip=list(SeqIO.parse(destination,"genbank"))
    if signature(roundtrip)!=original_signature: raise ValueError("Secuencia o CDS cambiaron al escribir el adaptador")
    result=dict(source=str(original),source_sha256=hashlib.sha256(original.read_bytes()).hexdigest(),adapted_sha256=hashlib.sha256(destination.read_bytes()).hexdigest(),records=len(records),cds=sum(len(x[2]) for x in original_signature),regions=mapping,organism=orgname,coordinate_system="0-based half-open")
    destination.with_suffix(".mapping.json").write_text(json.dumps(result,indent=2,ensure_ascii=False))
    return result


def validate_arts_mode(mode, orgname):
    name = (orgname or "").strip() or None
    if mode not in ("rapido", "exhaustivo"):
        raise ValueError("Modalidad ARTS inválida")
    if name and (len(name)>120 or not re.fullmatch(r"Bacillus [A-Za-z][A-Za-z0-9 ._-]*",name) or len(name.split())<2 or name.lower().split()[1] in ("sp", "sp.", "spp", "spp.", "unknown")):
        raise ValueError("Indique un nombre de especie confirmado, por ejemplo Bacillus velezensis")
    if mode=="exhaustivo" and not name:
        raise ValueError("El análisis exhaustivo requiere identidad de especie confirmada externamente")
    return mode, name


def run_arts(asmash_dir: Path, arts_script: Path, arts_refdir: Path, out_dir: Path, threads: int = 4,
             orgname: str = None, knownhmms: Path = None, arts_mode: str = "rapido") -> Path:
    """Persistent exclusive result directory; never infer provenance from global /tmp."""
    arts_mode, orgname = validate_arts_mode(arts_mode, orgname)
    arts_out = (out_dir / "arts_out").resolve()
    if arts_out.exists():
        raise FileExistsError(f"ARTS: use un directorio de ejecución nuevo; ya existe {arts_out}")
    arts_out.mkdir(parents=True)
    log_path = out_dir / "arts_execution.log"
    status_path = out_dir / "arts_execution.json"
    info = {"status":"no_ejecutado", "result_dir":str(arts_out), "arts_mode":arts_mode, "phylogeny_requested":arts_mode=="exhaustivo", "organism_supplied":orgname}
    def save():
        status_path.write_text(json.dumps(info, indent=2, ensure_ascii=False), encoding="utf-8")
    gbk_files = sorted(p for p in asmash_dir.glob("*.gbk") if not re.search(r"\.(?:region|cluster)\d+\.gbk$",p.name,re.I))
    if len(gbk_files) != 1 or not arts_refdir.is_dir() or not arts_script.is_file():
        info["error"] = "GenBank completo no inequívoco, script o referencias ausentes"
        save(); print("[WARN] ARTS: "+info["error"]); return arts_out
    main_gbk = gbk_files[0].resolve()
    try:
        adapted=out_dir/"arts_compatible.gbk"
        mapping=prepare_arts_gbk(asmash_dir,adapted,orgname)
        info["adapter"]=mapping
    except (ValueError,KeyError,OSError,ImportError) as exc:
        info.update(status="adaptador_fallido",error=str(exc)); save(); print("[WARN] ARTS: "+str(exc)); return arts_out
    import hashlib
    info["input_gbk"] = str(main_gbk)
    info["input_sha256"] = hashlib.sha256(main_gbk.read_bytes()).hexdigest()
    info["script_sha256"] = hashlib.sha256(arts_script.read_bytes()).hexdigest()
    parser_path=arts_script.parent/"parsegbk.py"
    if parser_path.is_file(): info["parser_sha256"]=hashlib.sha256(parser_path.read_bytes()).hexdigest()
    # Official resistance HMM path must actually exist. No synthetic known-target results.
    if knownhmms is None:
        default_hmm = arts_refdir.parent / "knownresistance.hmm"
        knownhmms = default_hmm if default_hmm.is_file() else None
    cmd = ["conda","run","--no-capture-output","-n","arts","python","-u",str(arts_script.resolve()),str(adapted.resolve()),str(arts_refdir.resolve())+"/","-rd",str(arts_out)+"/","-cpu",str(threads),"-opt","kres,phyl" if arts_mode=="exhaustivo" else "kres"]
    info["phylogeny_requested"]=arts_mode=="exhaustivo"
    if arts_mode=="rapido": print("[INFO] ARTS rápido: filogenía no solicitada.")
    if knownhmms is not None and Path(knownhmms).is_file():
        cmd += ["-khmms",str(Path(knownhmms).resolve())]
        info["knownhmms"] = str(Path(knownhmms).resolve())
        info["knownhmms_sha256"] = hashlib.sha256(Path(knownhmms).read_bytes()).hexdigest()
    else:
        info["knownhmms"] = None
        print("[WARN] ARTS: no se localizó HMM de resistencia; criterio no confirmado.")
    info.update(status="en_ejecucion",command=cmd,organism_supplied=orgname)
    save()
    import shlex
    print("[EJECUTANDO ARTS] " + shlex.join(cmd),flush=True)
    try:
        with log_path.open("w",encoding="utf-8") as log:
            log.write(shlex.join(cmd)+"\n"); log.flush()
            with subprocess.Popen(cmd,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,bufsize=1,errors="replace") as proc:
                for line in proc.stdout:
                    log.write(line); log.flush(); print(line,end="",flush=True)
                info["returncode"] = proc.wait()
        tables = list(arts_out.rglob("coretable.json"))
        info["status"] = "exportado" if info["returncode"] == 0 and len(tables)==1 else "fallo_o_salida_incompleta"
        if len(tables)==1:
            info["coretable_sha256"] = hashlib.sha256(tables[0].read_bytes()).hexdigest()
        log_text=log_path.read_text(encoding="utf-8",errors="replace")
        info["success_marker"] = "SUCCESS! job finished" in log_text
        info["matrix_warnings"]=log_text.count("accesing the matrix")
        counts=re.findall(r"Records: (\d+); CDS features: (\d+); Clusters: (\d+)",log_text)
        info["parser_counts"]=list(map(int,counts[-1])) if counts else None
        if not info["success_marker"] or info["parser_counts"] != [mapping["records"],mapping["cds"],len(mapping["regions"])]:
            info["status"]="fallo_o_salida_incompleta"
    except OSError as exc:
        info.update(status="error_ejecucion",error=str(exc))
    save()
    if info["status"] != "exportado":
        print("[WARN] ARTS: no hay salida completa verificable; consulte arts_execution.log.")
    return arts_out


# ==============================================================================
# 3. PARSEO E INTEGRACIÓN DE RESULTADOS (PANDAS / NUMPY)
# ==============================================================================
# v1.2.0 experimental: conservative, auditable integrations.
import re
import math


def metric(value, decimals=1, suffix=""):
    return "N/D" if pd.isna(value) else f"{float(value):.{decimals}f}{suffix}"


def _num(value):
    try:
        result = float(value)
        return result if math.isfinite(result) and 0 <= result <= 100 else np.nan
    except (TypeError, ValueError):
        return np.nan


def _unique_json(asmash_dir):
    candidates = []
    for path in sorted(Path(asmash_dir).glob("*.json")):
        try:
            data = json.loads(path.read_text(encoding="utf-8"))
            if isinstance(data, dict) and isinstance(data.get("records"), list):
                candidates.append((path, data))
        except (ValueError, OSError):
            continue
    if len(candidates) != 1:
        raise ValueError(f"Se esperaba un JSON principal antiSMASH; encontrados {len(candidates)} en {asmash_dir}")
    return candidates[0]


def parse_antismash_json(asmash_dir: Path) -> pd.DataFrame:
    """Una fila por región, todas las coincidencias KCB y datos de área sin pérdida."""
    source, data = _unique_json(asmash_dir)
    rows, hits, areas_raw = [], [], []
    cols = ["bgc_id", "contig", "region_number", "region_key", "start", "end", "length_kb", "cluster_type", "mibig_id", "metabolite_similar", "mibig_similarity_pct", "mibig_status", "mibig_hit_count", "mibig_all_ids", "mibig_all_products", "area_json"]
    seen = set()
    for record in data["records"]:
        contig = str(record["id"])
        if contig in seen:
            raise ValueError(f"Registro antiSMASH duplicado: {contig}")
        seen.add(contig)
        areas = record.get("areas")
        if not isinstance(areas, list):
            raise ValueError(f"Formato de áreas antiSMASH no reconocido: {contig}")
        kcb = record.get("modules", {}).get("antismash.modules.clusterblast", {}).get("knowncluster")
        kcb_valid = isinstance(kcb, dict) and isinstance(kcb.get("results"), list)
        by_region = {}
        if kcb_valid:
            for res in kcb["results"]:
                try:
                    rn = int(res["region_number"])
                    ranking = res["ranking"]
                    if not isinstance(ranking, list) or rn in by_region:
                        raise ValueError("ranking inválido o región repetida")
                    by_region[rn] = ranking
                except (KeyError, TypeError, ValueError):
                    kcb_valid = False
                    break
        local_seen = set()
        for local, area in enumerate(areas, 1):
            rn = int(area.get("region_number", local))
            if rn in local_seen:
                raise ValueError(f"Número de región repetido: {contig}:{rn}")
            local_seen.add(rn)
            start, end = int(area["start"]), int(area["end"])
            if start < 0 or end <= start:
                raise ValueError(f"Coordenadas no lineales o inválidas: {contig}:{rn}; requieren revisión manual")
            key = f"{contig}.region{rn:03d}"
            rid = f"Region_{len(rows)+1:02d}"
            products = area.get("products", [])
            if not isinstance(products, list):
                raise ValueError(f"Productos antiSMASH inválidos: {key}")
            status = "modulo_no_disponible" if kcb is None else "formato_no_reconocido"
            parsed = []
            if kcb_valid and rn in by_region:
                ranking = by_region[rn]
                status = "sin_coincidencias" if not ranking else "con_coincidencias"
                for rank, entry in enumerate(ranking, 1):
                    if not (isinstance(entry, (list, tuple)) and len(entry) >= 2 and isinstance(entry[0], dict) and isinstance(entry[1], dict) and entry[0].get("accession")):
                        status = "formato_parcial"
                        continue
                    ref, score = entry[:2]
                    hit = {"bgc_id": rid, "region_key": key, "rank": rank, "mibig_id": str(ref["accession"]), "product": str(ref.get("description") or "Sin descripción"), "similarity_pct": _num(score.get("similarity")), "raw_json": json.dumps(entry, ensure_ascii=False)}
                    parsed.append(hit)
                    hits.append(hit)
                if status == "con_coincidencias" and any(pd.isna(h["similarity_pct"]) for h in parsed):
                    status = "metrica_parcial_o_ausente"
            elif kcb_valid:
                status = "sin_resultado_de_region"  # not evidence of absence
            top = next((h for h in parsed if h["rank"] == 1), None)
            rows.append(dict(bgc_id=rid, contig=contig, region_number=rn, region_key=key, start=start, end=end,
                length_kb=round((end-start)/1000, 2), cluster_type=" / ".join(map(str, products)) or "other",
                mibig_id=top["mibig_id"] if top else "N/D", metabolite_similar=top["product"] if top else ("Sin coincidencias KCB" if status == "sin_coincidencias" else "No evaluable"),
                mibig_similarity_pct=top["similarity_pct"] if top else np.nan, mibig_status=status,
                mibig_hit_count=len(parsed), mibig_all_ids="; ".join(dict.fromkeys(h["mibig_id"] for h in parsed)),
                mibig_all_products="; ".join(dict.fromkeys(h["product"] for h in parsed)), area_json=json.dumps(area, ensure_ascii=False)))
            areas_raw.append({"bgc_id":rid,"region_key":key,"area":area})
    df = pd.DataFrame(rows, columns=cols)
    df.attrs["mibig_hits"] = hits
    df.attrs["areas_raw"] = areas_raw
    df.attrs["antismash_json"] = str(source)
    df.attrs["antismash_version"] = data.get("version")
    return df


def _norm_col(value):
    return re.sub(r"[^a-z0-9]", "", str(value).lower())


def _region_name(value):
    # Only remove a path and the .gbk suffix. Never use substring matching.
    return re.sub(r"\.(gbk|gbff|gb|genbank)$", "", Path(str(value).strip()).name, flags=re.I)


def parse_bigscape_families(bigscape_dir: Path, df_bgcs: pd.DataFrame) -> pd.DataFrame:
    """Only explicit clustering tables with recognized headers; retain source scope."""
    df = df_bgcs.copy()
    df["gcf_family"] = "N/D"
    df["gcf_status"] = "sin_archivo_clustering"
    df["gcf_source"] = ""
    files = sorted(Path(bigscape_dir).rglob("*clustering*.tsv"))
    mappings, raw = {}, []
    recognized = 0
    for path in files:
        try:
            tab = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
        except (ValueError, OSError):
            continue
        columns = {_norm_col(c): c for c in tab.columns}
        id_col = next((columns[k] for k in ("bgc", "bgcid", "bgcname", "clusterid", "gbk", "gbkname", "recordname", "region") if k in columns), None)
        fam_col = next((columns[k] for k in ("gcf", "gcfid", "family", "familyid", "geneclusterfamily") if k in columns), None)
        if id_col is None or fam_col is None:
            continue
        recognized += 1
        scope = str(path.relative_to(bigscape_dir))
        for _, row in tab.iterrows():
            ident, family = _region_name(row[id_col]), str(row[fam_col]).strip()
            if not ident or not family or family.lower() in {"nan", "n/a", "none", "-"}:
                continue
            mappings.setdefault(ident, set()).add((scope, family))
            raw.append({"region_key_source": ident, "family": family, "source":scope})
    if files:
        df["gcf_status"] = "sin_correspondencia" if recognized else "formato_no_reconocido"
    for idx, row in df.iterrows():
        key = str(row["region_key"])
        matches = mappings.get(key, set())
        if len(matches) == 1:
            scope, fam = next(iter(matches))
            df.at[idx, "gcf_family"] = fam
            df.at[idx, "gcf_source"] = scope
            df.at[idx, "gcf_status"] = "asignada"
        elif len(matches) > 1:
            df.at[idx, "gcf_status"] = "multiples_asignaciones_revisar"
    df.attrs["bigscape_assignments"] = raw
    return df


def _flag(value):
    s = str(value).strip().lower()
    if s in {"yes", "true", "1", "si", "sí"}: return True
    if s in {"no", "false", "0"}: return False
    return None


def _known_flag(value):
    s = str(value).strip().lower()
    if s in {"n/a", "na", "no", "false", "0", "none", "-"}: return False
    if not s or s in {"nan", "unknown"}: return None
    return True  # original field retained; not independent proof of resistance


def arts_log_quality(log):
    return dict(success_marker="SUCCESS! job finished" in log,
                matrix_warnings=log.count("accesing the matrix"),
                phylogeny_quality="pendiente_control_calidad")


def parse_arts_scores(arts_dir: Path, df_bgcs: pd.DataFrame, asmash_dir: Path = None) -> pd.DataFrame:
    """Parse real ARTS JSON. Coordinate overlap is BioBacillus, not native ARTS proximity.
    No composite index until native proximity, resistance and phylogeny quality are validated.
    Coordinates are zero-based half-open, checked against CDS in the original GBK when supplied.
    """
    df = df_bgcs.copy()
    for c in ("arts_hits","arts_score","arts_core_occurrences","arts_overlap_core","arts_overlap_phylogeny"):
        df[c] = np.nan
    df["arts_status"] = "sin_coretable"
    for c in ("arts_duplication","arts_phylogeny","arts_bgc_proximity","arts_known_target"):
        df[c] = pd.NA
    df.attrs.update(arts_details=[],arts_raw_hits=[],arts_parse_warnings=0,arts_native_hits=[],arts_known_hits=[],arts_candidates=[],arts_native_verified=False,arts_phylogeny_requested=None,arts_phylogeny_state="sin_datos",arts_parse_issues=[])
    root = Path(arts_dir)
    df.attrs["arts_source_dir"]=str(root)
    status_file = root.parent / "arts_execution.json"
    if root.name != "arts_out": status_file = root / "arts_execution.json"
    if status_file.is_file():
        try:
            status = json.loads(status_file.read_text())
            df.attrs["arts_execution_status"]=status.get("status")
            df.attrs["arts_confirmed_orgname"]=status.get("organism_supplied") or ""
            df.attrs["arts_phylogeny_requested"]=status.get("phylogeny_requested")
            if status.get("status") != "exportado" or not status.get("success_marker"):
                df["arts_status"] = "ejecucion_no_verificada"; return df
        except (OSError,ValueError):
            df["arts_status"] = "ejecucion_no_verificada"; return df
    tables = sorted(root.rglob("coretable.json"))
    if len(tables)!=1:
        df["arts_status"] = "multiples_coretables" if tables else "solo_TSV_sin_detalle" if list(root.rglob("coretable.tsv")) else "sin_coretable"
        return df
    contigs = set(df["contig"].astype(str))
    cds = None
    if asmash_dir is not None:
        from Bio import SeqIO
        gbks=sorted(p for p in Path(asmash_dir).glob("*.gbk") if not re.search(r"\.(?:region|cluster)\d+\.gbk$",p.name,re.I))
        if len(gbks)!=1:
            df["arts_status"]="GBK_no_inequivoco"; return df
        records=list(SeqIO.parse(str(gbks[0]),"genbank"))
        contigs.update(r.id for r in records)
        cds={(r.id,int(f.location.start),int(f.location.end),f.location.strand) for r in records for f in r.features if f.type=="CDS"}
    def resolve(token):
        if token in contigs: return token
        options=[c for c in contigs if re.sub(r"\.\d+$","",c)==re.sub(r"\.\d+$","",token) and (not re.search(r"\.\d+$",token) or not re.search(r"\.\d+$",c))]
        return options[0] if len(options)==1 else None
    raw_hits=[]; bad=0; seen=set(); issues=[]; phyl_states=[]
    try:
        data=json.loads(tables[0].read_text(encoding="utf-8")); seqs=data["seqs"]; models=data["data"]
        if not isinstance(seqs,dict) or not isinstance(models,list) or not models: raise ValueError("JSON sin modelos")
        bgc_file=tables[0].with_name("bgctable.json")
        native_regions=json.loads(bgc_file.read_text()).get("data",[]) if bgc_file.is_file() else []
        native_available=isinstance(native_regions,list) and bool(native_regions)
        for i,m in enumerate(models,1):
            model=str(m["coregene"]); hits=[str(h) for h in m["hits"]]
            dup=_flag(m["duplicate"]); phyl=_flag(m["phylogeny"])
            phyl_na=str(m["phylogeny"]).strip().lower() in {"n/a", "na"}
            phyl_states.append("no_evaluada" if phyl_na else "evaluada" if phyl is not None else "invalida")
            phylhits=m.get("phylhits",{}); proxhits=m.get("proxhits",[])
            if not isinstance(phylhits,dict) or not isinstance(proxhits,(list,dict)) or dup is None or (phyl is None and not phyl_na) or not hits or (phyl is True and not phylhits) or (phyl is not True and bool(phylhits)) or (df.attrs.get("arts_phylogeny_requested") is False and phyl is not None) or (isinstance(proxhits,list) and bool(proxhits)):
                bad+=1; issues.append({"model":model,"reason":"criterios_o_estructura_invalidos","phylogeny_raw":m.get("phylogeny")}); continue
            if not set(phylhits).issubset(hits) or not set(map(str,proxhits)).issubset(hits):
                bad+=1; issues.append({"model":model,"reason":"referencias_de_hits_invalidas"}); continue
            for h in hits:
                v=seqs[h]; start,end,strand=map(int,v[3:6]); entry=str(v[6]); token=entry.split()[0]; c=resolve(token)
                loc=re.search(r"\|loc\|\s*(\d+)\s+(\d+)\s+(-?1)",entry)
                if (h in seen or str(v[0])!=h or str(v[1])!=model or c is None or start<0 or end<=start or strand not in (-1,1) or not loc or tuple(map(int,loc.groups()))!=(start,end,strand) or (cds is not None and (c,start,end,strand) not in cds)):
                    bad+=1; issues.append({"model":model,"hit_id":h,"reason":"CDS_o_coordenadas_no_verificables"}); continue
                seen.add(h)
                raw_hits.append(dict(core_row=i,scaffold=str(v[2]),native_proximity_raw=json.dumps(proxhits.get(h,[]) if isinstance(proxhits,dict) else [],ensure_ascii=False),model_id=model,description=m.get("description",""),hit_id=h,contig=c,source_contig=token,start=start,end=end,strand=strand,
                    duplication=dup,duplication_scope="modelo",phylogeny=(None if phyl_na else h in phylhits),phylogeny_model=phyl,phylogeny_state="no_evaluada" if phyl_na else "positiva_QC_pendiente" if h in phylhits else "no_reportada",
                    bgc_proximity=(h in set(map(str,proxhits))) if native_available else None,
                    known_target=None,known_target_model_raw=m.get("known_hit"),
                    raw_entry=entry,raw_model_json=json.dumps(m,ensure_ascii=False),phylogeny_raw=json.dumps(phylhits.get(h,[]),ensure_ascii=False)))
        missing=set(seqs)-seen
        bad+=len(missing)
        if missing: issues.append({"reason":"ocurrencias_no_recuperadas","hit_ids":sorted(missing)})
        if set(phyl_states)=={"no_evaluada"}: df.attrs["arts_phylogeny_state"]="no_evaluada"
        elif set(phyl_states)=={"evaluada"}: df.attrs["arts_phylogeny_state"]="evaluada_QC_pendiente"
        else: df.attrs["arts_phylogeny_state"]="parcial_o_invalida"
        if df.attrs.get("arts_phylogeny_requested") is True and "no_evaluada" in phyl_states:
            issues.append({"reason":"filogenia_solicitada_pero_no_evaluada"})
            df.attrs["arts_phylogeny_state"]="solicitada_incompleta"
    except (OSError,ValueError,TypeError,KeyError,IndexError,AttributeError) as e:
        print(f"[WARN] ARTS JSON: {e}")
        df["arts_status"]="formato_JSON_no_reconocido"
        df.attrs["arts_parse_issues"]=[{"reason":"formato_JSON_no_reconocido","error":str(e)}]
        df.attrs["arts_parse_warnings"]=None
        return df
    details=[]
    for idx,r in df.iterrows():
        local=[]; st,en=int(r["start"]),int(r["end"])
        for h in raw_hits:
            if h["contig"]!=r["contig"]: continue
            distance=max(st-h["end"],h["start"]-en,0)
            if distance>5000: continue
            overlap=h["start"]<en and h["end"]>st
            detail=dict(bgc_id=r["bgc_id"],region_key=r["region_key"],distance_bp=distance,overlaps_region=overlap,**h)
            details.append(detail); local.append(detail)
        if bad:
            df.at[idx,"arts_status"]="parseo_parcial_no_puntuar"; continue
        df.at[idx,"arts_status"]="evidencia_parcial" if native_available else "sin_BGC_nativos"
        df.at[idx,"arts_core_occurrences"]=len(local)
        df.at[idx,"arts_overlap_core"]=sum(h["overlaps_region"] for h in local)
        df.at[idx,"arts_overlap_phylogeny"]=sum(h["overlaps_region"] and h["phylogeny"] is True for h in local)
        df.at[idx,"arts_hits"]=sum(h["duplication"] is True or h["phylogeny"] is True for h in local)
        df.at[idx,"arts_duplication"]=any(h["duplication"] for h in local)
        df.at[idx,"arts_phylogeny"]=any(h["phylogeny"] is True for h in local)
        
    if df.attrs.get("arts_phylogeny_state") != "evaluada_QC_pendiente":
        # Never turn omitted/partial phylogeny into a negative regional result.
        for idx,r in df.iterrows():
            local=[h for h in details if h["bgc_id"]==r["bgc_id"]]
            if not any(h["phylogeny"] is True for h in local): df.at[idx,"arts_phylogeny"]=pd.NA
            df.at[idx,"arts_overlap_phylogeny"]=np.nan
    df.attrs["arts_parse_issues"]=issues
    df.attrs.update(arts_details=details,arts_raw_hits=raw_hits,arts_parse_warnings=bad,arts_native_bgc_available=native_available,
                    arts_cds_verified=cds is not None)
    if native_available and not bad:
        try:
            integrate_native_arts(df,tables[0].parent,records if cds is not None else None)
        except (OSError,ValueError,KeyError,TypeError,IndexError,AttributeError) as exc:
            df["arts_status"]="BGC_nativo_no_verificado"; df.attrs["arts_native_error"]=str(exc)
            print("[WARN] ARTS nativo: "+str(exc))
    return df


def integrate_native_arts(df, table_dir, records):
    """Validate native region ID, scaffold, intervals, CDS and hit IDs independently.
    known HMM occurrence is not automatically a known target or self-resistance.
    """
    if records is None: raise ValueError("GenBank original requerido para verificar scaffolds")
    scaffolds={f"scaffold_{i}":r.id for i,r in enumerate(records,1)}
    cds={(r.id,int(f.location.start),int(f.location.end),f.location.strand) for r in records for f in r.features if f.type=="CDS"}
    core={h["hit_id"]:h for h in df.attrs["arts_raw_hits"]}
    for h in core.values():
        if scaffolds.get(h["scaffold"])!=h["contig"]: raise ValueError("Scaffold core no corresponde al GenBank")
    data=json.loads((table_dir/"bgctable.json").read_text())["data"]
    known_file=table_dir/"knownhits.json"; known=[]; known_by_id={}
    if known_file.is_file():
        kd=json.loads(known_file.read_text()); seen=set()
        summary_keys={(str(row[2]),str(row[0])) for row in kd["data"]}
        if len(summary_keys)!=len(kd["data"]): raise ValueError("Resumen HMM duplicado")
        per_model=[row for model,entries in kd.items() if model not in ("data","seqs") for row in entries.values()]
        for row in per_model:
            model,desc,hid,evalue,bits,entry=row; hid=str(hid); model=str(model)
            v=kd["seqs"][hid]; sc=str(v[2]); st,en,strand=map(int,v[3:6]); c=scaffolds.get(sc)
            loc=re.search(r"\|loc\|(\d+)_(\d+)_(-?1)$",entry)
            if (hid,model) in seen or str(v[0])!=hid or kd[model].get(hid)!=row or not loc or tuple(map(int,loc.groups()))!=(st,en,strand) or (c,st,en,strand) not in cds: raise ValueError("Hit HMM no verificable")
            seen.add((hid,model)); d=dict(hit_id=hid,hmm_id=model,description=desc,contig=c,scaffold=sc,start=st,end=en,strand=strand,evalue=evalue,bitscore=bits,raw_entry=entry,seqs_model_raw=str(v[1]),in_summary_data=(hid,model) in summary_keys)
            known.append(d); known_by_id[(hid,model)]=d
        if not summary_keys.issubset(known_by_id): raise ValueError("Resumen HMM no coincide con tablas por modelo")
    native=[]; candidates=[]; seen_regions=set(); seen_core=set(); counts={}
    for row in data:
        cid,kind,sc,loc,ncore,nother,hits=row; st,en=map(int,loc.split(" - ")); c=scaffolds.get(sc)
        rid=f"Region_{int(cid.split('-')[-1]):02d}"
        match=df[(df.bgc_id==rid)&(df.contig==c)&(df.start==st)&(df.end==en)]
        if len(match)!=1 or rid in seen_regions: raise ValueError("Región ARTS no corresponde a antiSMASH: "+cid)
        seen_regions.add(rid); region=match.iloc[0]; nc=no=0; used=set()
        for hit in hits:
            hid,model,a,b,typ,desc,func=hit; hid=str(hid); model=str(model); a,b=int(a),int(b)
            if (hid,model,typ) in used or not (a<en and b>st): raise ValueError("Asociación nativa duplicada o fuera de región")
            used.add((hid,model,typ)); base=dict(bgc_id=rid,region_key=region.region_key,cluster_id=cid,contig=c,hit_id=hid,model_id=model,start=a,end=b,hit_type=typ,description=desc,function=func)
            if typ=="Core":
                h=core[hid]; prox=json.loads(h["native_proximity_raw"])
                if (h["model_id"],h["contig"],h["start"],h["end"])!=(model,c,a,b) or not prox or (str(prox[0]),str(prox[2]),int(prox[3]),int(prox[4]),int(prox[5]),int(prox[6]))!=(cid.split('-')[-1],sc,st,en,a,b): raise ValueError("Core/proxhits incoherentes")
                seen_core.add(hid); nc+=1
                base.update(duplication_model=h["duplication"],phylogeny_occurrence=h["phylogeny"],phylogeny_state=h["phylogeny_state"],known_target_model_raw=h["known_target_model_raw"],native_proximity=True)
                if h["duplication"] is True or h["phylogeny"] is True: candidates.append(base.copy())
            elif typ=="ResModel":
                h=known_by_id[(hid,model)]
                if (h["contig"],h["start"],h["end"])!=(c,a,b): raise ValueError("HMM regional no coincide")
                base.update(evalue=h["evalue"],bitscore=h["bitscore"]); no+=1
            else: raise ValueError("Tipo de asociación no reconocido: "+typ)
            native.append(base)
        if (nc,no)!=(int(ncore),int(nother)): raise ValueError("Conteos ARTS incoherentes")
        counts[rid]=(nc,no)
    if len(seen_regions)!=len(df) or seen_core!={h["hit_id"] for h in core.values() if h["bgc_proximity"]}: raise ValueError("Cobertura incompleta de regiones/proxhits")
    for idx,r in df.iterrows():
        nc,no=counts[r.bgc_id]; df.at[idx,"arts_native_core"]=nc; df.at[idx,"arts_native_resmodel"]=no if known_file.is_file() else np.nan
        df.at[idx,"arts_native_candidates"]=sum(h["bgc_id"]==r.bgc_id for h in candidates)
        df.at[idx,"arts_bgc_proximity"]=bool(nc)
        df.at[idx,"arts_status"]="nativo_verificado_sin_puntaje"
    df.attrs.update(arts_native_hits=native,arts_known_hits=known,arts_candidates=candidates,arts_native_verified=True,arts_known_available=known_file.is_file(),arts_known_summary_count=sum(h["in_summary_data"] for h in known))


def prioritize_bgcs(df_bgcs: pd.DataFrame, interest: str = "antimicrobial") -> pd.DataFrame:
    """Experimental heuristic, separate components; no score if evidence incomplete."""
    df = df_bgcs.copy()
    kw = {"antimicrobial":["nrps","pks","lanthipeptide","bacteriocin","lassopeptide","sactipeptide","ripp"],"pgpr":["siderophore","nrp-metallophore","nrps","terpene","indole","ectoine"],"enzymes":["ripp","other","terpene"]}
    if interest not in (*kw,"all"):
        raise ValueError(f"Enfoque no válido: {interest}")
    df["priority_score"] = np.nan
    df["priority_label"] = "No evaluable"
    df["interest_match"] = False
    df["mibig_low_match"] = pd.NA
    for i,r in df.iterrows():
        match = interest == "all" or any(k in str(r["cluster_type"]).lower() for k in kw.get(interest,[]))
        df.at[i,"interest_match"] = match
        status = r.get("mibig_status")
        sim = r["mibig_similarity_pct"]
        # Compare the top hit only for a numeric priority; no-hit is a separate explicit status.
        if status == "sin_coincidencias": low = True
        elif status == "con_coincidencias" and pd.notna(sim): low = float(sim)<50
        else: continue
        df.at[i,"mibig_low_match"] = low
    return df.sort_values("priority_score",ascending=False,na_position="last").reset_index(drop=True)


TYPE_PANEL={"GCF_000196735.1":"Bacillus amyloliquefaciens", "GCF_001267695.1":"Bacillus velezensis", "GCF_000262045.1":"Bacillus siamensis"}

def type_panel_results(df_ani):
    rows=[]
    for accession,species in TYPE_PANEL.items():
        base=accession.split(".")[0]
        names=df_ani.get("reference_name",pd.Series(dtype=str,index=df_ani.index)).astype(str)
        pattern=r"(?<![A-Za-z0-9])("+re.escape(base)+r"(?:\.\d+)?)(?![A-Za-z0-9.])"
        found=names.str.extract(pattern,expand=False)
        hits=df_ani[found.notna()]
        row=dict(accession=accession,species=species,ani=None,af=None,status="sin_resultado",reference_name=None,accession_observed=None,version_status="sin_resultado")
        if len(hits)==1:
            r=hits.iloc[0]; observed=found[found.notna()].iloc[0]
            row.update(reference_name=str(r.reference_name),accession_observed=observed)
            if observed not in (base,accession):
                row.update(status="version_distinta_revisar",version_status="distinta")
            else:
                ani=_num(r.ani); af=_num(r.alignment_fraction)
                if pd.notna(ani) and pd.notna(af) and 0<=ani<=100 and 0<=af<=100:
                    row.update(ani=float(ani),af=float(af),status="compatible" if ani>=95 and af>=65 else "no_supera_umbrales",version_status="exacta" if observed==accession else "sin_version_verificar")
                else: row.update(status="metrica_invalida")
        elif len(hits)>1: row.update(status="duplicado",version_status="ambiguo")
        rows.append(row)
    return rows


def reference_species_label(name):
    """Label from local filename, not an independent taxonomic assertion."""
    m=re.search(r"(?:^|[_ /])Bacillus[_ ]+([a-z]+)(?=[_ .]|$)", str(name))
    return "Bacillus "+m.group(1) if m and m.group(1) not in ("sp", "spp", "bacterium") else None


def taxonomy_result(df_ani):
    """Conservative assignment within the three-reference panel; retain raw labels."""
    panel=type_panel_results(df_ani)
    compatible=[r for r in panel if r["status"]=="compatible"]
    complete=all(r["ani"] is not None for r in panel)
    result=dict(species=None, status="panel_incompleto", ani=None, af=None, accession=None,
                reference_name=None, panel=panel, panel_complete=complete, best_reference=None,
                discordant_references=[], warnings=[])
    valid=[]
    for _, r in df_ani.iterrows():
        ani=_num(r.get("ani")); af=_num(r.get("alignment_fraction"))
        if pd.notna(ani) and pd.notna(af) and 0<=ani<=100 and 0<=af<=100:
            name=str(r.get("reference_name", ""))
            valid.append(dict(reference_name=name, label_species=reference_species_label(name), ani=float(ani), af=float(af)))
    valid.sort(key=lambda r: (-r['ani'], -r['af'], r['reference_name']))
    if valid: result['best_reference']=valid[0]
    if not valid: result['status']='sin_resultados'
    elif len(compatible)>1: result['status']='ambigua'
    elif complete and len(compatible)==1:
        r=compatible[0]
        result.update(species=r['species'],status='provisional_panel',ani=r['ani'],af=r['af'],accession=r['accession'],reference_name=r['reference_name'])
        result['discordant_references']=[x for x in valid if x['ani']>=95 and x['af']>=65 and x['label_species'] and x['label_species']!=r['species']]
    elif complete: result['status']='sin_compatibilidad_panel'
    elif not any(r['ani']>=95 and r['af']>=65 for r in valid): result['status']='sin_referencia_compatible'
    if any(t['version_status']=='sin_version_verificar' for t in panel):
        result['warnings'].append('Al menos una referencia no incluye versión de accesión; verificar procedencia.')
    if result['discordant_references']:
        result['warnings'].append('Discrepancia de etiquetas de referencia: '+', '.join(x['reference_name'].replace('_',' ') for x in result['discordant_references'])+'. Requiere auditoría; no implica reclasificación automática.')
    if not complete: result['warnings'].append('Panel incompleto o no verificable; no se asigna especie automáticamente.')
    return result


def taxonomic_summary(df_ani):
    t=taxonomy_result(df_ani)
    if t['species']:
        msg=f"Asignación provisional dentro del panel de tres cepas tipo: {t['species']} (ANI {t['ani']:.2f}%, AF {t['af']:.2f}%). No excluye especies fuera del panel."
    elif t['status']=='ambigua': msg='Asignación ambigua: varias cepas tipo compatibles; identificación no determinada.'
    elif t['status']=='sin_compatibilidad_panel': msg='Ninguna de las tres cepas tipo del panel supera ambos umbrales; identificación no determinada dentro de este panel.'
    elif t['status']=='sin_resultados': msg='Sin resultados FastANI; identificación no determinada.'
    elif t['status']=='sin_referencia_compatible': msg='Ninguna referencia supera simultáneamente ANI 95% y AF 65%; identificación no determinada.'
    else:
        msg='Identificación no determinada: panel incompleto. La etiqueta de la referencia más cercana no es una identificación.'
        labels={reference_species_label(n) for n in df_ani.loc[(df_ani['ani']>=95)&(df_ani['alignment_fraction']>=65),'reference_name']} - {None}
        if len(labels)>1: msg+=' Comparación general ambigua entre etiquetas: '+', '.join(sorted(labels))+'.'
    return msg+' '+ ' '.join(t['warnings']) if t['warnings'] else msg


def export_taxonomy(out_dir, df_ani):
    t=taxonomy_result(df_ani)
    out=Path(out_dir)
    (out/'identificacion_taxonomica.json').write_text(json.dumps(t,indent=2,ensure_ascii=False),encoding='utf-8')
    pd.DataFrame(t['discordant_references'],columns=['reference_name','label_species','ani','af']).to_csv(out/'fastani_etiquetas_discrepantes.csv',index=False)
    return t


def observed_versions(df, bigscape_dir):
    versions={"antiSMASH":df.attrs.get("antismash_version"),"BiG-SCAPE":None,"FastANI":None,"ARTS":None}
    vals=set()
    for p in Path(bigscape_dir).glob("*.log"):
        vals.update(re.findall(r"Starting BiG-SCAPE ([0-9.]+) cluster run",p.read_text(errors="replace")))
    if len(vals)==1: versions["BiG-SCAPE"]=next(iter(vals))
    return versions


def module_states(df_ani, df):
    """Integration status, not proof of biological correctness."""
    def all_status(column, accepted):
        return column in df and bool(df[column].isin(accepted).all())
    a=df.attrs
    if a.get("arts_native_verified"):
        arts="verificado" if a.get("arts_known_available") else "parcial_HMM_no_disponible"
        if a.get("arts_phylogeny_state") in {"solicitada_incompleta","parcial_o_invalida"}: arts="parcial_filogenia"
    else: arts="parcial" if a.get("arts_raw_hits") else "sin_evidencia_verificada"
    return {"FastANI":"resultados_disponibles" if not df_ani.empty else "sin_resultados",
            "antiSMASH":"regiones_recuperadas" if len(df) else "sin_regiones",
            "MIBiG":"verificado" if all_status("mibig_status",["con_coincidencias","sin_coincidencias"]) else "parcial",
            "BiG-SCAPE":"verificado" if all_status("gcf_status",["asignada"]) else "parcial",
            "ARTS_ejecucion":a.get("arts_execution_status","sin_estado_de_ejecucion"),
            "ARTS_integracion":arts,
            "ARTS_filogenia":a.get("arts_phylogeny_state","sin_datos"),
            "ARTS_organismo":a.get("arts_confirmed_orgname") or "no_suministrado",
            "priorizacion":"suspendida"}


def integration_complete(states):
    return (states.get("FastANI")=="resultados_disponibles" and states.get("antiSMASH") in {"regiones_recuperadas","sin_regiones"}
            and states.get("MIBiG")=="verificado" and states.get("BiG-SCAPE")=="verificado"
            and states.get("ARTS_integracion")=="verificado")


def phylogeny_label(value):
    if value is None or pd.isna(value): return "No evaluada"
    return "Sí (QC pendiente)" if value else "No reportado"


def export_evidence(out_dir, df):
    """Save long-format results independently of aggregate report."""
    specs = [("mibig_hits","mibig_hits_detalle.csv",["bgc_id","region_key","rank","mibig_id","product","similarity_pct","raw_json"]),
             ("bigscape_assignments","bigscape_asignaciones_detalle.csv",["region_key_source","family","source"]),
             ("arts_details","arts_asociaciones_detalle.csv",["bgc_id","region_key","distance_bp","overlaps_region","core_row","scaffold","native_proximity_raw","model_id","description","hit_id","contig","source_contig","start","end","strand","duplication","duplication_scope","phylogeny","phylogeny_model","phylogeny_state","bgc_proximity","known_target","known_target_model_raw","raw_entry","raw_model_json","phylogeny_raw"]),
             ("arts_raw_hits","arts_hits_originales.csv",["core_row","scaffold","native_proximity_raw","model_id","description","hit_id","contig","source_contig","start","end","strand","duplication","duplication_scope","phylogeny","phylogeny_model","phylogeny_state","bgc_proximity","known_target","known_target_model_raw","raw_entry","raw_model_json","phylogeny_raw"])]
    for attr,name,columns in specs:
        pd.DataFrame(df.attrs.get(attr,[]),columns=columns).to_csv(Path(out_dir)/name,index=False)
    for attr,name in [("arts_native_hits","arts_asociaciones_nativas.csv"),("arts_known_hits","arts_modelos_resistencia.csv"),("arts_candidates","arts_candidatos_multicriterio.csv")]:
        pd.DataFrame(df.attrs.get(attr,[]),columns=None if df.attrs.get(attr) else ["bgc_id","hit_id","model_id","status"]).to_csv(Path(out_dir)/name,index=False)
    (Path(out_dir)/"arts_parse_issues.json").write_text(json.dumps(df.attrs.get("arts_parse_issues",[]),ensure_ascii=False,indent=2),encoding="utf-8")
    (Path(out_dir)/"antismash_areas.json").write_text(json.dumps(df.attrs.get("areas_raw",[]),ensure_ascii=False,indent=2),encoding="utf-8")


# ==============================================================================
# 4. GENERACIÓN DEL REPORTE HTML INTERACTIVO (ESTILO BIOBACILLUS)
# ==============================================================================


def render_analytics_charts_b64(df_ani: pd.DataFrame, df_bgcs: pd.DataFrame, fasta_path: Path = None) -> dict:
    import io, base64, re
    import numpy as np
    charts = {"ani": "", "type_panel": "", "matrix": "", "contigs": ""}
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        import matplotlib.patches as mpatches
        from Bio import SeqIO
    except ImportError:
        return charts

    bg_fig, bg_ax, txt_main, txt_sub, grid_col = "#ffffff", "#f8fafc", "#0f172a", "#475569", "#e2e8f0"

    # 1. GRÁFICA FASTANI (Identificando correctamente la columna de referencia)
    if df_ani is not None and not df_ani.empty:
        df_top = df_ani.head(10).iloc[::-1].copy()
        ref_col = "reference_name"
        ani_col = "ani"

        def clean_ref_name(val):
            name = Path(str(val)).name
            name = re.sub(r"\.(fna|fasta|fa|gz)$", "", name, flags=re.IGNORECASE)
            name = re.sub(r"^GCF_\d+\.\d+_|^GCA_\d+\.\d+_", "", name)
            return name.replace("_", " ")[:44]

        labels = [clean_ref_name(x) for x in df_top[ref_col]]
        # Evitar etiquetas idénticas en matplotlib
        seen = {}
        unique_labels = []
        for lbl in labels:
            if lbl in seen:
                seen[lbl] += 1
                unique_labels.append(f"{lbl} ({seen[lbl]})")
            else:
                seen[lbl] = 1
                unique_labels.append(lbl)

        vals = df_top[ani_col].astype(float).tolist()
        colors = ["#0d9488" if v >= 95.0 else "#64748b" for v in vals]

        fig, ax = plt.subplots(figsize=(9.2, 4.4), dpi=160)
        fig.patch.set_facecolor(bg_fig)
        ax.set_facecolor(bg_ax)
        ax.grid(axis="x", color=grid_col, linestyle="-", linewidth=0.8, zorder=0)
        bars = ax.barh(unique_labels, vals, color=colors, height=0.6, zorder=3)
        ax.axvline(95.0, color="#d97706", linestyle="--", linewidth=1.5, zorder=4, label="Referencia orientativa (95% ANI)")

        min_v = max(70.0, min(vals) - 2.0)
        ax.set_xlim(min_v, 101.2)
        for bar, v in zip(bars, vals):
            ax.text(v + 0.15, bar.get_y() + bar.get_height()/2, f"{v:.2f}%", va="center", color=txt_main, fontsize=8, fontweight="bold")

        ax.set_title("Similitud global (Top 10) — etiquetas originales, no identificación", color=txt_main, fontsize=10.5, fontweight="bold", loc="left", pad=12)
        ax.set_xlabel("Identidad Nucleotídica Promedio — ANI (%)", color=txt_sub, fontsize=8.5, fontweight="bold")
        ax.tick_params(colors=txt_main, labelsize=8)
        ax.legend(loc="lower right", facecolor=bg_fig, edgecolor="#cbd5e1", labelcolor=txt_main, fontsize=8)
        for sp in ["top", "right"]: ax.spines[sp].set_visible(False)
        ax.spines["left"].set_color("#94a3b8")
        ax.spines["bottom"].set_color("#94a3b8")

        buf = io.BytesIO()
        fig.savefig(buf, format="png", facecolor=bg_fig, bbox_inches="tight", pad_inches=0.22)
        plt.close(fig)
        charts["ani"] = base64.b64encode(buf.getvalue()).decode("utf-8")

    # Panel independiente: missing comparisons remain missing, never zero.
    panel=type_panel_results(df_ani)
    fig,ax=plt.subplots(figsize=(9.2,2.5),dpi=160)
    ax.set_facecolor(bg_ax)
    ax.set_xlim(0,100); ax.set_yticks(range(len(panel)))
    ax.set_yticklabels([r['species'].replace('Bacillus ','B. ')+" | "+r['accession'] for r in panel],fontsize=8)
    ax.invert_yaxis(); ax.axvline(95,color='#d97706',linestyle='--',label='ANI 95% (orientativo)')
    ax.set_xticks([0,25,50,75,95,100]); ax.set_xlabel('ANI (%) — compatibilidad exige también AF ≥ 65%',fontsize=8)
    for i,r in enumerate(panel):
        if r['ani'] is None:
            ax.text(2,i,'N/D — '+r['status'],va='center',fontsize=8,color=txt_sub)
        else:
            ax.barh(i,r['ani'],height=.52,color='#0d9488' if r['status']=='compatible' else '#64748b')
            ax.text(2,i,f"ANI {r['ani']:.2f}% | AF {r['af']:.2f}%"+(' | versión no indicada' if r['version_status']=='sin_version_verificar' else ''),va='center',color='white',fontsize=8,fontweight='bold')
    ax.set_title('Panel de cepas tipo — base de la asignación provisional',loc='left',fontsize=11,fontweight='bold')
    ax.grid(axis='x',alpha=.2)
    for sp in ['top','right']: ax.spines[sp].set_visible(False)
    buf=io.BytesIO(); fig.savefig(buf,format='png',facecolor=bg_fig,bbox_inches='tight',pad_inches=.15); plt.close(fig)
    charts['type_panel']=base64.b64encode(buf.getvalue()).decode('utf-8')

    # 2. MATRIZ DE PRIORIZACIÓN (Sin solapamiento de puntos ni leyendas)
    if df_bgcs is not None and not df_bgcs.empty:
        fig, ax = plt.subplots(figsize=(9.2, 5.2), dpi=160)
        fig.patch.set_facecolor(bg_fig)
        ax.set_facecolor(bg_ax)
        ax.grid(True, color=grid_col, linestyle="-", linewidth=0.7, zorder=0)

        x=np.arange(len(df_bgcs)); labels=df_bgcs.bgc_id.str.replace("Region_","R",regex=False)
        fields=[("arts_native_core","Core nativo"),("arts_native_resmodel","Hits HMM nativos"),("arts_native_candidates","Core multicriterio")]
        available=[(c,l) for c,l in fields if c in df_bgcs and df_bgcs[c].notna().any()]
        if not available and df_bgcs.arts_hits.notna().any(): available=[("arts_hits","Asociaciones propias ±5 kb (dup. o filogenía reportada)")]
        if available:
            width=.8/len(available)
            for j,(c,l) in enumerate(available): ax.bar(x+(j-(len(available)-1)/2)*width,df_bgcs[c],width,label=l)
            ax.set_xticks(x,labels,rotation=45,ha="right"); ax.legend(fontsize=8); ax.set_ylabel("Ocurrencias reportadas")
        else:
            ax.text(.5,.5,"No hay evidencia ARTS evaluable",transform=ax.transAxes,ha="center"); ax.set_axis_off()
        ax.set_title("Evidencia ARTS por región — sin puntuación",loc="left",fontsize=11)
        buf=io.BytesIO(); fig.savefig(buf,format="png",bbox_inches="tight",pad_inches=.2); plt.close(fig)
        charts["matrix"]=base64.b64encode(buf.getvalue()).decode("utf-8")

        # 3. MAPA LINEAL DE CONTIGS (Estilo limpio)
        contig_lengths = {}
        if fasta_path and fasta_path.exists():
            with fasta_path.open("r", encoding="utf-8") as fh:
                for rec in SeqIO.parse(fh, "fasta"):
                    contig_lengths[rec.id] = len(rec.seq)
        # Match exact IDs or a unique accession with/without version. Never estimate length.
        for c in df_bgcs["contig"].astype(str).unique():
            if c not in contig_lengths:
                options = [k for k in contig_lengths if re.sub(r"\.\d+$", "", k) == re.sub(r"\.\d+$", "", c) and (not re.search(r"\.\d+$", k) or not re.search(r"\.\d+$", c))]
                if len(options) == 1:
                    contig_lengths[c] = contig_lengths[options[0]]
        active_contigs = sorted(df_bgcs["contig"].unique())
        if not active_contigs or any(c not in contig_lengths for c in active_contigs):
            print("[WARN] Mapa genómico omitido: identificadores de contigs no resueltos en FASTA.")
            return charts
        if any(int(r["end"]) > contig_lengths[r["contig"]] for _,r in df_bgcs.iterrows()):
            print("[WARN] Mapa genómico omitido: coordenadas fuera del FASTA.")
            return charts

        fig, ax = plt.subplots(figsize=(10.5, max(3.3, len(active_contigs) * 0.65)), dpi=160)
        fig.patch.set_facecolor(bg_fig)
        ax.set_facecolor(bg_ax)
        ax.grid(axis="x", color=grid_col, linestyle="-", linewidth=0.7, zorder=0)

        y_positions = {c: idx for idx, c in enumerate(reversed(active_contigs))}
        for c, y_pos in y_positions.items():
            c_len_kb = contig_lengths[c] / 1000.0
            ax.barh(y_pos, c_len_kb, height=0.22, color="#cbd5e1", edgecolor="#94a3b8", zorder=2)
            ax.text(c_len_kb + 15, y_pos, f"{c_len_kb:,.0f} kb", va="center", color=txt_sub, fontsize=7.5, fontweight="bold")

        type_colors = {"NRPS": "#e11d48", "PKS": "#d97706", "transAT-PKS": "#ea580c", "terpene": "#0d9488", "sactipeptide": "#0284c7", "other": "#7c3aed"}
        for j, (_, r) in enumerate(df_bgcs.iterrows()):
            c, y_pos = r["contig"], y_positions[r["contig"]]
            s_kb = float(r["start"]) / 1000.0
            w_kb = (float(r["end"]) - float(r["start"])) / 1000.0
            col = next((v for k, v in type_colors.items() if k.lower() in str(r["cluster_type"]).lower()), "#0891b2")
            ax.barh(y_pos, w_kb, left=s_kb, height=0.52, color=col, edgecolor="#0f172a", linewidth=0.8, zorder=3)
            ax.text(s_kb + w_kb/2, y_pos + (0.34 if j%2==0 else 0.58), r["bgc_id"].replace("Region_", "R"), ha="center", va="bottom", color=txt_main, fontsize=7.5, fontweight="bold")

        ax.set_ylim(-.55, max(y_positions.values())+.92)
        ax.set_yticks(list(y_positions.values()))
        ax.set_yticklabels([c.split(".")[0] for c in y_positions.keys()], color=txt_main, fontsize=8, fontweight="bold")
        ax.set_xlim(0, max(contig_lengths[c] / 1000.0 for c in active_contigs) * 1.13)
        ax.set_title("Arquitectura Genómica: Ubicación Física de BGCs en Contigs Ensamblados", color=txt_main, fontsize=10.5, fontweight="bold", loc="left", pad=12)
        ax.set_xlabel("Posición en el Contig (kb)", color=txt_sub, fontsize=8.5, fontweight="bold")
        ax.tick_params(colors=txt_main, labelsize=8)
        for sp in ["top", "right"]: ax.spines[sp].set_visible(False)
        ax.spines["left"].set_color("#94a3b8")
        ax.spines["bottom"].set_color("#94a3b8")
        buf = io.BytesIO()
        fig.savefig(buf, format="png", facecolor=bg_fig, bbox_inches="tight", pad_inches=0.22)
        plt.close(fig)
        charts["contigs"] = base64.b64encode(buf.getvalue()).decode("utf-8")

    return charts


def render_phylogenetic_tree_b64(arts_dir: Path, query_name: str, fasta_path: Path = None, top_species: str = "", max_leaves: int = 16, confirmed_orgname: str = "") -> str:
    import io, base64, re
    try:
        from Bio import Phylo, SeqIO
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return ""

    tree_candidates = list(arts_dir.rglob("SpeciesMLST.tree")) or list(arts_dir.rglob("astMLST.tree"))
    if not tree_candidates:
        return ""

    if len(tree_candidates) != 1: return ""
    try:
        tree = Phylo.read(str(tree_candidates[0]), "newick")
    except (ValueError, OSError):
        return ""
    terminals = tree.get_terminals()

    q_candidates = {query_name, Path(str(query_name)).stem}
    if fasta_path:
        q_candidates.update({fasta_path.name, fasta_path.stem})
    matches = [t for t in terminals if t.name in q_candidates]
    if not matches and confirmed_orgname:
        matches=[t for t in terminals if t.name==confirmed_orgname.replace(" ","_")]
    if len(matches) != 1:
        print("[WARN] Árbol ARTS omitido: no se identificó de forma inequívoca la consulta.")
        return ""
    query_clade = matches[0]

    if len(terminals) > max_leaves and query_clade is not None:
        dists = sorted([(tree.distance(query_clade, t), t) for t in terminals], key=lambda x: x[0])
        keep_names = {t.name for _, t in dists[:max_leaves]}
        for t in terminals:
            if t.name not in keep_names:
                tree.prune(t)

    tree.ladderize()
    plt.rcParams["lines.linewidth"] = 1.4
    fig, ax = plt.subplots(figsize=(11, max(4.8, len(tree.get_terminals()) * 0.36)), dpi=160)
    fig.patch.set_facecolor("#ffffff")
    ax.set_facecolor("#f8fafc")

    def label_func(clade):
        if not clade.is_terminal() or not clade.name:
            return ""
        clean = re.sub(r"^\d{7}_", "", clade.name).replace("_", " ")
        if query_clade and clade.name == query_clade.name:
            sample_label = re.sub(r"^[a-f0-9]{8}_", "", query_name)
            return f"★ {sample_label} (Cepa Analizada)" if clean.lower() == "unknown" else f"★ {clean} (Cepa Analizada)"
        return clean

    def color_func(label):
        if "★" in str(label):
            return "#0d9488"
        return "#1e293b"

    Phylo.draw(tree, axes=ax, do_show=False, label_func=label_func, label_colors=color_func)
    for line in ax.get_lines():
        line.set_color("#475569")

    ax.set_title("Árbol de referencia de ARTS (exploratorio)", color="#0f172a", fontsize=11, fontweight="bold", pad=14, loc="left")
    ax.set_xlabel("Longitud de rama (según archivo ARTS)", color="#475569", fontsize=9, fontweight="bold")
    ax.tick_params(colors="#0f172a", labelsize=8)
    for spine in ["top", "right", "left"]:
        ax.spines[spine].set_visible(False)
    ax.spines["bottom"].set_color("#94a3b8")
    ax.yaxis.set_visible(False)

    buf = io.BytesIO()
    fig.savefig(buf, format="png", facecolor="#ffffff", bbox_inches="tight", pad_inches=0.25)
    plt.close(fig)
    return base64.b64encode(buf.getvalue()).decode("utf-8")



def secondary_hits(df, bgc_id):
    hits=[h for h in df.attrs.get("mibig_hits",[]) if h["bgc_id"]==bgc_id and h["rank"]>1][:4]
    return "Otros hits KCB (rangos 2–5): "+"; ".join(f"{h['product']} ({metric(h['similarity_pct'],0,'%')})" for h in hits) if hits else ""


def generate_pdf_report(genome_stats: dict, df_ani: pd.DataFrame, df_bgcs: pd.DataFrame, interest: str, pdf_path: Path, charts: dict = None, tree_b64: str = "", functional_profile=None):
    """Genera un informe científico multipágina en PDF con narrativa interpretativa, tablas y figuras."""
    import io, base64, re
    from datetime import datetime
    try:
        from reportlab.lib.pagesizes import letter
        from reportlab.lib import colors
        from reportlab.lib.units import inch
        from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle, Image, PageBreak
        from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
        from reportlab.lib.enums import TA_LEFT, TA_CENTER, TA_JUSTIFY
    except ImportError:
        print("[WARN] reportlab no instalado; omitiendo generación de PDF.")
        return

    doc = SimpleDocTemplate(
        str(pdf_path), pagesize=letter,
        rightMargin=0.6*inch, leftMargin=0.6*inch,
        topMargin=0.6*inch, bottomMargin=0.6*inch
    )

    styles = getSampleStyleSheet()
    title_style = ParagraphStyle("BioTitle", parent=styles["Heading1"], fontSize=16, textColor=colors.HexColor("#0f172a"), spaceAfter=4, fontName="Helvetica-Bold")
    subtitle_style = ParagraphStyle("BioSub", parent=styles["Normal"], fontSize=9, textColor=colors.HexColor("#475569"), spaceAfter=12)
    h2_style = ParagraphStyle("BioH2", parent=styles["Heading2"], fontSize=12, textColor=colors.HexColor("#0d9488"), spaceBefore=12, spaceAfter=6, fontName="Helvetica-Bold",keepWithNext=True)
    body_style = ParagraphStyle("BioBody", parent=styles["Normal"], fontSize=9.2, leading=13, textColor=colors.HexColor("#1e293b"), alignment=TA_JUSTIFY, spaceAfter=8)
    note_style = ParagraphStyle("BioNote", parent=styles["Normal"], fontSize=8, leading=10.5, textColor=colors.HexColor("#475569"), alignment=TA_JUSTIFY, spaceBefore=6)
    cell_style = ParagraphStyle("BioCell", parent=styles["Normal"], fontSize=7.5, leading=9.5, textColor=colors.HexColor("#0f172a"))
    header_cell_style = ParagraphStyle("BioHCell", parent=styles["Normal"], fontSize=7.8, leading=9.5, textColor=colors.white, fontName="Helvetica-Bold")

    story = []
    fasta_in_dir = list(pdf_path.parent.glob("*.fasta")) + list(pdf_path.parent.glob("*.fna"))
    raw_candidates = [
        genome_stats.get("filename"),
        genome_stats.get("file_name"),
        genome_stats.get("file"),
        fasta_in_dir[0].name if fasta_in_dir else None,
        genome_stats.get("sample_name"),
        pdf_path.parent.name.replace("resultado_", "")
    ]
    sample_raw = next((str(c) for c in raw_candidates if c and str(c) not in ("Cepa_Analizada", "Query", "None")), "Cepa_Analizada")
    sample_clean = re.sub(r"^[a-f0-9]{8}_", "", sample_raw)
    fecha_str = datetime.now().strftime("%Y-%m-%d %H:%M")

    # Encabezado principal
    story.append(Paragraph(f"Informe de Minería Genómica y Potencial Biosintético: {sample_clean}", title_style))
    story.append(Paragraph(f"Pipeline BioBacillus v1.2.0 experimental (FastANI + antiSMASH + BiG-SCAPE + ARTS) | Enfoque: {interest.upper()} | Fecha: {fecha_str}", subtitle_style))
    run_id = re.match(r"^([a-f0-9]{8})_", sample_raw)
    if run_id: story.append(Paragraph(f"ID de entrada/corrida: {run_id.group(1)}", subtitle_style))

    # Extraer métricas clave para la descripción narrativa de la cepa
    size_bp = genome_stats.get("total_length_bp", genome_stats.get("total_bp", 0))
    size_mb = size_bp / 1e6 if size_bp else 0.0
    gc_pct = next((float(v) for k, v in genome_stats.items() if "gc" in k.lower() and isinstance(v, (int, float))), 0.0)
    n_contigs = genome_stats.get("num_contigs", genome_stats.get("contigs", "N/D"))
    n50 = genome_stats.get("n50_bp", genome_stats.get("n50", 0))

    n_bgcs = len(df_bgcs) if df_bgcs is not None else 0
    n_novel = int((df_bgcs["priority_label"] == "Potencial interés (alto)").sum()) if n_bgcs else 0
    n_high = int((df_bgcs["priority_label"] == "Alta Prioridad").sum()) if n_bgcs else 0
    n_arts_pos = int((df_bgcs["arts_hits"] > 0).sum()) if n_bgcs else 0

    from xml.sax.saxutils import escape
    tax=taxonomy_result(df_ani)
    status_tax = escape(taxonomic_summary(df_ani))
    primary=tax['species'] or 'No determinada'
    story.append(Paragraph('Identificación taxonómica provisional: <b>'+escape(primary)+'</b>', h2_style))
    if tax['species']:
        story.append(Paragraph(f"Cepa tipo: {escape(tax['accession'])} | ANI {tax['ani']:.2f}% | AF {tax['af']:.2f}%",body_style))
    best=tax['best_reference']
    if best:
        story.append(Paragraph('Referencia con mayor ANI (etiqueta original; no identificación): '+escape(best['reference_name'].replace('_',' '))+f" | ANI {best['ani']:.2f}% | AF {best['af']:.2f}%",note_style))

    if genome_stats.get("report_note"):
        story.append(Paragraph(escape(str(genome_stats["report_note"])), note_style))
    profile = functional_profile if functional_profile is not None else build_profile(df_bgcs, tax)
    story.extend(pdf_flowables(profile))
    story.append(Paragraph("Anexo técnico | Resultados bioinformáticos", title_style))

    # 1. Descripción integral de la cepa
    story.append(Paragraph("1. Síntesis Biológica y Caracterización General de la Cepa", h2_style))
    desc_p1 = (
        f"El ensamblaje genómico de la cepa <b>{sample_clean}</b> presenta una longitud total de <b>{size_mb:.2f} Mb</b> "
        f"({size_bp:,} pb) distribuida en <b>{n_contigs} contigs</b> (N50 = {n50:,} pb) con un contenido de GC de <b>{gc_pct:.2f}%</b>. "
        f"{status_tax}"
    )
    story.append(Paragraph(desc_p1, body_style))

    if n_bgcs > 0:
        arts_eval = int(df_bgcs["arts_score"].notna().sum())
        gcf_eval = int((df_bgcs["gcf_status"] == "asignada").sum())
        desc_p2 = (
            f"antiSMASH detectó <b>{n_bgcs} regiones biosintéticas</b> (una región puede contener varios protoclústeres). "
            f"{gcf_eval} regiones tienen una asignación BiG-SCAPE recuperada inequívocamente. "+
            (f"{n_arts_pos} regiones tienen ocurrencias con duplicación a nivel de modelo o hit filogenético reportado, asociadas por BioBacillus dentro de una ventana de ±5 kb. " if df_bgcs["arts_hits"].notna().any() else "Asociaciones propias ARTS: N/D. ")+
            "Priorización no evaluada; las inferencias filogenéticas, cuando se realizan, siguen pendientes de control de calidad. "
            "Las coincidencias KCB no demuestran identidad química ni producción. Consulte los CSV de evidencia para todas las coincidencias y los estados de parseo."
        )
        story.append(Paragraph(desc_p2, body_style))

    quality=df_bgcs.attrs.get("arts_log_quality",{})
    states=module_states(df_ani,df_bgcs)
    story.append(Paragraph("Estados de evidencia: "+escape("; ".join(f"{k}: {v}" for k,v in states.items())),body_style))
    story.append(Paragraph("ARTS: "+escape(str(quality.get("matrix_warnings","N/D")))+" mensajes de matriz registrados. Filogenía: "+escape(states["ARTS_filogenia"])+". Los hits son predicciones, no transferencias confirmadas.",body_style))

    # 2. Taxonomía FastANI y Árbol MLST
    story.append(Paragraph("2. Comparación de referencias (no identificación) y árbol exploratorio ARTS", h2_style))
    if df_ani is not None and not df_ani.empty:
        ani_col = "ani"
        ref_col = "reference_name"
        ani_rows = [[Paragraph("Pos.", header_cell_style), Paragraph("Referencia (etiqueta original)", header_cell_style), Paragraph("ANI (%)", header_cell_style), Paragraph("AF / criterio preliminar", header_cell_style)]]
        for idx, r in df_ani.head(5).iterrows():
            sp_c = re.sub(r"\.(fna|fasta|fa|gz)$", "", Path(str(r[ref_col])).name, flags=re.I)
            sp_c = re.sub(r"^GCF_\d+\.\d+_|^GCA_\d+\.\d+_", "", sp_c).replace("_", " ")
            v_ani = float(r[ani_col])
            st_lbl = f"AF {float(r.get('alignment_fraction', np.nan)):.1f}%; " + ("compatible" if v_ani >= 95.0 and float(r.get("alignment_fraction",0)) >= 65 else "no concluyente")
            ani_rows.append([
                Paragraph(str(idx + 1), cell_style),
                Paragraph(sp_c, cell_style),
                Paragraph(f"<b>{v_ani:.2f}%</b>", cell_style),
                Paragraph(st_lbl, cell_style)
            ])
        t_ani = Table(ani_rows, colWidths=[0.5*inch, 3.8*inch, 0.9*inch, 2.0*inch])
        t_ani.setStyle(TableStyle([
            ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#0f172a")),
            ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#f8fafc")]),
            ("GRID", (0, 0), (-1, -1), 0.5, colors.HexColor("#cbd5e1")),
            ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
            ("PADDING", (0, 0), (-1, -1), 5)
        ]))
        story.append(t_ani)
        story.append(Spacer(1, 10))

    story.append(Paragraph("Panel de cepas tipo (ANI / AF): " + escape("; ".join(f"{r['species']}: {metric(r['ani'],2,'%')} / {metric(r['af'],2,'%')} ({r['status']}; {r['version_status']})" for r in type_panel_results(df_ani))),body_style))

    def b64_to_rl_image(b64_str, width_in):
        if not b64_str:
            return None
        img_bytes = io.BytesIO(base64.b64decode(b64_str))
        from PIL import Image as PILImage
        with PILImage.open(img_bytes) as im:
            w_px, h_px = im.size
        aspect = h_px / float(w_px)
        img_bytes.seek(0)
        return Image(img_bytes, width=width_in*inch, height=(width_in*aspect)*inch)

    if charts and charts.get("type_panel"):
        img_panel=b64_to_rl_image(charts['type_panel'],6.8)
        if img_panel: story.append(img_panel); story.append(Spacer(1,8))
    if charts and charts.get("ani"):
        img_ani = b64_to_rl_image(charts["ani"], 6.8)
        if img_ani:
            story.append(img_ani)
            story.append(Spacer(1, 8))

    if not tree_b64:
        story.append(Paragraph("Árbol ARTS no mostrado: filogenía no evaluada." if df_bgcs.attrs.get("arts_phylogeny_state")=="no_evaluada" else "Árbol ARTS no mostrado: archivo ausente o identidad de la consulta no verificada.",body_style))
    if tree_b64:
        img_tree = b64_to_rl_image(tree_b64, 7.0)
        if img_tree:
            story.append(img_tree)
            story.append(Spacer(1, 8))

    story.append(Spacer(1,8))

    # 3. Arquitectura Genómica y Matriz de Priorización
    story.append(Paragraph("3. Arquitectura Genómica y Evidencias ARTS (antiSMASH + ARTS 2.0)", h2_style))
    if charts and charts.get("matrix"):
        img_mat = b64_to_rl_image(charts["matrix"], 6.8)
        if img_mat:
            story.append(img_mat)
            story.append(Spacer(1, 10))

    if charts and charts.get("contigs"):
        img_ctg = b64_to_rl_image(charts["contigs"], 7.0)
        if img_ctg:
            story.append(img_ctg)
            story.append(Spacer(1, 10))

    story.append(Paragraph(
        "<b>Nota metodológica:</b> No se calcula un índice de priorización en esta versión. "
        "Puntuación suspendida: queda pendiente la calidad filogenética y la validación científica. Los HMM no demuestran resistencia funcional. La asociación por coordenadas es propia de BioBacillus. La duplicación corresponde al modelo y la filogenia a la ocurrencia reportada. No es evidencia de autorresistencia ni novedad química. BiG-SCAPE se informa aparte. N/D no equivale a cero.",
        note_style
    ))


    # 4. Tabla Completa de BGCs Priorizados
    story.append(Paragraph("4. Clasificación Detallada de Clústeres Biosintéticos (BGCs)", h2_style))
    if df_bgcs is not None and not df_bgcs.empty:
        bgc_rows = [[
            Paragraph("Región", header_cell_style),
            Paragraph("Contig / Tamaño", header_cell_style),
            Paragraph("Clase Química", header_cell_style),
            Paragraph("Mejor hit KCB / estado", header_cell_style),
            Paragraph("Simil.", header_cell_style),
            Paragraph("Familia BiG-SCAPE", header_cell_style),
            Paragraph("ARTS nativo / estado", header_cell_style),
            Paragraph("Prioridad", header_cell_style)
        ]]
        for _, r in df_bgcs.iterrows():
            kb_len = (float(r["end"]) - float(r["start"])) / 1000.0
            ctg_short = str(r["contig"]).split(".")[0]
            bgc_rows.append([
                Paragraph(f"<b>{r['bgc_id'].replace('Region_','R')}</b>", cell_style),
                Paragraph(f"{ctg_short}<br/>({kb_len:.1f} kb)", cell_style),
                Paragraph(str(r["cluster_type"]), cell_style),
                Paragraph(escape(str(r["metabolite_similar"])) + "<br/>" + escape(str(r.get("mibig_status", ""))) + "<br/>" + escape(secondary_hits(df_bgcs,r["bgc_id"])), cell_style),
                Paragraph(metric(r["mibig_similarity_pct"],0,"%"), cell_style),
                Paragraph(escape(str(r.get("gcf_family", "N/D"))) + "<br/>" + escape(str(r.get("gcf_status", ""))), cell_style),
                Paragraph(f"Core: {metric(r.get('arts_native_core',np.nan),0)}<br/>HMM: {metric(r.get('arts_native_resmodel',np.nan),0)}<br/>" + escape(str(r.get("arts_status", "")).replace("nativo_verificado_sin_puntaje","Nativo verificado").replace("sin_BGC_nativos","Sin BGC nativos")), cell_style),
                Paragraph(f"<b>{r['priority_label']}</b>", cell_style)
            ])
        t_bgc = Table(bgc_rows, colWidths=[0.65*inch, 0.95*inch, 1.05*inch, 1.15*inch, 0.45*inch, 1.0*inch, 0.85*inch, 1.1*inch], repeatRows=1)
        t_bgc.setStyle(TableStyle([
            ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#0f172a")),
            ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#f8fafc")]),
            ("GRID", (0, 0), (-1, -1), 0.4, colors.HexColor("#cbd5e1")),
            ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
            ("PADDING", (0, 0), (-1, -1), 4)
        ]))
        story.append(t_bgc)

    candidates=df_bgcs.attrs.get("arts_candidates",[])
    if candidates:
        story.append(Paragraph("5. Ocurrencias core con proximidad nativa y duplicación del modelo o filogenía reportada",h2_style))
        rows=[[Paragraph(x,header_cell_style) for x in ["Región","Modelo / función","ID / coordenadas","Dup. modelo","Filogenía"]]]
        for h in candidates:
            rows.append([Paragraph(h["bgc_id"].replace("Region_","R"),cell_style),Paragraph(escape(h["model_id"]+" — "+h["description"]),cell_style),Paragraph(f"{h['hit_id']} / {h['start']}–{h['end']}",cell_style),Paragraph("Sí" if h["duplication_model"] else "No",cell_style),Paragraph(phylogeny_label(h["phylogeny_occurrence"]),cell_style)])
        t=Table(rows,colWidths=[.55*inch,2.8*inch,1.6*inch,.9*inch,1.15*inch],repeatRows=1)
        t.setStyle(TableStyle([("BACKGROUND",(0,0),(-1,0),colors.HexColor("#0f172a")),("GRID",(0,0),(-1,-1),.4,colors.HexColor("#cbd5e1")),("VALIGN",(0,0),(-1,-1),"TOP")]))
        story.append(t)

    doc.build(story)
    print(f"[INFO] Reporte PDF generado exitosamente en: {pdf_path}")


def generate_html_report(
    genome_stats: dict,
    df_ani: pd.DataFrame,
    df_bgcs: pd.DataFrame,
    interest: str,
    report_path: Path,
    fasta_path: Path = None
):
    """Genera un dashboard HTML autocontenido con gráficos interactivos y tabla filtrable."""
    total_bgcs = len(df_bgcs)
    novel_bgcs = int((df_bgcs["priority_label"] == "Potencial interés (alto)").sum()) if total_bgcs > 0 else 0
    max_arts = metric(df_bgcs["arts_score"].max()) if total_bgcs > 0 else "N/D"
    from html import escape
    tax=taxonomy_result(df_ani)
    functional_profile=build_profile(df_bgcs,tax)
    export_profile(report_path.parent,functional_profile)
    functional_html=render_html(functional_profile)
    tax_summary = escape(taxonomic_summary(df_ani))
    primary_species=escape(tax['species'] or 'No determinada')
    primary_metrics=escape(f"ANI {tax['ani']:.2f}% | AF {tax['af']:.2f}% | {tax['accession']}" if tax['species'] else 'Sin asignación automática de especie')
    best=tax['best_reference']
    best_html=escape(best['reference_name'].replace('_',' ') if best else 'N/D')
    best_metrics=escape(f"ANI {best['ani']:.2f}% | AF {best['af']:.2f}%" if best else 'N/D')
    warning_html=''.join('<p class="text-amber-300 mt-2">'+escape(w)+'</p>' for w in tax['warnings'])
    states=module_states(df_ani,df_bgcs)
    module_html="; ".join(escape(f"{k}: {v}") for k,v in states.items())
    panel_html="; ".join(escape(f"{r['species']}: ANI {metric(r['ani'],2,'%')}, AF {metric(r['af'],2,'%')} ({r['status']}; {r['version_status']})") for r in type_panel_results(df_ani))
    matrix_warning=escape(str(df_bgcs.attrs.get("arts_log_quality",{}).get("matrix_warnings","N/D")))

    # Datos para Chart.js (distribución por tipo de clúster)
    if total_bgcs > 0:
        type_counts = df_bgcs["cluster_type"].value_counts()
        chart_labels = json.dumps(list(type_counts.index))
        chart_values = json.dumps([int(v) for v in type_counts.values])
    else:
        chart_labels = json.dumps(["Sin BGCs"])
        chart_values = json.dumps([0])

    # Datos para gráfico de barras FastANI Top 5
    if not df_ani.empty:
        top5_ani = df_ani.head(5)
        ani_labels = json.dumps(list(top5_ani["reference_name"]))
        ani_values = json.dumps([round(float(v), 2) for v in top5_ani["ani"]])
    else:
        ani_labels = json.dumps(["Sin datos"])
        ani_values = json.dumps([0])

    # Construir filas de la tabla de BGCs
    table_rows_html = ""
    for _, r in df_bgcs.iterrows():
        sim = r["mibig_similarity_pct"]
        sim_color = "text-purple-400 font-bold" if pd.notna(sim) and sim < 50 else "text-emerald-400"
        badge_class = (
            "bg-purple-500/20 text-purple-300 border-purple-500/30"
            if "Potencial interés" in r["priority_label"]
            else "bg-emerald-500/20 text-emerald-300 border-emerald-500/30"
            if "Alta" in r["priority_label"]
            else "bg-slate-800 text-slate-300 border-slate-700"
        )
        table_rows_html += f"""
        <tr class="hover:bg-slate-800/40 transition">
            <td class="p-3 text-emerald-400 font-bold">{r['bgc_id']}</td>
            <td class="p-3 text-slate-300">{r['contig']} ({r['length_kb']} kb)</td>
            <td class="p-3"><span class="px-2 py-0.5 rounded bg-cyan-500/10 text-cyan-300 border border-cyan-500/20">{r['cluster_type']}</span></td>
            <td class="p-3 font-sans font-semibold text-white">{escape(str(r['metabolite_similar']))}<br><small>{escape(str(r['mibig_status']))}; {r['mibig_hit_count']} hit(s)<br>{escape(secondary_hits(df_bgcs,r['bgc_id']))}</small></td>
            <td class="p-3 {sim_color}">{metric(sim,1,"%")}</td>
            <td class="p-3 text-slate-300">{escape(str(r['gcf_family']))}<br><small>{escape(str(r['gcf_status']))}</small></td>
            <td class="p-3 font-bold text-emerald-400">Core: {metric(r.get('arts_native_core',np.nan),0)}; HMM: {metric(r.get('arts_native_resmodel',np.nan),0)}<br><small>{escape(str(r['arts_status']))}</small></td>
            <td class="p-3"><span class="px-2 py-0.5 rounded border font-semibold {badge_class}">{r['priority_label']}</span></td>
        </tr>
        """

    
    fasta_candidates = [fasta_path] if fasta_path and fasta_path.exists() else []
    tree_b64 = "" if df_bgcs.attrs.get("arts_phylogeny_state")=="no_evaluada" else render_phylogenetic_tree_b64(Path(df_bgcs.attrs.get("arts_source_dir",report_path.parent / "arts_out")), genome_stats.get("file_name") or report_path.parent.name, fasta_candidates[0] if fasta_candidates else None, confirmed_orgname=df_bgcs.attrs.get("arts_confirmed_orgname",""))

    charts_b64 = render_analytics_charts_b64(df_ani, df_bgcs, fasta_candidates[0] if fasta_candidates else None)
    panel_card = f'<img src="data:image/png;base64,{charts_b64["type_panel"]}" alt="Panel de cepas tipo" style="max-width:100%;background:white;border-radius:10px;">' if charts_b64.get('type_panel') else ''
    analytics_html_block = ""
    if any(charts_b64.values()):
        ani_card = f'<div style="background:#ffffff;border:1px solid #cbd5e1;border-radius:16px;padding:20px;box-shadow:0 4px 12px rgba(0,0,0,0.08);"><img src="data:image/png;base64,{charts_b64["ani"]}" style="width:100%;border-radius:10px;"></div>' if charts_b64["ani"] else ""
        matrix_card = f'<div style="background:#ffffff;border:1px solid #cbd5e1;border-radius:16px;padding:20px;box-shadow:0 4px 12px rgba(0,0,0,0.08);"><img src="data:image/png;base64,{charts_b64["matrix"]}" style="width:100%;border-radius:10px;"></div>' if charts_b64["matrix"] else ""
        contigs_card = f'<div style="background:#ffffff;border:1px solid #cbd5e1;border-radius:16px;padding:20px;margin-top:20px;box-shadow:0 4px 12px rgba(0,0,0,0.08);"><img src="data:image/png;base64,{charts_b64["contigs"]}" style="width:100%;border-radius:10px;"></div>' if charts_b64["contigs"] else ""
        analytics_html_block = f'<section style="max-width:1280px;margin:24px auto;padding:0 16px;"><div style="display:grid;grid-template-columns:repeat(auto-fit,minmax(440px,1fr));gap:20px;">{ani_card}{matrix_card}</div>{contigs_card}</section>'

    candidate_html=""
    if df_bgcs.attrs.get("arts_candidates"):
        rows="".join("<tr><td class='p-2'>"+"</td><td class='p-2'>"+"</td><td class='p-2'>".join(escape(str(v)) for v in [h['bgc_id'],h['model_id'],h['description'],h['hit_id'],str(h['start'])+'–'+str(h['end']), 'Sí' if h['duplication_model'] else 'No', phylogeny_label(h['phylogeny_occurrence'])])+"</td></tr>" for h in df_bgcs.attrs['arts_candidates'])
        candidate_html='<section class="p-5"><h2>Core: proximidad nativa y duplicación del modelo o filogenía reportada</h2><table class="text-xs"><thead><tr><th>Región</th><th>Modelo</th><th>Función</th><th>ID</th><th>Coordenadas</th><th>Duplicación</th><th>Filogenía</th></tr></thead><tbody>'+rows+'</tbody></table><p>Predicciones; no evidencia de autorresistencia.</p></section>'
    tree_html_block = ""
    if tree_b64:
        tree_html_block = f"""
        <section style="background:#ffffff;border:1px solid #cbd5e1;border-radius:16px;padding:24px;margin-top:24px;box-shadow:0 4px 12px rgba(0,0,0,0.08);">
            <h2 style="color:#0f172a;font-size:1.1rem;font-weight:700;margin-bottom:6px;">Árbol de referencia ARTS (exploratorio)</h2>
            <p style="color:#475569;font-size:0.8rem;margin-bottom:14px;">Visualización de un árbol generado por ARTS; no sustituye una filogenómica taxonómica independiente.</p>
            <div style="text-align:center;overflow-x:auto;">
                <img src="data:image/png;base64,{tree_b64}" alt="Árbol Filogenético MLST" style="max-width:100%;border-radius:10px;border:1px solid #1e293b;">
            </div>
        </section>
        """

    html_content = f"""<!DOCTYPE html>
<html lang="es" class="bg-slate-950 text-slate-100">
<head>
    <meta charset="UTF-8">
    <title>Reporte BioBacillus - {genome_stats['file_name']}</title>
    <script src="https://cdn.tailwindcss.com"></script>
    <script src="https://cdn.jsdelivr.net/npm/chart.js"></script>
</head>
<body class="p-6 max-w-7xl mx-auto space-y-6 font-sans">
    <header class="bg-slate-900 border border-slate-800 rounded-2xl p-6 flex flex-wrap justify-between items-center gap-4">
        <div>
            <span class="text-xs font-bold uppercase tracking-wider text-emerald-400 bg-emerald-500/10 px-2.5 py-1 rounded">BioBacillus v1.2.0 experimental — Reporte Integrado</span>
            <h1 class="text-2xl font-extrabold text-white mt-2">Análisis Genómico: <span class="text-emerald-400">{genome_stats['file_name']}</span></h1>
            <p class="text-xs text-slate-400 mt-1">Tamaño: {genome_stats['size_mb']} Mb | Contigs: {genome_stats['contigs']} | GC: {genome_stats['gc_percent']}% | N50: {genome_stats['n50_bp']:,} bp | Enfoque: <strong>{interest.upper()}</strong></p>
        </div>
        <div class="text-right text-xs text-slate-400">
            <p class="font-semibold text-slate-200">Universidad Nacional de Colombia</p>
            <p>Sebastian Rodríguez Castañeda & Camila Riátiva Alarcón</p>
        </div>
    </header>

    <section class="bg-slate-900 p-5 rounded-xl border border-emerald-600 text-sm" id="taxonomia-principal">
       <h2 class="font-bold text-emerald-300">Identificación taxonómica provisional — cepas tipo</h2>
       <p class="text-2xl font-bold mt-2"><em>{primary_species}</em></p><p>{primary_metrics}</p>
       <p class="text-xs mt-2">{tax_summary}</p>
       <hr class="my-4 border-slate-700">
       <h3 class="font-bold">Referencia con mayor ANI (etiqueta original; no identificación)</h3>
       <p>{best_html} | {best_metrics}</p>{warning_html}
       <div class="mt-4">{panel_card}</div>
    </section>
    <p class="text-xs text-slate-300">{escape(str(genome_stats.get("report_note", "")))}</p>
    {functional_html}
    <h2 class="text-xl font-bold">Anexo técnico | Resultados bioinformáticos</h2>
    <section class="bg-slate-900 p-4 rounded-xl border border-slate-800 text-sm">
       <h2 class="font-bold">Estados de integración</h2><p>{module_html}</p>
       <p>Mensajes de matriz: {matrix_warning}. Filogenía evaluada no significa validada.</p>
       <h2 class="font-bold mt-2">Panel de cepas tipo</h2><p>{panel_html}</p>
    </section>
    <!-- KPIs -->
    <section class="grid grid-cols-1 sm:grid-cols-2 lg:grid-cols-4 gap-4">
        <div class="bg-slate-900 p-4 rounded-2xl border-l-4 border-emerald-500">
            <p class="text-xs text-slate-400 uppercase font-semibold">Identificación provisional mediante cepas tipo</p>
            <p class="text-lg font-extrabold text-white mt-1"><em>{primary_species}</em></p>
            <p class="text-xs text-emerald-400 font-mono">{primary_metrics}</p>
        </div>
        <div class="bg-slate-900 p-4 rounded-2xl border-l-4 border-cyan-500">
            <p class="text-xs text-slate-400 uppercase font-semibold">Regiones biosintéticas detectadas</p>
            <p class="text-2xl font-extrabold text-white mt-1">{total_bgcs} regiones</p>
            <p class="text-xs text-cyan-400 font-mono">antiSMASH 8.0</p>
        </div>
        <div class="bg-slate-900 p-4 rounded-2xl border-l-4 border-purple-500">
            <p class="text-xs text-slate-400 uppercase font-semibold">Priorización experimental</p>
            <p class="text-2xl font-extrabold text-white mt-1">Suspendida</p>
            <p class="text-xs text-purple-400 font-mono">No implica novedad química</p>
        </div>
        <div class="bg-slate-900 p-4 rounded-2xl border-l-4 border-amber-500">
            <p class="text-xs text-slate-400 uppercase font-semibold">Índice máximo BioBacillus</p>
            <p class="text-2xl font-extrabold text-white mt-1">N/D</p>
            <p class="text-xs text-amber-400 font-mono">No es un puntaje oficial ARTS</p>
        </div>
    </section>

    <!-- Gráficos -->
    <section class="grid grid-cols-1 lg:grid-cols-2 gap-6">
        <div class="bg-slate-900 p-5 rounded-2xl border border-slate-800">
            <h2 class="text-sm font-bold text-slate-200 mb-3">Distribución de BGCs por Clase Biosintética</h2>
            <div class="h-64"><canvas id="bgcChart"></canvas></div>
        </div>
        <div class="bg-slate-900 p-5 rounded-2xl border border-slate-800">
            <h2 class="text-sm font-bold text-slate-200 mb-3">Top 5 similitud global — etiquetas originales, no identificación</h2>
            <div class="h-64"><canvas id="aniChart"></canvas></div>
        </div>
    </section>

    <!-- Tabla de Priorización -->
    <section class="bg-slate-900 p-5 rounded-2xl border border-slate-800 space-y-4">
        <div class="flex flex-wrap justify-between items-center gap-3">
            <div>
                <h2 class="text-base font-bold text-white">Tabla integrada de evidencias de BGCs</h2>
                <p class="text-xs text-slate-400">Integración de antiSMASH 8.0, MIBiG 4.0, BiG-SCAPE 2.0 y ARTS 2.0</p>
            </div>
            <input type="text" id="searchBox" onkeyup="filterTable()" placeholder="Filtrar por tipo, metabolito o prioridad..." class="bg-slate-950 border border-slate-700 rounded-lg px-3 py-1.5 text-xs text-slate-200">
        </div>
        <div class="overflow-x-auto">
            <table id="bgcTable" class="w-full text-left text-xs text-slate-300">
                <thead class="bg-slate-950 text-slate-400 uppercase font-mono border-b border-slate-800">
                    <tr>
                        <th class="p-3">ID</th>
                        <th class="p-3">Ubicación</th>
                        <th class="p-3">Tipo BGC</th>
                        <th class="p-3">Mejor hit KCB (MIBiG)</th>
                        <th class="p-3">Coincidencia KCB</th>
                        <th class="p-3">Familia (BiG-SCAPE)</th>
                        <th class="p-3">Evidencias nativas ARTS</th>
                        <th class="p-3">Estado de priorización</th>
                    </tr>
                </thead>
                <tbody class="divide-y divide-slate-800 font-mono">
                    {table_rows_html}
                </tbody>
            </table>
        </div>
    </section>

    <script>
        new Chart(document.getElementById('bgcChart'), {{
            type: 'doughnut',
            data: {{
                labels: {chart_labels},
                datasets: [{{
                    data: {chart_values},
                    backgroundColor: ['#22c55e', '#06b6d4', '#a855f7', '#f59e0b', '#ec4899', '#3b82f6'],
                    borderColor: '#0f172a',
                    borderWidth: 2
                }}]
            }},
            options: {{ responsive: true, maintainAspectRatio: false, plugins: {{ legend: {{ position: 'bottom', labels: {{ color: '#cbd5e1' }} }} }} }}
        }});

        new Chart(document.getElementById('aniChart'), {{
            type: 'bar',
            data: {{
                labels: {ani_labels},
                datasets: [{{
                    label: '% Identidad ANI',
                    data: {ani_values},
                    backgroundColor: '#22c55e',
                    borderRadius: 6
                }}]
            }},
            options: {{
                responsive: true,
                maintainAspectRatio: false,
                scales: {{
                    y: {{ min: 80, max: 100, ticks: {{ color: '#94a3b8' }}, grid: {{ color: '#1e293b' }} }},
                    x: {{ ticks: {{ color: '#94a3b8' }}, grid: {{ display: false }} }}
                }},
                plugins: {{ legend: {{ display: false }} }}
            }}
        }});

        function filterTable() {{
            const q = document.getElementById('searchBox').value.toLowerCase();
            document.querySelectorAll('#bgcTable tbody tr').forEach(row => {{
                row.style.display = row.innerText.toLowerCase().includes(q) ? '' : 'none';
            }});
        }}
    </script>
{analytics_html_block}
{candidate_html}
{tree_html_block}
</body>
</html>
"""
    try:
        _pdf_path = report_path.with_suffix(".pdf")
        _fasta_list = fasta_candidates
        _fasta_file = _fasta_list[0] if _fasta_list else None
        _charts = charts_b64
        _tree = tree_b64
        generate_pdf_report(genome_stats, df_ani, df_bgcs, interest, _pdf_path, charts=_charts, tree_b64=_tree, functional_profile=functional_profile)
    except Exception as _e:
        import traceback
        print(f"[ERROR PDF] No se pudo generar el PDF: {_e}")
        traceback.print_exc()

    with open(report_path, "w", encoding="utf-8") as f:
        f.write(html_content)


# ==============================================================================
# 5. ORQUESTADOR PRINCIPAL
# ==============================================================================
def main():
    parser = argparse.ArgumentParser(
        description="BioBacillus v1.2.0 experimental: Identificación Taxonómica y Minería de BGCs en Bacillus."
    )
    parser.add_argument("-i", "--input", required=True, help="Genoma ensamblado en formato FASTA (.fasta/.fna/.gz)")
    parser.add_argument("-r", "--refs", required=True, help="Carpeta con genomas de referencia Bacillus para FastANI")
    parser.add_argument("-o", "--output", default="resultados_biobacillus", help="Carpeta de salida")
    parser.add_argument(
        "--interest",
        choices=["antimicrobial", "pgpr", "enzymes", "all"],
        default="antimicrobial",
        help="Criterio biotecnológico de priorización"
    )
    parser.add_argument("--strictness", choices=["relaxed", "strict"], default="relaxed", help="Rigurosidad antiSMASH")
    parser.add_argument("--pfam_dir", default=str(Path.home() / "BiG-SCAPE"), help="Ruta al directorio con Pfam-A.hmm")
    parser.add_argument("--arts_script", default=str(Path.home() / "arts" / "artspipeline1.py"), help="Ruta a artspipeline1.py")
    parser.add_argument("--arts_refdir", default=str(Path.home() / "arts" / "reference" / "firmicutes"), help="Ruta a referencias de ARTS 2.0")
    parser.add_argument("--arts_mode", choices=["rapido","exhaustivo"], default="rapido", help="Rápido sin filogenía; exhaustivo con especie confirmada")
    parser.add_argument("--arts_orgname", default=None, help="Nombre de organismo confirmado externamente para ARTS; no inferido de FastANI")
    parser.add_argument("--arts_knownhmms", default=None, help="Ruta explícita al HMM de resistencia ARTS")
    parser.add_argument("-t", "--threads", type=int, default=4, help="Número de hilos de CPU")

    args = parser.parse_args()
    if args.threads < 1: parser.error("Los hilos deben ser positivos")
    try: args.arts_mode,args.arts_orgname=validate_arts_mode(args.arts_mode,args.arts_orgname)
    except ValueError as exc: parser.error(str(exc))

    out_dir = Path(args.output).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    ref_dir = Path(args.refs).resolve()
    fasta_path = Path(prepare_fasta_input(args.input, str(out_dir))).resolve()

    print("=" * 70)
    print("  BIOBACILLUS v1.2.0 EXPERIMENTAL - PIPELINE DE MINERÍA GENÓMICA EN BACILLUS")
    print("=" * 70)

    # Paso 1: Validación
    print("\n[1/6] Validando integridad del genoma FASTA...")
    stats = validate_fasta(fasta_path)
    print(f"      OK -> {stats['file_name']} | {stats['size_mb']} Mb | {stats['contigs']} contigs | GC: {stats['gc_percent']}%")

    # Paso 2: Taxonomía (FastANI + BLAST)
    print("\n[2/6] Identificación taxonómica mediante FastANI y BLAST...")
    df_ani = run_fastani(fasta_path, ref_dir, out_dir, args.threads)
    df_blast = run_blast_markers(fasta_path, ref_dir, out_dir)
    if not df_ani.empty:
        print(f"      Referencia más cercana: {df_ani.iloc[0]['reference_name']} ({df_ani.iloc[0]['ani']:.2f}% ANI)")

    # Paso 3: antiSMASH + MIBiG
    print("\n[3/6] Predicción de BGCs y comparación con MIBiG (antiSMASH)...")
    asmash_dir = run_antismash(fasta_path, out_dir, args.strictness, args.threads)
    df_bgcs = parse_antismash_json(asmash_dir)
    print(f"      Regiones biosintéticas detectadas: {len(df_bgcs)}")

    # Paso 4: BiG-SCAPE 2.0
    print("\n[4/6] Agrupando en Familias Biosintéticas (BiG-SCAPE 2.0)...")
    bigscape_dir = run_bigscape(asmash_dir, out_dir, Path(args.pfam_dir), args.threads)
    df_bgcs = parse_bigscape_families(bigscape_dir, df_bgcs)

    # Paso 5: ARTS 2.0
    print("\n[5/6] Evaluando blancos de resistencia (ARTS 2.0)...")
    arts_dir = run_arts(asmash_dir, Path(args.arts_script), Path(args.arts_refdir), out_dir, args.threads, orgname=args.arts_orgname, knownhmms=Path(args.arts_knownhmms) if args.arts_knownhmms else None, arts_mode=args.arts_mode)
    df_bgcs = parse_arts_scores(arts_dir, df_bgcs, asmash_dir)
    if (out_dir/"arts_execution.log").is_file():
        df_bgcs.attrs["arts_log_quality"]=arts_log_quality((out_dir/"arts_execution.log").read_text(errors="replace"))

    # Paso 6: Integración, priorización y reporte final
    print("\n[6/6] Integrando resultados con Pandas/NumPy y generando reporte HTML...")
    df_final = prioritize_bgcs(df_bgcs, args.interest)

    # Exportar tablas CSV/TSV y reporte HTML
    export_evidence(out_dir, df_final)
    df_blast.to_csv(out_dir / "resumen_blast_marcadores.csv", index=False)
    df_ani.to_csv(out_dir / "resumen_taxonomia_fastani.csv", index=False)
    pd.DataFrame(type_panel_results(df_ani)).to_csv(out_dir/"fastani_cepas_tipo.csv",index=False)
    df_final.to_csv(out_dir / "resumen_bgcs_priorizados.csv", index=False)
    import hashlib
    from datetime import datetime, timezone
    digest = hashlib.sha256()
    with fasta_path.open("rb") as fh:
        for block in iter(lambda: fh.read(1024*1024), b""):
            digest.update(block)
    manifest = dict(version="1.2.0-experimental", utc=datetime.now(timezone.utc).isoformat(),
        parameters=vars(args), fasta=str(fasta_path), sha256=digest.hexdigest(),
        antismash_json=df_final.attrs.get("antismash_json"),
        tool_versions_observed=observed_versions(df_final,bigscape_dir),
        arts_execution=json.loads((out_dir/"arts_execution.json").read_text()) if (out_dir/"arts_execution.json").is_file() else None,
        arts_parse_warnings=df_final.attrs.get("arts_parse_warnings"),
        arts_native_bgc_available=df_final.attrs.get("arts_native_bgc_available"),
        arts_native_verified=df_final.attrs.get("arts_native_verified",False),
        arts_native_error=df_final.attrs.get("arts_native_error"),
        arts_known_available=df_final.attrs.get("arts_known_available"),
        type_panel=type_panel_results(df_ani),
        taxonomy=export_taxonomy(out_dir,df_ani),
        module_states=module_states(df_ani,df_final),
        integration_complete=integration_complete(module_states(df_ani,df_final)),
        arts_cds_verified=df_final.attrs.get("arts_cds_verified"),
        counts={c:df_final[c].value_counts(dropna=False).to_dict() for c in ("mibig_status","gcf_status","arts_status","priority_label")},
        warning="Versiones nulas no verificadas; contraste las salidas originales. Índice suspendido.")
    (out_dir/"manifest_run.json").write_text(json.dumps(manifest,indent=2,ensure_ascii=False,default=str),encoding="utf-8")
    report_html = out_dir / "Reporte_BioBacillus.html"
    generate_html_report(stats, df_ani, df_final, args.interest, report_html, fasta_path=fasta_path)
    profile_meta=json.loads((out_dir/"perfil_biotecnologico.json").read_text(encoding="utf-8"))
    manifest["functional_profile"]={k:profile_meta[k] for k in ("version","knowledge_version","knowledge_hashes","n_regions_with_association","n_hits_reviewed")}
    (out_dir/"manifest_run.json").write_text(json.dumps(manifest,indent=2,ensure_ascii=False,default=str),encoding="utf-8")

    print("\n" + "=" * 70)
    print("  INTEGRACIÓN COMPLETADA — revisar QC y evidencias" if manifest["integration_complete"] else "  ADVERTENCIA: INTEGRACIÓN INCOMPLETA — revisar estados y logs")
    print(json.dumps(manifest["module_states"],ensure_ascii=False))
    print(f"  - Tabla Taxonómica : {out_dir / 'resumen_taxonomia_fastani.csv'}")
    print(f"  - Tabla de BGCs    : {out_dir / 'resumen_bgcs_priorizados.csv'}")
    print(f"  - Dashboard HTML   : {report_html}")
    print("=" * 70)


if __name__ == "__main__":
    main()
