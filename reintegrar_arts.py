#!/usr/bin/env python3
"""Reintegra resultados existentes sin ejecutar herramientas externas ni tocar la corrida original."""
import argparse
import json
from pathlib import Path
import hashlib
import pandas as pd
import biobacillus_pipeline_3 as bb

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--run',required=True,type=Path)
    ap.add_argument('--arts',required=True,type=Path)
    ap.add_argument('--output',required=True,type=Path)
    ap.add_argument('--arts-log',type=Path,help='Log ARTS; por defecto arts_execution.log o arts-query.log')
    ap.add_argument("--fasta",type=Path,help="Ruta alternativa del FASTA original (se verifica SHA256)")
    ap.add_argument("--arts-orgname",help="Identidad de consulta confirmada en el árbol, si se conoce")
    args=ap.parse_args(); run=args.run.resolve(); arts=args.arts.resolve(); out=args.output.resolve()
    if out.exists(): raise FileExistsError(f'Use un directorio nuevo: {out}')
    manifest=json.loads((run/'manifest_run.json').read_text())
    if args.arts_log is None:
        candidates=[run/'arts_execution.log',arts/'arts-query.log'] if arts==run/'arts_out' else [arts/'arts-query.log']
        args.arts_log=next((p for p in candidates if p.is_file()),None)
        if args.arts_log is None: raise ValueError('Indique --arts-log')
    log=args.arts_log.read_text(encoding='utf-8',errors='replace')
    if 'SUCCESS! job finished' not in log: raise ValueError('No se confirmó el fin de ARTS en el registro')
    fasta=args.fasta or Path(manifest['fasta'])
    if not fasta.is_file(): raise FileNotFoundError(fasta)
    if hashlib.sha256(fasta.read_bytes()).hexdigest()!=manifest['sha256']: raise ValueError('FASTA diferente de la corrida original')
    asm=run/'antismash_out'; d=bb.parse_antismash_json(asm)
    d=bb.parse_bigscape_families(run/'bigscape_out',d)
    d=bb.parse_arts_scores(arts,d,asm)
    if not d.attrs.get('arts_cds_verified') or d.attrs.get('arts_parse_warnings')!=0 or not d.attrs.get('arts_raw_hits'):
        raise ValueError('No se pudo verificar la correspondencia de las ocurrencias ARTS con el GenBank original')
    d.attrs["arts_log_quality"]=bb.arts_log_quality(log)
    if args.arts_orgname:
        if d.attrs.get("arts_phylogeny_state")=="no_evaluada":
            print("[INFO] La filogenía no fue ejecutada; el nombre no la activa retrospectivamente.")
        else: d.attrs["arts_confirmed_orgname"]=args.arts_orgname
    d.attrs["arts_execution_status"]="exportado_log_verificado"
    d=bb.prioritize_bgcs(d,manifest['parameters']['interest'])
    ani=pd.read_csv(run/'resumen_taxonomia_fastani.csv')
    out.mkdir(parents=True)
    bb.export_evidence(out,d)
    d.to_csv(out/'resumen_bgcs_priorizados.csv',index=False)
    ani.to_csv(out/'resumen_taxonomia_fastani.csv',index=False)
    pd.DataFrame(bb.type_panel_results(ani)).to_csv(out/'fastani_cepas_tipo.csv',index=False)
    taxonomy=bb.export_taxonomy(out,ani)
    bb.generate_html_report(bb.validate_fasta(fasta),ani,d,manifest['parameters']['interest'],out/'Reporte_BioBacillus.html',fasta_path=fasta)
    (out/'manifest_reintegracion.json').write_text(json.dumps({'version':'1.2.0-experimental','run_original':str(run),'arts_source':str(arts),'arts_log':str(args.arts_log.resolve()),'arts_log_sha256':hashlib.sha256(args.arts_log.read_bytes()).hexdigest(),'coretable_sha256':hashlib.sha256(next(arts.rglob('coretable.json')).read_bytes()).hexdigest(),'fasta_sha256':manifest['sha256'],'cds_verified':True,'arts_occurrences':len(d.attrs['arts_raw_hits']),'arts_native_bgc_available':d.attrs.get('arts_native_bgc_available'),'tool_versions_observed':bb.observed_versions(d,run/'bigscape_out'),'arts_native_verified':d.attrs.get('arts_native_verified',False),'arts_native_error':d.attrs.get('arts_native_error'),'arts_log_quality':d.attrs['arts_log_quality'],'taxonomy':taxonomy,'module_states':bb.module_states(ani,d),'integration_complete':bb.integration_complete(bb.module_states(ani,d)),'functional_profile':{k:json.loads((out/'perfil_biotecnologico.json').read_text(encoding='utf8'))[k] for k in ('version','knowledge_version','knowledge_hashes','n_regions_with_association','n_hits_reviewed')},'priority_suspended':True,'note':'No se recalculó FastANI; se reutilizó el análisis existente. Árbol solo si se identifica inequívocamente la consulta.'},indent=2,ensure_ascii=False))
    print(f'Reintegración completada: {out}')
if __name__=='__main__': main()
