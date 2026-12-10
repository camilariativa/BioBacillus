#!/usr/bin/env python3
"""Auditoría local opcional: contrasta cada referencia con el panel de tres cepas tipo.
No modifica ni reclasifica los FASTA. Los nombres de archivo no certifican procedencia.
"""
import argparse
import hashlib
import json
import re
from pathlib import Path
import subprocess
import pandas as pd
import biobacillus_pipeline_3 as bb


def inventory(ref_dir):
    files=sorted(p.resolve() for p in Path(ref_dir).iterdir() if p.is_file() and p.suffix.lower() in ('.fna','.fasta','.fa'))
    if not files: raise ValueError('No hay FASTA de referencia')
    rows=[]
    for f in files:
        digest=hashlib.sha256()
        with f.open('rb') as fh:
            header=fh.readline(); digest.update(header)
            for chunk in iter(lambda:fh.read(1024*1024),b''): digest.update(chunk)
        if not header.startswith(b'>'): raise ValueError(f'No parece un FASTA: {f}')
        rows.append(dict(path=str(f),reference_name=f.stem,label_species=bb.reference_species_label(f.stem),first_header=header.decode('utf-8',errors='replace').strip(),sha256=digest.hexdigest()))
    return rows


def select_panel(rows):
    # Match accession strings only. A local filename is not proof of provenance.
    selected=[]
    for accession,species in bb.TYPE_PANEL.items():
        base=accession.split('.')[0]
        pattern=r"(?<![A-Za-z0-9])("+re.escape(base)+r"(?:\.\d+)?)(?![A-Za-z0-9.])"
        matches=[(r,m.group(1)) for r in rows if (m:=re.search(pattern,r['reference_name']))]
        if len(matches)!=1 or matches[0][1] not in (base,accession):
            raise ValueError('Referencia tipo ausente, duplicada o versión distinta: '+accession)
        r,observed=matches[0]
        selected.append(dict(path=r['path'],accession_expected=accession,accession_observed=observed,version_status='exacta' if observed==accession else 'sin_version_verificar',species=species))
    return selected


def summarize(rows, comparisons):
    summary=[]
    detail=[]
    for r in rows:
        subset=comparisons[comparisons['query']==r['path']].copy()
        t=bb.taxonomy_result(subset)
        label=r['label_species']; inferred=t['species']
        status=('etiqueta_discrepante_revisar' if label and inferred and label!=inferred else
                'etiqueta_concordante_panel' if label and inferred else 'sin_etiqueta_comparable' if inferred else 'no_resuelto_por_panel')
        summary.append(dict(**r,species_provisional=inferred,assignment_status=t['status'],ani=t['ani'],af=t['af'],audit_status=status))
        for p in t['panel']: detail.append(dict(query=r['path'],**p))
    return pd.DataFrame(summary),pd.DataFrame(detail)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--ref-dir',type=Path,required=True); ap.add_argument('--output',type=Path,required=True)
    ap.add_argument('--threads',type=int,default=8)
    args=ap.parse_args()
    if args.threads<1: ap.error('--threads debe ser positivo')
    rows=inventory(args.ref_dir); panel=select_panel(rows)
    out=args.output.resolve(); out.mkdir(parents=True,exist_ok=False)
    pd.DataFrame(rows).to_csv(out/'inventario_referencias.csv',index=False)
    (out/'panel_referencias.json').write_text(json.dumps(panel,indent=2,ensure_ascii=False))
    q=out/'queries.txt'; r=out/'panel.txt'; raw=out/'fastani_auditoria.tsv'
    q.write_text('\n'.join(x['path'] for x in rows)+'\n'); r.write_text('\n'.join(x['path'] for x in panel)+'\n')
    cmd=['conda','run','--no-capture-output','-n','genoma_basico','fastANI','--ql',str(q),'--rl',str(r),'-o',str(raw),'-t',str(args.threads)]
    print('Auditando',len(rows),'referencias contra',len(panel),'cepas tipo:',flush=True)
    with (out/'auditoria.log').open('w') as log:
        log.write(json.dumps(cmd)+'\n'); log.flush()
        proc=subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,text=True)
    if proc.returncode!=0 or not raw.is_file(): raise RuntimeError('FastANI no completó la auditoría; revisar auditoria.log')
    cols=['query','reference','ani','fragments_mapped','total_fragments']
    d=pd.read_csv(raw,sep='\t',names=cols) if raw.stat().st_size else pd.DataFrame(columns=cols)
    d['reference_name']=d['reference'].map(lambda x:Path(x).stem)
    d['alignment_fraction']=100*d['fragments_mapped']/d['total_fragments']
    summary,detail=summarize(rows,d)
    summary.to_csv(out/'auditoria_referencias.csv',index=False); detail.to_csv(out/'auditoria_panel_detalle.csv',index=False)
    print(summary.audit_status.value_counts().to_string()); print('Auditoría local; revisar discrepancias con metadatos NCBI y taxonomía independiente. No se modificó ningún FASTA.')

if __name__=='__main__': main()
