#!/usr/bin/env python3
"""Regression against the two provided real DMW1 runs, no external bioinformatics commands."""
import argparse
from pathlib import Path
import tempfile
import json
import pandas as pd
from Bio import SeqIO
import biobacillus_pipeline_3 as bb

ap=argparse.ArgumentParser(description=__doc__)
ap.add_argument('--run',type=Path,required=True)
ap.add_argument('--arts',type=Path,required=True)
ap.add_argument('--log',type=Path,required=True)
ap.add_argument('--output',type=Path,required=True)
ap.add_argument('--mode',choices=['rapido','exhaustivo'],required=True,help='Modo de la salida ARTS que se valida')
a=ap.parse_args(); a.output.mkdir(parents=True,exist_ok=False)
asm=a.run/'antismash_out'; gbk=next(p for p in asm.glob('*.gbk') if '.region' not in p.name)
m=bb.prepare_arts_gbk(asm,a.output/'adapted_test.gbk','Bacillus velezensis')
assert m['cds']==3820 and len(m['regions'])==15 and m['records']==1
print('Adaptador: 3820 CDS y 15 regiones; secuencias y CDS idénticos en round-trip.')
d=bb.parse_antismash_json(asm); assert len(d)==15 and len(d.attrs['mibig_hits'])==189
d=bb.parse_bigscape_families(a.run/'bigscape_out',d); assert (d.gcf_status=='asignada').sum()==15
d=bb.parse_arts_scores(a.arts,d,asm)
assert d.attrs['arts_cds_verified'] and d.attrs['arts_parse_warnings']==0 and d.attrs.get('arts_native_verified'),d.attrs.get('arts_native_error')
assert len(d.attrs['arts_raw_hits'])==535
assert len(d.attrs['arts_known_hits'])==43 and d.attrs['arts_known_summary_count']==34 and len(d.attrs['arts_native_hits'])==61
assert d.arts_native_core.sum()==53 and d.arts_native_resmodel.sum()==8
expected={('Region_05','TIGR00079'),('Region_14','TIGR00225'),('Region_15','TIGR00710')}
if a.mode=='exhaustivo': expected.add(('Region_03','TIGR02937'))
assert d.attrs['arts_phylogeny_state']==('no_evaluada' if a.mode=='rapido' else 'evaluada_QC_pendiente')
if a.mode=='rapido':
    assert all(h['phylogeny'] is None for h in d.attrs['arts_raw_hits'])
    assert d.arts_phylogeny.isna().all() and d.arts_overlap_phylogeny.isna().all()
    assert all(h['phylogeny_occurrence'] is None for h in d.attrs['arts_candidates'])
assert {(h['bgc_id'],h['model_id']) for h in d.attrs['arts_candidates']}==expected
print(f'Integración real {a.mode}: 189 KCB, 15 GCF, 535 core, 53 asociaciones core nativas, 8 HMM regionales, 34 filas resumen HMM / 43 asociaciones modelo-CDS, {len(expected)} candidatos.')
log=a.log.read_text(errors='replace'); d.attrs['arts_log_quality']=bb.arts_log_quality(log); assert d.attrs['arts_log_quality']['success_marker']; print('Advertencias de matriz:',d.attrs['arts_log_quality']['matrix_warnings'])
d.attrs['arts_execution_status']='exportado_log_verificado'
d=bb.prioritize_bgcs(d,'all'); assert d.priority_score.isna().all()
bb.export_evidence(a.output,d); d.to_csv(a.output/'resumen_bgcs_priorizados.csv',index=False)
ani=pd.read_csv(a.run/'resumen_taxonomia_fastani.csv'); print('Panel cepas tipo del análisis reutilizado:', bb.type_panel_results(ani))
assert bb.integration_complete(bb.module_states(ani,d))
print('Versiones observadas:',bb.observed_versions(d,a.run/'bigscape_out'))
# Reconstructed FASTA for rendering test ONLY; original checksum not claimed.
fasta=a.output/'DMW1_reconstruido_prueba.fasta'; SeqIO.write(list(SeqIO.parse(gbk,'genbank')),fasta,'fasta')
report=a.output/'Reporte_BioBacillus.html'; bb.generate_html_report(bb.validate_fasta(fasta),ani,d,'all',report,fasta_path=fasta)
assert report.exists() and report.with_suffix('.pdf').exists()
assert 'TIGR00225' in report.read_text() and 'Suspendida' in report.read_text()
if a.mode=='rapido': assert 'No evaluada' in report.read_text()
print('Estado de integración:',bb.module_states(ani,d))
print('HTML y PDF generados. FASTA reconstruido desde GBK únicamente para prueba de reporte.')
print('VALIDACIÓN DMW1: OK. No se reejecutaron herramientas externas.')

profile=json.loads((a.output/'perfil_biotecnologico.json').read_text())
assert profile['n_hits_reviewed']==189 and profile['n_regions_with_association']==8
assert profile['n_no_kcb']==5
assert {(x['bgc_id'],x['family_key']) for x in profile['associations']}=={('Region_02','surfactina'),('Region_05','macrolactina'),('Region_06','bacilaeno'),('Region_07','fengicina'),('Region_07','iturina'),('Region_10','difficidina'),('Region_12','bacilibactina'),('Region_12','amilociclicina'),('Region_13','lantipeptidos'),('Region_15','bacilisina')}
assert {x['key']:x['region_count'] for x in profile['profiles']}=={'biocontrol':7,'vegetal':2,'biosurfactantes':1,'insectos':0,'enzimas':0}
assert {x['bgc_id'] for x in profile['exploration']}=={'Region_03','Region_04','Region_08','Region_09','Region_11','Region_14'}
assert 'Perfil biotecnológico' in report.read_text() and 'Anexo técnico' in report.read_text()
print('Interpretación funcional: 189 hits revisados, 8 regiones con asociaciones, 10 familias/región, 6 regiones exploratorias. OK.')
