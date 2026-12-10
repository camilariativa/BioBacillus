"""Pruebas unitarias sin Conda. Fixtures sintéticos, no datos de referencia biológica."""
import json
import tempfile
import unittest
from pathlib import Path
import pandas as pd
import biobacillus_pipeline_3 as bb


class IntegrationTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.a = self.root / 'antismash_out'
        self.a.mkdir()
        self.b = self.root / 'bigscape_out'
        self.b.mkdir()
        self.r = self.root / 'arts_out'
        self.r.mkdir()
        areas = [{'region_number':i,'start':(i-1)*20000+100,'end':(i-1)*20000+5000,'products':['NRPS']} for i in range(1,12)]
        hits = [{'region_number':1,'ranking':[[{'accession':'BGC0000001','description':'A'}, {'similarity':100}], [{'accession':'BGC0000002','description':'B'}, {'similarity':80}]]}, {'region_number':2,'ranking':[]}, {'region_number':3,'ranking':[[{'accession':'BGC0000003','description':'C'},{}]]}]
        data={'records':[{'id':'CP123.1','areas':areas,'modules':{'antismash.modules.clusterblast':{'knowncluster':{'results':hits}}}},{'id':'CP124.1','areas':[{'start':100,'end':5000,'products':['other']}], 'modules':{}}]}
        (self.a/'input.json').write_text(json.dumps(data))
        self.df=bb.parse_antismash_json(self.a)

    def tearDown(self): self.tmp.cleanup()

    def test_multihits(self):
        self.assertEqual(len(self.df),12)
        self.assertEqual(self.df.iloc[0].mibig_hit_count,2)
        self.assertEqual(self.df.iloc[0].mibig_all_ids,'BGC0000001; BGC0000002')
        self.assertEqual(len(self.df.attrs['mibig_hits']),3)
        self.assertEqual(self.df.iloc[-1].region_key,'CP124.1.region001')

    def test_missing_not_zero(self):
        self.assertEqual(self.df.iloc[1].mibig_status,'sin_coincidencias')
        self.assertTrue(pd.isna(self.df.iloc[1].mibig_similarity_pct))
        self.assertEqual(self.df.iloc[2].mibig_status,'metrica_parcial_o_ausente')
        self.assertEqual(self.df.iloc[3].mibig_status,'sin_resultado_de_region')
        self.assertEqual(self.df.iloc[-1].mibig_status,'modulo_no_disponible')

    def test_bigscape_no_artificial_families(self):
        d=bb.parse_bigscape_families(self.b,self.df)
        self.assertTrue((d.gcf_family=='N/D').all())
        self.assertTrue((d.gcf_status=='sin_archivo_clustering').all())

    def test_bigscape_exact_ids(self):
        (self.b/'clustering_c0.30.tsv').write_text('GBK\tFamily\nCP123.1.region011.gbk\tF11\nCP123.1.region001.gbk\tF1\nCP124.1.region001.gbk\tF2\n')
        (self.b/'annotations.tsv').write_text('GBK\tFamily\nCP123.1.region001.gbk\tWRONG\n')
        d=bb.parse_bigscape_families(self.b,self.df)
        self.assertEqual(d.iloc[0].gcf_family,'F1')
        self.assertEqual(d.iloc[10].gcf_family,'F11')
        self.assertEqual(d.iloc[11].gcf_family,'F2')
        self.assertEqual(d.iloc[1].gcf_family,'N/D')

    def test_bigscape_multiple_cutoffs(self):
        for cutoff in ('0.30','0.60'):
            (self.b/f'clustering_c{cutoff}.tsv').write_text('cluster_id\tgcf_id\nCP123.1.region001\tF1\n')
        d=bb.parse_bigscape_families(self.b,self.df)
        self.assertEqual(d.iloc[0].gcf_status,'multiples_asignaciones_revisar')
        self.assertEqual(d.iloc[0].gcf_family,'N/D')

    def test_missing_arts_no_priority(self):
        d=bb.prioritize_bgcs(bb.parse_arts_scores(self.r,self.df),'all')
        self.assertTrue(d.arts_score.isna().all())
        self.assertTrue(d.arts_hits.isna().all())
        self.assertTrue(d.priority_score.isna().all())
        self.assertTrue(d.interest_match.all())

    def test_arts_synthetic_trace(self):
        a='CP123.1 sample|-|-|loc|100 300 1 # ID=1_1|Type=CDS'
        b='CP123.1 sample|-|-|loc|200 400 -1 # ID=1_2|Type=CDS'
        j={'seqs':{'1':['1','Model_A','scaffold_1',100,300,1,a,100], '2':['2','Model_A','scaffold_1',200,400,-1,b,100]},
           'data':[{'coregene':'Model_A','description':'test','duplicate':'Yes','phylogeny':'Yes','hits':['1','2'],'phylhits':{'2':[['x']]},'proxhits':[],'known_hit':'N/A'}]}
        (self.r/'coretable.json').write_text(json.dumps(j))
        (self.r/'bgctable.json').write_text(json.dumps({'data':[]}))
        d=bb.parse_arts_scores(self.r,self.df)
        self.assertEqual(d.iloc[0].arts_hits,2)
        self.assertTrue(pd.isna(d.iloc[0].arts_score))
        self.assertEqual(d.iloc[0].arts_overlap_phylogeny,1)
        self.assertEqual(len(d.attrs['arts_details']),2)
        self.assertEqual([h['phylogeny'] for h in d.attrs['arts_details']],[False,True])
        self.assertTrue(pd.isna(d.iloc[0].arts_bgc_proximity))
        self.assertTrue(pd.isna(d.iloc[0].arts_known_target))
        self.assertEqual(d.iloc[0].arts_status,'sin_BGC_nativos')
        self.assertEqual(d.iloc[1].arts_hits,0)
        self.assertEqual(d.iloc[11].arts_hits,0)
        self.assertTrue(bb.prioritize_bgcs(d,'all').priority_score.isna().all())

    def test_arts_bad_schema(self):
        (self.r/'coretable.json').write_text('{"wrong":[] }')
        d=bb.parse_arts_scores(self.r,self.df)
        self.assertTrue(d.arts_score.isna().all())
        self.assertTrue((d.arts_status=='formato_JSON_no_reconocido').all())

    def test_arts_bad_coordinate(self):
        j={'seqs':{'1':['1','Model_A','scaffold_1',100,300,1,'CP123.1 sample|-|-|loc|200 300 1',100]},
           'data':[{'coregene':'Model_A','duplicate':'Yes','phylogeny':'No','hits':['1'],'proxhits':[],'known_hit':'N/A'}]}
        (self.r/'coretable.json').write_text(json.dumps(j))
        d=bb.parse_arts_scores(self.r,self.df)
        self.assertTrue(d.arts_score.isna().all())
        self.assertTrue((d.arts_status=='parseo_parcial_no_puntuar').all())

    def test_arts_tsv_only(self):
        (self.r/'coretable.tsv').write_text('Core_gene\tDuplication\nModel_A\tYes\n')
        d=bb.parse_arts_scores(self.r,self.df)
        self.assertTrue((d.arts_status=='solo_TSV_sin_detalle').all())
        self.assertTrue(d.arts_score.isna().all())

    def test_arts_output_precreated(self):
        from unittest.mock import patch, MagicMock
        (self.a/'genome.gbk').write_text('synthetic input')
        script=self.root/'arts.py'; script.write_text('pass')
        refs=self.root/'refs'; refs.mkdir()
        output=self.root/'new_run'; output.mkdir()
        proc=MagicMock(); proc.__enter__.return_value=proc; proc.stdout=['Records: 1; CDS features: 3; Clusters: 12\n','SUCCESS! job finished\n']; proc.wait.return_value=0
        def start(cmd, **kwargs):
            target=Path(cmd[cmd.index('-rd')+1]); self.assertTrue(target.is_dir())
            (target/'tables').mkdir(); (target/'tables'/'coretable.json').write_text('{}')
            return proc
        with patch.object(bb.subprocess,'Popen',side_effect=start), patch.object(bb,'prepare_arts_gbk',return_value={'records':1,'cds':3,'regions':[{}]*12}):
            target=bb.run_arts(self.a,script,refs,output)
        self.assertTrue((target/'tables'/'coretable.json').exists())
        self.assertTrue((output/'arts_execution.log').exists())
        self.assertEqual(json.loads((output/'arts_execution.json').read_text())['status'],'exportado')

    def test_tax_ambiguity(self):
        d=pd.DataFrame({'ani':[98.5086,98.4535],'alignment_fraction':[94.93,92.62],'reference_name':['Bacillus_amyloliquefaciens_GKT04','Bacillus_velezensis_FZB42']})
        self.assertIn('ambigua',bb.taxonomic_summary(d))
        self.assertIn('no determinada',bb.taxonomic_summary(d.assign(alignment_fraction=20)))

    def test_type_panel_unique_and_incomplete(self):
        d=pd.DataFrame({'reference_name':list(bb.TYPE_PANEL)+['Bacillus_amyloliquefaciens_GKT04'],'ani':[93,98,92,99], 'alignment_fraction':[90,90,90,90]})
        self.assertIn('panel de tres cepas tipo: Bacillus velezensis',bb.taxonomic_summary(d))
        self.assertNotIn('panel de tres cepas tipo:',bb.taxonomic_summary(d.iloc[1:]))
        self.assertIn('ambigua',bb.taxonomic_summary(d.assign(ani=[98,98,92,99])))

    def test_adapter_two_contigs_and_cds(self):
        from Bio import SeqIO
        from Bio.Seq import Seq
        from Bio.SeqRecord import SeqRecord
        from Bio.SeqFeature import SeqFeature, FeatureLocation
        records=[]
        for contig,g in self.df.groupby('contig',sort=False):
            rec=SeqRecord(Seq('A'*250000),id=contig,description='synthetic'); rec.annotations['molecule_type']='DNA'
            rec.features=[SeqFeature(FeatureLocation(100,300,strand=1),type='CDS',qualifiers={'gene':['test']})]
            for _,r in g.iterrows(): rec.features.append(SeqFeature(FeatureLocation(int(r.start),int(r.end)),type='region',qualifiers={'region_number':[str(r.region_number)],'product':[r.cluster_type]}))
            records.append(rec)
        SeqIO.write(records,self.a/'genome.gbk','genbank')
        target=self.root/'adapted.gbk'; m=bb.prepare_arts_gbk(self.a,target,'Bacillus velezensis')
        self.assertEqual(len(m['regions']),12); self.assertEqual(m['cds'],2)
        self.assertEqual(len({r['cluster_id'] for r in m['regions']}),12)
        self.assertEqual(sum(f.type=='cluster' for r in SeqIO.parse(target,'genbank') for f in r.features),12)

    def test_fasta_duplicate_rejected(self):
        p=self.root/'dup.fasta'; p.write_text('>a\nATCG\n>a\nTTGG\n')
        with self.assertRaises(ValueError):bb.validate_fasta(p)

    def test_evidence_exports_and_html(self):
        d=bb.prioritize_bgcs(bb.parse_arts_scores(self.r,bb.parse_bigscape_families(self.b,self.df)),'all')
        bb.export_evidence(self.root,d)
        self.assertEqual(len(pd.read_csv(self.root/'mibig_hits_detalle.csv')),3)
        self.assertEqual(len(pd.read_csv(self.root/'arts_asociaciones_detalle.csv')),0)
        p=self.root/'input.fasta'; p.write_text('>CP123.1\n'+'A'*220000+'\n>CP124.1\n'+'A'*6000+'\n')
        stats=bb.validate_fasta(p)
        ani=pd.DataFrame(columns=['reference_name','ani','alignment_fraction'])
        out=self.root/'Reporte_BioBacillus.html'
        bb.generate_html_report(stats,ani,d,'all',out,fasta_path=p)
        self.assertIn('sin_coretable',out.read_text())
        self.assertIn('N/D',out.read_text())
        # reportlab is already an optional dependency of v1.0.
        try: import reportlab
        except ImportError: return
        self.assertTrue(out.with_suffix('.pdf').exists())

    def test_arts_na_preserves_duplication_and_occurrence(self):
        entry='CP123.1 sample|-|-|loc|100 300 1 # ID=1_1|Type=CDS'
        model={'coregene':'Model_A','duplicate':'Yes','phylogeny':'N/A','hits':['1'],'proxhits':[],'known_hit':'N/A'}
        j={'seqs':{'1':['1','Model_A','scaffold_1',100,300,1,entry,100]},'data':[model]}
        (self.r/'coretable.json').write_text(json.dumps(j))
        (self.root/'arts_execution.json').write_text(json.dumps({'status':'exportado','success_marker':True,'phylogeny_requested':False}))
        d=bb.parse_arts_scores(self.r,self.df)
        self.assertEqual(d.attrs['arts_parse_warnings'],0)
        self.assertEqual(d.attrs['arts_phylogeny_state'],'no_evaluada')
        self.assertEqual(d.iloc[0].arts_hits,1)
        self.assertTrue(pd.isna(d.iloc[0].arts_phylogeny))
        self.assertTrue(pd.isna(d.iloc[0].arts_overlap_phylogeny))
        self.assertIsNone(d.attrs['arts_raw_hits'][0]['phylogeny'])
        self.assertEqual(bb.phylogeny_label(None),'No evaluada')
        self.assertEqual(bb.phylogeny_label(False),'No reportado')

    def test_arts_na_without_duplication_not_positive(self):
        j={'seqs':{'1':['1','Model_A','scaffold_1',100,300,1,'CP123.1 sample|-|-|loc|100 300 1',100]},'data':[{'coregene':'Model_A','duplicate':'No','phylogeny':'N/A','hits':['1'],'proxhits':[],'known_hit':'N/A'}]}
        (self.r/'coretable.json').write_text(json.dumps(j))
        d=bb.parse_arts_scores(self.r,self.df)
        self.assertEqual(d.iloc[0].arts_hits,0)
        self.assertEqual(d.attrs['arts_phylogeny_state'],'no_evaluada')
        self.assertEqual(d.attrs['arts_parse_warnings'],0)

    def test_arts_invalid_phylogeny_is_not_na(self):
        j={'seqs':{'1':['1','Model_A','scaffold_1',100,300,1,'CP123.1 sample|-|-|loc|100 300 1',100]},'data':[{'coregene':'Model_A','duplicate':'No','phylogeny':'garbage','hits':['1'],'proxhits':[]}]}
        (self.r/'coretable.json').write_text(json.dumps(j))
        d=bb.parse_arts_scores(self.r,self.df)
        self.assertGreater(d.attrs['arts_parse_warnings'],0)
        self.assertTrue(d.attrs['arts_parse_issues'])
        self.assertTrue(pd.isna(d.iloc[0].arts_hits))

    def test_type_panel_historical_dsm7(self):
        d=pd.DataFrame({'reference_name':['Bacillus_amyloliquefaciens_DSM7_GCF_000196735','Bacillus_velezensis_KCTC_13012_GCF_001267695.1','Bacillus_siamensis_KCTC_13613_GCF_000262045.1','Bacillus_amyloliquefaciens_GKT04'],'ani':[93.9138,98.10,94.25,98.5086],'alignment_fraction':[1161/1341*100,91.72,85.98,94.93]})
        panel=bb.type_panel_results(d)
        self.assertEqual(panel[0]['version_status'],'sin_version_verificar')
        self.assertAlmostEqual(panel[0]['af'],86.5771812,places=5)
        self.assertIn('panel de tres cepas tipo: Bacillus velezensis',bb.taxonomic_summary(d))
        self.assertIn('verificar procedencia',bb.taxonomic_summary(d))
        d.loc[0,'reference_name']='Bacillus_amyloliquefaciens_DSM7_GCF_000196735.2'
        self.assertEqual(bb.type_panel_results(d)[0]['status'],'version_distinta_revisar')
        self.assertNotIn('panel de tres cepas tipo: Bacillus velezensis',bb.taxonomic_summary(d))
        d.loc[0,'reference_name']='GCF_0001967350'
        self.assertEqual(bb.type_panel_results(d)[0]['status'],'sin_resultado')

    def test_duplicate_type_panel(self):
        d=pd.DataFrame({'reference_name':['GCF_000196735','GCF_000196735.1'],'ani':[94,94],'alignment_fraction':[86,86]})
        self.assertEqual(bb.type_panel_results(d)[0]['status'],'duplicado')

    def test_explicit_arts_modes(self):
        self.assertEqual(bb.validate_arts_mode('rapido','Bacillus velezensis'),('rapido','Bacillus velezensis'))
        self.assertEqual(bb.validate_arts_mode('rapido',''),('rapido',None))
        self.assertEqual(bb.validate_arts_mode('exhaustivo','Bacillus velezensis'),('exhaustivo','Bacillus velezensis'))
        for mode,name in [('exhaustivo',''),('exhaustivo','Bacillus sp.'),('invalid','Bacillus velezensis')]:
            with self.assertRaises(ValueError): bb.validate_arts_mode(mode,name)

    def test_modes_command_options(self):
        from unittest.mock import patch, MagicMock
        (self.a/'genome.gbk').write_text('synthetic input')
        script=self.root/'arts.py'; script.write_text('pass')
        refs=self.root/'refs'; refs.mkdir()
        for mode,expected in [('rapido','kres'),('exhaustivo','kres,phyl')]:
            output=self.root/mode; output.mkdir()
            proc=MagicMock(); proc.__enter__.return_value=proc; proc.stdout=['Records: 1; CDS features: 3; Clusters: 12\n','SUCCESS! job finished\n']; proc.wait.return_value=0
            def start(cmd, **kwargs):
                self.assertEqual(cmd[cmd.index('-opt')+1],expected)
                target=Path(cmd[cmd.index('-rd')+1]); (target/'tables').mkdir(); (target/'tables'/'coretable.json').write_text('{}')
                return proc
            with patch.object(bb.subprocess,'Popen',side_effect=start), patch.object(bb,'prepare_arts_gbk',return_value={'records':1,'cds':3,'regions':[{}]*12}):
                bb.run_arts(self.a,script,refs,output,orgname='Bacillus velezensis',arts_mode=mode)
            self.assertEqual(json.loads((output/'arts_execution.json').read_text())['phylogeny_requested'],mode=='exhaustivo')

    def test_web_rejects_exhaustive_without_identity(self):
        import io
        try: import flask
        except ImportError: self.skipTest("Flask no instalado en el entorno de pruebas")
        import app_biobacillus as web
        client=web.app.test_client()
        response=client.post('/run',data={'genome_file':(io.BytesIO(b'>a\nATGC\n'),'test.fasta'),'arts_mode':'exhaustivo'},content_type='multipart/form-data')
        self.assertEqual(response.status_code,400)
        self.assertIn('identidad',response.json['error'])
        self.assertIn('name="arts_mode"',client.get('/').get_data(as_text=True))

    def test_integration_status_not_success_for_missing_arts(self):
        d=bb.prioritize_bgcs(bb.parse_arts_scores(self.r,bb.parse_bigscape_families(self.b,self.df)),'all')
        ani=pd.DataFrame({'reference_name':['GCF_000196735.1'],'ani':[94],'alignment_fraction':[86]})
        states=bb.module_states(ani,d)
        self.assertFalse(bb.integration_complete(states))
        self.assertEqual(states['ARTS_integracion'],'sin_evidencia_verificada')

    def test_v114_primary_not_top_reference(self):
        d=pd.DataFrame({'reference_name':['Bacillus_amyloliquefaciens_GKT04_GCF_019396925.1','Bacillus_velezensis_KCTC_13012_GCF_001267695.1','Bacillus_siamensis_KCTC_13613_GCF_000262045.1','Bacillus_amyloliquefaciens_DSM7_GCF_000196735'], 'ani':[98.5086,98.10,94.25,93.9138], 'alignment_fraction':[94.93,91.72,85.98,86.58]})
        t=bb.taxonomy_result(d)
        self.assertEqual(t['species'],'Bacillus velezensis')
        self.assertEqual(t['best_reference']['label_species'],'Bacillus amyloliquefaciens')
        self.assertEqual(len(t['discordant_references']),1)
        self.assertEqual(t['discordant_references'][0]['ani'],98.5086)
        self.assertEqual(bb.taxonomy_result(d.iloc[:3])['species'],None)
        self.assertEqual(bb.taxonomy_result(d.assign(ani=[98.5,98.1,98.0,93.9]))['status'],'ambigua')
        self.assertEqual(bb.taxonomy_result(d.assign(ani=[98.5,94,94,93.9]))['status'],'sin_compatibilidad_panel')
        self.assertEqual(bb.export_taxonomy(self.root,d)['species'],'Bacillus velezensis')
        self.assertTrue((self.root/'fastani_etiquetas_discrepantes.csv').exists())
        self.assertEqual(bb.taxonomy_result(d.iloc[0:0])['status'],'sin_resultados')

    def test_v114_audit_no_relabel(self):
        import auditar_referencias as audit
        refs=self.root/'refs'; refs.mkdir()
        names=['Bacillus_amyloliquefaciens_DSM7_GCF_000196735','Bacillus_velezensis_KCTC_13012_GCF_001267695.1','Bacillus_siamensis_KCTC_13613_GCF_000262045.1','Bacillus_amyloliquefaciens_GKT04']
        for name in names: (refs/(name+'.fna')).write_text('>test\nATGC\n')
        rows=audit.inventory(refs); panel=audit.select_panel(rows)
        self.assertEqual(len(rows),4); self.assertEqual(len(panel),3)
        q=str(refs/(names[3]+'.fna'))
        d=pd.DataFrame({'query':[q]*3,'reference_name':names[:3], 'ani':[94,98,94], 'alignment_fraction':[90]*3})
        summary,detail=audit.summarize(rows,d)
        hit=summary[summary.path==q].iloc[0]
        self.assertEqual(hit.audit_status,'etiqueta_discrepante_revisar')
        self.assertEqual(hit.species_provisional,'Bacillus velezensis')
        self.assertTrue((refs/(names[3]+'.fna')).is_file())
        self.assertEqual(len(detail),12)

    def test_v114_html_primary_panel(self):
        d=bb.prioritize_bgcs(bb.parse_arts_scores(self.r,bb.parse_bigscape_families(self.b,self.df)),'all')
        ani=pd.DataFrame({'reference_name':['Bacillus_amyloliquefaciens_GKT04_GCF_019396925.1',*bb.TYPE_PANEL], 'ani':[99,93,98,94], 'alignment_fraction':[94,86,91,85]})
        fasta=self.root/'test.fasta'; fasta.write_text('>test\n'+'ACGT'*1000+'\n')
        out=self.root/'report.html'; bb.generate_html_report(bb.validate_fasta(fasta),ani,d,'all',out,fasta_path=fasta)
        html=out.read_text(); primary=html.split('id="taxonomia-principal"',1)[1].split('Referencia con mayor ANI',1)[0]
        self.assertIn('<em>Bacillus velezensis</em>',primary)
        self.assertNotIn('<em>Bacillus amyloliquefaciens</em>',primary)
        self.assertIn('Discrepancia de etiquetas',html)
        self.assertIn('alt="Panel de cepas tipo"',html)
        self.assertTrue(out.with_suffix('.pdf').is_file())


class FunctionalTests(unittest.TestCase):
    def fixture(self, hits, status='con_coincidencias', cls='NRPS'):
        d=pd.DataFrame([{'bgc_id':'Region_01','region_key':'ctg.region001','cluster_type':cls,'length_kb':65,'mibig_status':status}])
        d.attrs['mibig_hits']=[dict(bgc_id='Region_01',region_key='ctg.region001',rank=i+1,mibig_id=ident,product='arbitrary label',similarity_pct=sim) for i,(ident,sim) in enumerate(hits)]
        return d
    def test_curated_id_not_product_name(self):
        d=self.fixture([('BGC0000433.5',82),('BGC9999999.1',100)])
        d.attrs['mibig_hits'][1]['product']='surfactin'
        p=bb.build_profile(d)
        self.assertEqual(len(p['associations']),1)
        self.assertEqual(p['associations'][0]['family_key'],'surfactina')
        self.assertEqual(p['decisions'][1]['decision'],'accesion_no_curada')
    def test_no_inference_for_wrong_class_or_version(self):
        d=self.fixture([('BGC0000433.5',100),('BGC0000433.6',100)],cls='terpene')
        p=bb.build_profile(d)
        self.assertEqual(len(p['associations']),0)
        self.assertEqual([x['decision'] for x in p['decisions']],['clase_no_concordante','accesion_no_curada'])
    def test_weak_and_missing_kcb(self):
        p=bb.build_profile(self.fixture([('BGC0000433.5',49)]))
        self.assertEqual(p['n_regions_with_association'],0)
        self.assertEqual(len(p['exploration']),1)
        p=bb.build_profile(self.fixture([],status='modulo_no_disponible'))
        self.assertEqual(p['n_kcb_incomplete'],1); self.assertEqual(p['n_no_kcb'],0); self.assertEqual(len(p['exploration']),0)
    def test_duplicate_family_and_profile_count(self):
        p=bb.build_profile(self.fixture([('BGC0001090.5',100),('BGC0001103.5',100),('BGC0001095.5',100)]))
        self.assertEqual(len(p['associations']),2)
        self.assertEqual(p['profiles'][0]['region_count'],1)
        self.assertEqual(len(p['associations'][0]['hits']),2)
    def test_no_match_no_arts_claim(self):
        d=self.fixture([],status='sin_coincidencias')
        d.attrs['arts_candidates']=[{'bgc_id':'Region_01','model_id':'TIGR00000'}]
        p=bb.build_profile(d); self.assertEqual(p['n_no_kcb'],1); self.assertEqual(p['exploration'][0]['arts_models'],[])
        d.attrs['arts_native_verified']=True; p=bb.build_profile(d)
        self.assertEqual(p['exploration'][0]['arts_models'],['TIGR00000']); self.assertFalse(p['associations'])
    def test_rank_and_coordinates_gate(self):
        d=self.fixture([('BGC0000433.5',100)])
        d.attrs['mibig_hits'][0]['rank']=6
        self.assertEqual(bb.build_profile(d)['decisions'][0]['decision'],'fuera_filtro_operativo')
        d.attrs['mibig_hits'][0]['region_key']='wrong'
        self.assertEqual(bb.build_profile(d)['decisions'][0]['decision'],'region_no_verificada')
    def test_no_experimental_claim_and_exports(self):
        d=self.fixture([('BGC0000433.5',82)])
        p=bb.build_profile(d)
        self.assertIn('No evaluada',p['experimental_validation']); self.assertIn('bioseguridad',p['notice'])
        self.assertEqual(p['profiles'][3]['status'],'Fuera del alcance del módulo')
        with tempfile.TemporaryDirectory() as t:
            bb.export_profile(Path(t),p)
            self.assertEqual(json.loads((Path(t)/'perfil_biotecnologico.json').read_text())['n_regions_with_association'],1)
            self.assertEqual(len(pd.read_csv(Path(t)/'matriz_funcional.csv')),1)
            self.assertEqual(len(pd.read_csv(Path(t)/'interpretacion_hits_kcb.csv')),1)
    def test_partial_region_never_accepted(self):
        p=bb.build_profile(self.fixture([('BGC0000433.5',100)],status='formato_parcial'))
        self.assertEqual(p['decisions'][0]['decision'],'KCB_no_completo'); self.assertEqual(p['n_regions_with_association'],0)

if __name__=='__main__': unittest.main(verbosity=2)
