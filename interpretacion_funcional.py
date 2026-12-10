"""Interpretación cualitativa, reproducible y offline; no predice eficacia ni seguridad."""
import csv
import hashlib
import json
import math
from pathlib import Path
from html import escape

ROOT = Path(__file__).resolve().parent
FILES = ('base_conocimiento_metabolitos.json','perfiles_biotecnologicos.json','referencias_bibliograficas.json')
NOTICE = ('Las asociaciones son hipótesis basadas en homología genómica y literatura de otros organismos. '
          'No confirman identidad química, expresión, producción, eficacia, seguridad ni aptitud comercial. '
          'Se requiere evaluación de bioseguridad antes de considerar cualquier uso; este módulo no la realiza.')

def load_knowledge(root=ROOT):
    paths=[Path(root)/x for x in FILES]
    kb,rules,refs=[json.loads(p.read_text(encoding='utf8')) for p in paths]
    index={}
    for e in kb['entries']:
        for accession in e['mibig_ids']:
            if accession in index: raise ValueError('Accesión duplicada: '+accession)
            index[accession]=e
        if not set(e['references']) <= set(refs): raise ValueError('Referencia bibliográfica ausente')
        if not set(e['functions']) <= set(rules['functions']): raise ValueError('Función no definida')
    for p in rules['profiles']:
        if not set(p['functions']) <= set(rules['functions']): raise ValueError('Perfil con función no definida')
    return kb,rules,refs,index,{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}

def numeric(x):
    try:
        v=float(x)
        return v if math.isfinite(v) else None
    except (TypeError, ValueError): return None

def short(x): return str(x).replace('Region_','R')

def build_profile(df, taxonomy=None, root=ROOT):
    kb,config,refs,index,hashes=load_knowledge(root)
    rule=config['rules']; regions={str(r['bgc_id']):r for r in df.to_dict('records')}
    decisions=[]; groups={}; accepted_regions=set(); hits_by_region={}
    for h in df.attrs.get('mibig_hits',[]):
        rid=str(h.get('bgc_id','')); r=regions.get(rid); accession=str(h.get('mibig_id',''))
        e=index.get(accession); sim=numeric(h.get('similarity_pct')); rank=numeric(h.get('rank'))
        hits_by_region.setdefault(rid,[]).append(sim)
        classes={c.strip().lower() for c in str(r.get('cluster_type','')).split('/')} if r is not None else set()
        if r is None or str(h.get('region_key'))!=str(r.get('region_key')): reason='region_no_verificada'
        elif r.get('mibig_status')!=rule['require_region_status']: reason='KCB_no_completo'
        elif e is None: reason='accesion_no_curada'
        elif sim is None or not 0<=sim<=100 or rank is None or rank<1 or rank!=int(rank): reason='metrica_no_valida'
        elif rank>rule['max_rank'] or sim<rule['min_similarity_pct']: reason='fuera_filtro_operativo'
        elif not classes.intersection(e['classes']): reason='clase_no_concordante'
        else: reason='asociacion_bibliografica'
        item={'bgc_id':rid,'region_key':str(h.get('region_key','')),'mibig_id':accession,'product':str(h.get('product','')),'rank':rank,'similarity_pct':sim,'family':e['name'] if e else None,'decision':reason}
        decisions.append(item)
        if reason!='asociacion_bibliografica': continue
        accepted_regions.add(rid)
        key=(rid,e['key'])
        if key not in groups:
            groups[key]={'bgc_id':rid,'region_key':str(r['region_key']),'family_key':e['key'],'family':e['name'],'functions':e['functions'],'mechanism':e['mechanism'],'references':e['references'],'hits':[]}
        groups[key]['hits'].append({k:item[k] for k in ('mibig_id','product','rank','similarity_pct')})
    associations=sorted(groups.values(),key=lambda a:(list(regions).index(a['bgc_id']),min(h['rank'] for h in a['hits'])))
    profiles=[]
    for p in config['profiles']:
        evidence=[a for a in associations if set(a['functions']).intersection(p['functions'])]
        rids=list(dict.fromkeys(a['bgc_id'] for a in evidence))
        status='Hipótesis respaldada por homología y literatura' if rids else ('Fuera del alcance del módulo' if not p['functions'] else 'Sin respaldo en el catálogo actual')
        profiles.append({**p,'status':status,'regions':rids,'region_count':len(rids),'families':list(dict.fromkeys(a['family'] for a in evidence))})
    exploration=[]
    for rid,r in regions.items():
        status=r.get('mibig_status'); sims=hits_by_region.get(rid,[])
        if status=='sin_coincidencias': reason='Sin coincidencias KnownClusterBlast reportadas'
        elif status=='con_coincidencias' and sims and all(s is not None and 0<=s<50 for s in sims): reason='Todas las coincidencias KCB tienen cobertura inferior al 50%'
        else: continue
        # ARTS is context only. Never interpreted as resistance or used as ranking.
        candidates=[str(h['model_id']) for h in df.attrs.get('arts_candidates',[]) if h.get('bgc_id')==rid] if df.attrs.get('arts_native_verified') else []
        exploration.append({'bgc_id':rid,'region_key':str(r['region_key']),'class':str(r.get('cluster_type','')),'length_kb':numeric(r.get('length_kb')),'reason':reason,'arts_models':list(dict.fromkeys(candidates)), 'question':('¿Qué familia de péptidos podría corresponder a la arquitectura de dominios de esta región?' if 'nrps' in str(r.get('cluster_type','')).lower() else '¿Qué familia de productos sugiere la arquitectura de los dominios y genes biosintéticos?' if 'pks' in str(r.get('cluster_type','')).lower() else '¿Se trata de un sistema biosintético especializado o de una región asociada al metabolismo primario?')})
    used=set(x for a in associations for x in a['references']); used.add('KCB')
    matrix=[]
    for rid in regions:
        a=[a for a in associations if a['bgc_id']==rid]
        matrix.append({'bgc_id':rid,'families':'; '.join(x['family'] for x in a),**{k:int(any(k in x['functions'] for x in a)) for k in config['functions']}})
    return {'version':'1.2.0','knowledge_version':kb['version'],'knowledge_hashes':hashes,'catalog_scope':kb['scope'],'rules':rule,'notice':NOTICE,'taxonomy':taxonomy or {},'n_regions':len(regions),'n_hits_reviewed':len(decisions),'n_regions_with_association':len(accepted_regions),'n_curated_families':len(kb['entries']),'n_no_kcb':sum(r.get('mibig_status')=='sin_coincidencias' for r in regions.values()),'n_kcb_incomplete':sum(r.get('mibig_status') not in ('con_coincidencias','sin_coincidencias') for r in regions.values()),'profiles':profiles,'associations':associations,'exploration':exploration,'functions':config['functions'],'matrix':matrix,'decisions':decisions,'references':{k:refs[k] for k in refs if k in used},'experimental_validation':'No evaluada por este módulo; requiere evidencia directa independiente de la homología.'}

def export_profile(out, p):
    out=Path(out)
    (out/'perfil_biotecnologico.json').write_text(json.dumps(p,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf8')
    for name,rows,fields in [
        ('interpretacion_hits_kcb.csv',p['decisions'],['bgc_id','region_key','mibig_id','product','rank','similarity_pct','family','decision']),
        ('matriz_funcional.csv',p['matrix'],['bgc_id','families',*p['functions']]),
        ('aplicaciones_potenciales.csv',p['profiles'],['key','title','status','region_count','regions','families','interpretation','next_step','functions'])]:
        with (out/name).open('w',encoding='utf-8-sig',newline='') as f:
            w=csv.DictWriter(f,fieldnames=fields,extrasaction='ignore'); w.writeheader()
            for r in rows: w.writerow({k:'; '.join(map(str,v)) if isinstance(v,list) else v for k,v in r.items()})

def summary(p):
    supported=[x['title'].lower() for x in p['profiles'] if x['regions']]
    if not supported: return 'No se recuperaron asociaciones que superen las reglas del catálogo actual. Esto no demuestra ausencia de potencial biotecnológico.'
    return 'El repertorio biosintético sugiere líneas de investigación en '+', '.join(supported)+'. Se identificaron '+str(p['n_regions_with_association'])+' regiones con asociaciones interpretables; '+str(p['n_no_kcb'])+' no presentan coincidencias KCB reportadas. '+str(len(p['exploration']))+' regiones cumplen las reglas exploratorias para investigación de productos naturales.'

def evidence_text(a):
    return '; '.join(f"{h['mibig_id']} ({h['similarity_pct']:.0f}% KCB, rango {int(h['rank'])})" for h in a['hits'])

def render_html(p):
    e=escape
    cards=[]
    for x in p['profiles']:
        ev=', '.join(map(short,x['regions'])) or 'Sin regiones asignadas'
        cards.append(f'<div style="border:1px solid #64748b;border-radius:10px;padding:14px"><h3 style="font-size:17px;font-weight:bold">{e(x["title"])}</h3><p style="color:#5eead4">{e(x["status"])}</p><p>{e(x["interpretation"] if x["regions"] or not x["functions"] else "No hay coincidencias aceptadas para esta aplicación; no equivale a ausencia de capacidad.")}</p><p><b>Regiones:</b> {e(ev)}</p><p><b>Por verificar:</b> {e(x["next_step"])}</p></div>')
    repertory=''.join(f'<tr><td>{e(short(a["bgc_id"]))}</td><td>{e(a["family"])}</td><td>{e(a["mechanism"])}</td><td>{e(evidence_text(a))}<br>{e(", ".join(a["references"]))}</td></tr>' for a in p['associations']) or '<tr><td colspan="4">Sin asociaciones aceptadas.</td></tr>'
    exploration=''.join(f'<li><b>{e(short(x["bgc_id"]))} — {e(x["class"])}</b>: {e(x["reason"])}. {e(x["question"])} ARTS (contexto): {e(", ".join(x["arts_models"]) or "sin candidato multicriterio verificado o no evaluado") }.</li>' for x in p['exploration']) or '<li>No se identificaron regiones bajo estas reglas exploratorias.</li>'
    matrix='<table><thead><tr><th>Región</th>'+''.join(f'<th>{e(v)}</th>' for v in p['functions'].values())+'</tr></thead><tbody>'+''.join('<tr><td>'+e(short(r['bgc_id']))+'</td>'+''.join('<td style="text-align:center;background:'+('#155e59' if r[k] else '#334155')+'">'+('Sí' if r[k] else '—')+'</td>' for k in p['functions'])+'</tr>' for r in p['matrix'])+'</tbody></table>'
    refs=''.join(f'<li>[{e(k)}] {e(v["citation"])} <a style="color:#5eead4" href="{e(v["url"],quote=True)}">Fuente</a>. {e(v["scope"])}</li>' for k,v in p['references'].items())
    return f'''<section id="perfil-biotecnologico" style="background:#172738;border:1px solid #64748b;border-radius:16px;padding:22px;line-height:1.55;color:#f1f5f9"><style>#perfil-biotecnologico h2{{font-size:21px;font-weight:700;margin:18px 0 8px}}#perfil-biotecnologico table{{border-collapse:collapse;width:100%;font-size:13px}}#perfil-biotecnologico td,#perfil-biotecnologico th{{padding:7px;border:1px solid #64748b;text-align:left;vertical-align:top}}#perfil-biotecnologico li{{margin-bottom:8px}}</style><h2>Perfil biotecnológico | ¿Para qué podría servir esta cepa?</h2><p>{e(summary(p))}</p><p style="margin:10px 0;color:#fde68a">{e(NOTICE)}</p><h2>Campos de aplicación potencial</h2><div style="display:grid;grid-template-columns:repeat(auto-fit,minmax(240px,1fr));gap:12px">{''.join(cards)}</div><h2>Mapa funcional</h2><div style="overflow-x:auto">{matrix}</div><p>“Sí” indica asociación bibliográfica según reglas; “—” indica que no se asignó, no ausencia biológica.</p><h2>Repertorio y mecanismos asociados</h2><div style="overflow-x:auto"><table><thead><tr><th>Región</th><th>Familia hipotética</th><th>Actividad descrita en literatura</th><th>Evidencia y fuente</th></tr></thead><tbody>{repertory}</tbody></table></div><h2>Regiones de interés exploratorio</h2><ul>{exploration}</ul><p>Sin coincidencias KCB no significa novedad química. ARTS no demuestra autorresistencia.</p><h2>Alcance, método y referencias</h2><p>{e(p['catalog_scope'])} Se revisaron {p['n_hits_reviewed']} coincidencias; {p['n_kcb_incomplete']} regiones con estado KCB incompleto. Filtro: rango ≤ {p['rules']['max_rank']}, cobertura KCB ≥ {p['rules']['min_similarity_pct']}%, accesión versionada y clase compatible. Umbrales operativos no validados biológicamente. Las variantes relacionadas y las regiones repetidas no se cuentan como evidencias independientes.</p><p>{e(p['experimental_validation'])}</p><ul>{refs}</ul></section>'''

def pdf_flowables(p):
    from reportlab.platypus import Paragraph, Table, TableStyle, Spacer, PageBreak, KeepTogether
    from reportlab.lib.styles import ParagraphStyle
    from reportlab.lib import colors
    from xml.sax.saxutils import escape as esc
    h=ParagraphStyle('FunctionalH',fontName='Helvetica-Bold',fontSize=15,leading=19,textColor=colors.HexColor('#146b66'),spaceBefore=8,spaceAfter=8,keepWithNext=True)
    sub=ParagraphStyle('FunctionalSub',fontName='Helvetica-Bold',fontSize=10.5,leading=14,textColor=colors.HexColor('#17354a'),spaceAfter=3,keepWithNext=True)
    body=ParagraphStyle('FunctionalBody',fontName='Helvetica',fontSize=9.4,leading=13,textColor=colors.HexColor('#223345'),spaceAfter=6)
    small=ParagraphStyle('FunctionalSmall',parent=body,fontSize=8,leading=10.5)
    cell=ParagraphStyle('FunctionalCell',parent=small,spaceAfter=0,wordWrap='CJK')
    header=ParagraphStyle('FunctionalHeader',parent=cell,fontName='Helvetica-Bold',textColor=colors.white)
    def para(x,s=body): return Paragraph(esc(str(x)),s)
    def table(rows,widths):
        t=Table([[para(v,header if i==0 else cell) for v in r] for i,r in enumerate(rows)],colWidths=widths,repeatRows=1,hAlign='LEFT')
        t.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#17354a')),('ROWBACKGROUNDS',(0,1),(-1,-1),[colors.HexColor('#edf6f4'),colors.white]),('VALIGN',(0,0),(-1,-1),'TOP'),('GRID',(0,0),(-1,-1),.35,colors.HexColor('#cbd5e1')),('TOPPADDING',(0,0),(-1,-1),5),('BOTTOMPADDING',(0,0),(-1,-1),5)])); return t
    story=[para('Perfil biotecnológico | resumen para el usuario',h),para(summary(p)),para(NOTICE,small)]
    for x in p['profiles']:
        ev=', '.join(map(short,x['regions'])) or 'Sin regiones asignadas'
        interpretation=x['interpretation'] if x['regions'] or not x['functions'] else 'No hay coincidencias aceptadas para esta aplicación; no equivale a ausencia de capacidad.'
        story.append(KeepTogether([para(x['title'],sub),para(x['status']+' | '+ev,small),para(interpretation),para('Por verificar: '+x['next_step'],small)]))
    story.extend([PageBreak(),para('Mapa funcional y repertorio biosintético',h)])
    # compact matrix, only regions with associations displayed; complete matrix in CSV.
    matrix=[['Región','Antifúngico','Antibacteriano','Respuesta vegetal','Hierro','Tensioactivo']]
    matrix.extend([[short(r['bgc_id']),*[('Sí' if r[k] else '—') for k in p['functions']]] for r in p['matrix'] if r['families']])
    if len(matrix)>1:
        mt=table(matrix,[56,81,95,98,70,92])
        mt.setStyle(TableStyle([('BACKGROUND',(j,i),(j,i),colors.HexColor('#b8e4da')) for i,row in enumerate(matrix[1:],1) for j,v in enumerate(row) if j and v=='Sí']))
        story.extend([mt,Spacer(1,6),para('Se muestran regiones con asociaciones. “Sí” = relación bibliográfica; “—” = no asignada. Matriz completa en CSV.',small)])
    else: story.append(para('Sin asociaciones aceptadas.'))
    rows=[['Región / familia hipotética','Mecanismo descrito en literatura','Evidencia KCB / fuentes']]
    for a in p['associations']:
        rows.append([short(a['bgc_id'])+' | '+a['family'],a['mechanism'],evidence_text(a)+'; '+', '.join(a['references'])])
    if len(rows)>1: story.extend([Spacer(1,8),table(rows,[124,183,185])])
    story.extend([PageBreak(),para('Regiones de interés exploratorio',h),para('Sin coincidencias KCB no demuestra novedad química. ARTS aporta contexto, no prueba de autorresistencia.',small)])
    for x in p['exploration']:
        story.append(KeepTogether([para(short(x['bgc_id'])+' | '+x['class'],sub),para(x['reason']+'. '+x['question']+' ARTS (contexto): '+(', '.join(x['arts_models']) or 'sin candidato multicriterio verificado o no evaluado')+'.',small)]))
    if not p['exploration']: story.append(para('Ninguna bajo las reglas exploratorias.'))
    story.extend([para('Alcance, método y fuentes',h),para(p['catalog_scope'],small),para(f"Se revisaron {p['n_hits_reviewed']} hits; {p['n_kcb_incomplete']} regiones KCB incompletas. Filtro: rango máximo {p['rules']['max_rank']}, cobertura KCB mínima {p['rules']['min_similarity_pct']}%, accesión versionada y clase compatible. Umbrales operativos, no calibrados biológicamente. Cada región cuenta una vez por aplicación.",small),para(p['experimental_validation'],small)])
    for k,v in p['references'].items(): story.append(para('['+k+'] '+v['citation']+' '+v['url']+' — '+v['scope'],small))
    story.append(PageBreak()); return story
