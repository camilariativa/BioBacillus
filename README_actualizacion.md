# BioBacillus v1.2.0 experimental — primera versión interpretativa

## Instalación en el PC del laboratorio (WSL)
Conservar entornos Conda, herramientas, bases de datos, referencias y resultados anteriores. Detener el servidor con Ctrl+C solo si no hay una corrida activa. En la terminal:

```bash
cd /home/lpb/biobacillus_project
mkdir -p respaldo_v1.1.4
cp -n *.py *.md tests_resultado.txt respaldo_v1.1.4/
explorer.exe .
```
Descargar y descomprimir el ZIP completo. Copiar **los 13 archivos** directamente a `biobacillus_project/`, no dentro de una subcarpeta. Los tres JSON de conocimiento son obligatorios y deben estar al lado de `interpretacion_funcional.py`. No se necesita una API, acceso a Internet para la interpretación ni nuevas dependencias si el pipeline anterior ya funcionaba (los gráficos Chart.js del HTML técnico conservan su dependencia de CDN). 

```bash
conda activate base
python -m py_compile *.py
python tests_biobacillus.py
python app_biobacillus.py
```
Esperado: 36 pruebas, OK. En desarrollo pasaron 35 y se omitió una prueba web porque Flask no está instalado en el entorno de desarrollo. No se ejecutaron las herramientas externas en este entorno. Abrir http://127.0.0.1:5000. La versión debe indicar v1.2.0 experimental.

## Primera nueva corrida completa
DMW1, enfoque ALL, antiSMASH Relaxed, 8 hilos (20 si el equipo dispone de recursos). Para verificar toda la cadena, modalidad Exhaustivo y organismo confirmado `Bacillus velezensis`. El modo rápido omite filogenía deliberadamente y permite explorar genomas de identidad no confirmada. No se activa filogenía automáticamente basándose en ANI. Para una prueba rápida, seleccionar Rápido; después probar Exhaustivo por separado. Se conserva el panel de tres cepas tipo, identificación provisional, advertencias por discrepancias, auditoría local de referencias y trazabilidad de v1.1.4.

## Qué contiene el informe
- Resumen de campos de aplicación, evidencias por región, mecanismos descritos en la literatura y preguntas de investigación.
- Matriz funcional de cinco actividades; “Sí” indica asociación bibliográfica bajo las reglas del catálogo, no una actividad experimental positiva; “—” significa no asignada.
- Regiones de interés exploratorio, separadas de las aplicaciones, y referencias enlazadas.
- Anexo técnico original: taxonomía, ANI, antiSMASH, MIBiG, BiG-SCAPE, ARTS, mapas, tablas y estados de integración. Se mantiene suspendida la puntuación de priorización.
- `perfil_biotecnologico.json`: resultados, decisiones por hit, reglas, referencias, huellas SHA256 de las tres bases, estado experimental no evaluado.
- `interpretacion_hits_kcb.csv`: todas las coincidencias KCB y decisión de inclusión/exclusión.
- `matriz_funcional.csv`: todas las regiones, incluidas las no asignadas.
- `aplicaciones_potenciales.csv`: campos de aplicación y regiones únicas asociadas.
- Manifiesto con versión y huellas de la capa interpretativa. Los CSV de v1.1.4 se conservan.

## Reglas y límites científicos
Catálogo inicial de 10 familias y 19 accesiones MIBiG versionadas; el catálogo no es exhaustivo. Las accesiones se recuperaron de la salida KnownClusterBlast de DMW1 y se asociaron con literatura de las familias de metabolitos. El catálogo no implica auditoría de cada estructura o gen de MIBiG. Se exige estado KCB completo, correspondencia exacta de región y accesión versionada curada, clase compatible, rango 1–5 y cobertura KCB >=70%. Umbrales operativos conservadores, no validados como predictores biológicos. Una coincidencia KCB no es identidad química ni probabilidad de producción; las variantes de una familia y varios hits de una región no cuentan como evidencias independientes. El filtro deja fuera coincidencias potencialmente relevantes; consultar las decisiones CSV y ampliar el catálogo con evidencia verificable. En ningún caso se presenta actividad como demostrada en la cepa consultada. Las actividades descritas en otras cepas no constituyen validación experimental directa. No se infiere eficacia contra insectos, fijación de nitrógeno, solubilización de fósforo, producción de enzimas, aptitud comercial ni bioseguridad a partir de BGCs. Se requiere evaluación independiente de seguridad antes de considerar aplicaciones.

Exploración: región con KCB completo y cero coincidencias o todas las coincidencias por debajo de 50%; no es novedad química. Los candidatos ARTS verificados se muestran como contexto, no como blancos confirmados ni como puntuación. Las familias BiG-SCAPE no se consideran evidencia de actividad biológica. La filogenía todavía requiere QC; una corrida previa exhaustiva tuvo 29.864 mensajes de matriz. 

La bibliografía se incluye en `referencias_bibliograficas.json`. Yu et al. 2023 (https://doi.org/10.1128/spectrum.00038-23) es una referencia externa útil para comparar DMW1 con resultados publicados; no se utiliza para asignar automáticamente actividades a DMW1 ni a otras cepas.

## Reintegrar una corrida anterior sin repetir herramientas (opcional)
```bash
cd /home/lpb/biobacillus_project
conda activate base
RUN="$PWD/ejecuciones_web/resultado_22d7d463_B_velezensis_DMW1"
python reintegrar_arts.py --run "$RUN" --arts "$RUN/arts_out" --arts-log "$RUN/arts_execution.log" --output "$RUN/reintegracion_v1_2_0"
```
El directorio de salida debe ser nuevo. Se verifica SHA256 del FASTA original y la correspondencia CDS. Si el FASTA fue trasladado, indicar `--fasta /ruta/al/FASTA_original.fasta`. Si no existe el log externo, usar el log original de ARTS `arts_out/arts-query.log`. No mezclar corridas para reconstruir un análisis real.

## Pruebas de regresión con DMW1
Para la corrida rápida histórica, usar:
```bash
python validar_dmw1.py --run "$RUN" --arts "$RUN/arts_out" --log "$RUN/arts_execution.log" --mode rapido --output "$RUN/regresion_v120"
```
Para la exhaustiva histórica, usar `resultado_e9d4a4b5_B_velezensis_DMW1`, `arts_validacion_v112` y `arts_validacion_v112.log`, con `--mode exhaustivo` y directorio nuevo. El validador reconstruye el FASTA desde GenBank solo para verificar el reporte; no afirma que sea el FASTA original. En desarrollo se reutilizaron resultados antiSMASH/BiG-SCAPE de la primera corrida y las dos salidas ARTS del mismo genoma, comprobando coordenadas y CDS. Se obtuvieron 15 regiones, 189 hits, 535 ocurrencias ARTS, 53 asociaciones core y 8 HMM regionales, 43 asociaciones HMM-CDS, 3 candidatos rápidos y 4 exhaustivos. En ambos modos: 8 regiones interpretables, 10 asociaciones región–familia, 7 regiones para biocontrol, 2 para interacciones vegetales, 1 para biosurfactantes, 6 regiones exploratorias, 5 sin hits KCB. Estas categorías se solapan. El archivo original de FastANI reutilizado carece del nuevo panel de cepas tipo; se mantiene la advertencia en esa regresión. Una demostración separada usa las cifras históricas de las tres cepas tipo transcritas del PDF/terminal del usuario; no se recalculó FastANI.

## Auditoría opcional de referencias (heredada de v1.1.4)
```bash
python auditar_referencias.py --ref-dir referencias_bacillus --output auditoria_refs_v120 --threads 8
```
No modifica las referencias. El panel de tres especies no cubre todo el género; para otras especies la asignación puede quedar no resuelta. Auditoría real de las 55 referencias pendiente. Mantener una sola copia por cepa tipo y verificar procedencia de accesiones. 

## Pendientes
Ejecución completa en WSL/Flask, revisión del QC filogenético, ampliación y curación independiente del catálogo, validación multicepa y contra fenotipos publicados, BiG-SCAPE multigenoma, diseño de priorización y otros módulos funcionales (eggNOG, dbCAN, KEGG). Los resultados funcionales son hipótesis cualitativas, no asesoría de uso de una cepa.
