# BioBacillus


**Pipeline bioinformático integrado para la minería genómica y la interpretación del potencial biotecnológico de bacterias del género Bacillus.**


![Version](https://img.shields.io/badge/version-1.2.0-blue)
![Status](https://img.shields.io/badge/status-experimental-orange)
![Python](https://img.shields.io/badge/Python-3-green)
![Platform](https://img.shields.io/badge/platform-Linux%20%7C%20WSL-lightgrey)


## 1. Descripción


BioBacillus es una herramienta bioinformática desarrollada para integrar diferentes metodologías de análisis genómico orientadas a la identificación, caracterización e interpretación de sistemas biosintéticos en bacterias del género Bacillus.


El programa permite analizar genomas ensamblados mediante una interfaz web local, automatizando la ejecución de herramientas bioinformáticas y consolidando sus resultados en informes técnicos e interpretativos.


Su propósito es facilitar la formulación de hipótesis de investigación relacionadas con el potencial biotecnológico de las cepas analizadas, particularmente en áreas como:


Control biológico de fitopatógenos.
Producción de metabolitos antimicrobianos.
Interacciones benéficas con plantas.
Producción de biosurfactantes.
Descubrimiento de productos naturales.
Exploración de sistemas biosintéticos poco caracterizados.


BioBacillus constituye una herramienta de apoyo a la investigación y no reemplaza la validación experimental de las actividades biológicas predichas.


## 2. Características principales


Interfaz gráfica web desarrollada en Flask.
Procesamiento de genomas ensamblados en formato FASTA.
Caracterización genómica básica.
Comparación taxonómica mediante ANI.
Identificación provisional mediante cepas tipo de referencia.
Detección de regiones biosintéticas.
Comparación con clústeres previamente caracterizados.
Clasificación de regiones en familias biosintéticas.
Identificación de evidencias genómicas asociadas a posibles mecanismos de resistencia.
Interpretación funcional mediante una base de conocimiento respaldada bibliográficamente.
Generación automática de informes HTML, PDF, CSV y JSON.
Registro de parámetros, estados de ejecución y trazabilidad de los análisis.


## 3. Herramientas integradas


| Herramienta | Función dentro de BioBacillus |
|---|---|
| FastANI | Comparación de identidad nucleotídica promedio entre genomas. |
| antiSMASH | Detección y caracterización de clústeres de genes biosintéticos (BGCs). |
| MIBiG | Comparación con sistemas biosintéticos previamente caracterizados. |
| BiG-SCAPE | Clasificación de regiones biosintéticas en familias de clústeres génicos. |
| ARTS | Identificación de genes conservados, duplicación, proximidad a BGCs y modelos relacionados con resistencia. |
| Motor BioBacillus | Interpretación funcional y asociación con aplicaciones biotecnológicas potenciales. |
| Flask | Interfaz web para configurar los análisis y consultar los resultados. |


BioBacillus integra estas herramientas, pero no reemplaza sus algoritmos originales.


## 4. Flujo de trabajo
mermaid
flowchart TD
    A[Genoma ensamblado FASTA] --> B[Caracterización genómica]
    B --> C[FastANI: comparación taxonómica]
    B --> D[antiSMASH: detección de BGCs]
    D --> E[MIBiG: clústeres conocidos]
    D --> F[BiG-SCAPE: familias biosintéticas]
    D --> G[ARTS: evidencias génicas]
    C --> H[Integración de resultados]
    E --> H
    F --> H
    G --> H
    H --> I[Motor de interpretación funcional]
    J[Base de conocimiento y literatura] --> I
    I --> K[Perfil biotecnológico]
    I --> L[Regiones de interés exploratorio]
    K --> M[Informe HTML y PDF]
    L --> M
    H --> N[Archivos CSV y JSON]


## 5. Motor de interpretación funcional


A partir de la versión 1.2.0, BioBacillus incorpora un módulo propio de interpretación funcional que relaciona las coincidencias biosintéticas obtenidas mediante antiSMASH y MIBiG con actividades biológicas documentadas en la literatura científica.


El módulo utiliza una base de conocimiento local, reglas explícitas de interpretación y referencias bibliográficas.


La versión inicial incluye diez familias de metabolitos:


| Familia | Actividad asociada en la literatura |
|---|---|
| Surfactina | Actividad tensioactiva y señalización vegetal. |
| Fengicina y plipastatina | Antagonismo frente a hongos. |
| Familia iturina | Actividad antifúngica. |
| Macrolactinas | Actividad antimicrobiana. |
| Bacilaeno | Actividad antibacteriana. |
| Difficidina | Actividad antibacteriana. |
| Bacilibactina | Captación de hierro y competencia microbiana. |
| Bacilisina | Actividad antimicrobiana. |
| Amilociclicina | Actividad antibacteriana. |
| Subtilina, ericina y entianina | Actividad antibacteriana. |


### Criterios de interpretación


La versión actual considera:


Coincidencias con accesiones MIBiG incluidas en el catálogo.
Compatibilidad de las clases biosintéticas.
Coincidencias dentro de los primeros cinco resultados de KnownClusterBlast.
Cobertura KCB igual o superior al 70 % como umbral operativo.
Evidencia bibliográfica asociada a las familias de metabolitos.


Estos criterios son preliminares y deberán ser evaluados y ajustados durante las siguientes etapas de validación.


La presencia de un BGC o una coincidencia elevada con MIBiG no demuestra necesariamente la producción del metabolito correspondiente.


## 6. Requisitos de ejecución


BioBacillus ha sido desarrollado y probado en un entorno Linux mediante Windows Subsystem for Linux (WSL).


### Software requerido


Linux o Ubuntu mediante WSL.
Python 3.
Conda o Miniforge.
Flask.
Biopython.
Pandas.
NumPy.
Matplotlib.
ReportLab.
FastANI.
antiSMASH.
BiG-SCAPE.
ARTS.


Las herramientas bioinformáticas externas deben instalarse siguiendo sus respectivas instrucciones oficiales, incluyendo las bases de datos requeridas.


### Entornos de trabajo


La instalación utilizada durante el desarrollo dispone de los siguientes entornos Conda:


| Entorno | Función |
|---|---|
| base | Interfaz web, integración de resultados e informes. |
| genoma_basico | Caracterización genómica y FastANI. |
| antismash | Detección de regiones biosintéticas. |
| bigscape | Clasificación de familias biosintéticas. |
| arts | Análisis de evidencias génicas mediante ARTS. |


La configuración actual utiliza rutas locales del entorno de desarrollo. Estas deben ajustarse a la instalación de cada usuario.


La versión 1.2.0 todavía no dispone de un instalador universal automatizado.


## 7. Instalación y ejecución


### Clonar el repositorio
bash
git clone https://github.com/camilariativa/BioBacillus.git


cd BioBacillus


### Preparar el entorno principal
bash
conda activate base


pip install flask biopython pandas numpy matplotlib reportlab


Las dependencias anteriores corresponden al entorno principal de integración. Las herramientas externas deben instalarse y configurarse en sus respectivos entornos.


### Configurar las referencias genómicas


Crear una carpeta para almacenar los genomas de referencia:
bash
mkdir -p referencias_bacillus


Los genomas deben descargarse de repositorios públicos, como NCBI, y conservar sus identificadores de accesión.


El panel de cepas tipo utilizado en esta versión se encuentra orientado principalmente a:


Bacillus amyloliquefaciens.
Bacillus velezensis.
Bacillus siamensis.


La ampliación de este panel forma parte del trabajo futuro.


### Ejecutar la interfaz web
bash
conda activate base


python app_biobacillus.py


Abrir en el navegador:


http://127.0.0.1:5000


## 8. Uso del programa


Seleccionar un genoma ensamblado en formato FASTA.
Seleccionar el enfoque biotecnológico.
Definir la rigurosidad del análisis antiSMASH.
Seleccionar el número de hilos de CPU.
Elegir la modalidad de análisis ARTS.
Iniciar el procesamiento.
Consultar y descargar los informes generados.


### Modalidades de análisis


| Modalidad | Descripción |
|---|---|
| Rápida | Evalúa duplicación génica, proximidad a BGCs y modelos relacionados con resistencia, sin análisis filogenético de ARTS. |
| Exhaustiva | Incorpora adicionalmente el análisis filogenético de ARTS y requiere una identidad taxonómica apropiada. |


La modalidad rápida ha sido evaluada integralmente con los tres genomas de referencia presentados en este repositorio.


El componente filogenético de la modalidad exhaustiva continúa en evaluación.


## 9. Resultados generados


BioBacillus genera informes que incluyen:


### Informe interpretativo


Identificación taxonómica provisional.
Resumen del potencial biotecnológico.
Campos de aplicación potencial.
Repertorio de metabolitos predichos.
Matriz de actividades biológicas asociadas.
Regiones biosintéticas de interés exploratorio.
Referencias bibliográficas.


### Anexo técnico


Estadísticas del ensamblaje genómico.
Resultados FastANI.
Comparación con cepas tipo.
Clasificación de regiones biosintéticas.
Coincidencias con MIBiG.
Familias biosintéticas BiG-SCAPE.
Evidencias ARTS.
Representación gráfica de la arquitectura genómica.
Estados de ejecución y limitaciones de los análisis.


## 10. Validación preliminar


BioBacillus v1.2.0 fue evaluado utilizando tres cepas con genomas publicados y antecedentes científicos de caracterización biosintética.


| Cepa | Genoma de referencia | Artículo de referencia |
|---|---|---|
| Bacillus velezensis DMW1 | CP114180.1 | Yu et al. (2023) |
| Bacillus velezensis FZB42 | GCF_000015785.2 | Fan et al. (2018) |
| Bacillus subtilis A1 | GCF_004294565.1 | Olanrewaju et al. (2021) |


### Resultados generales


| Parámetro | DMW1 | FZB42 | A1 |
|---|---:|---:|---:|
| Tamaño genómico (Mb) | 4.02 | 3.92 | 4.06 |
| Secuencias ensambladas | 1 | 1 | 22 |
| Regiones biosintéticas | 15 | 14 | 13 |
| Coincidencias KCB | 189 | 182 | 121 |
| Regiones interpretadas funcionalmente | 8 | 7 | 4 |
| Regiones de interés exploratorio | 6 | 5 | 6 |
| Asociaciones core nativas ARTS | 53 | 48 | 41 |
| Asociaciones HMM regionales ARTS | 8 | 9 | 6 |
| Candidatos multicriterio ARTS | 3 | 2 | 5 |


### Comparación con la literatura


| Cepa | Familias conocidas seleccionadas | Familias detectadas, incluidas parciales | Familias interpretadas |
|---|---:|---:|---:|
| DMW1 | 10 | 10 | 10 |
| FZB42 | 11 | 11 | 9 |
| A1 | 7 | 7 | 4 |
| Total | 28 | 28 | 23 |


BioBacillus recuperó coincidencias correspondientes a las 28 asociaciones cepa-familia seleccionadas para esta comparación, incluyendo coincidencias parciales.


El motor funcional interpretó 23 de estas 28 asociaciones (82.1 %).


Estos valores constituyen indicadores descriptivos de recuperación del conjunto seleccionado y no deben interpretarse como estimaciones independientes de sensibilidad, precisión o eficacia predictiva.


### Principales hallazgos


**DMW1**


Recuperación de las diez familias biosintéticas conocidas seleccionadas del artículo de referencia.
Recuperación de las siete familias de metabolitos cuya producción fue caracterizada experimentalmente por Yu et al. (2023).
Identificación de regiones biosintéticas poco caracterizadas.
Interpretación de un potencial asociado al biocontrol agrícola.


**FZB42**


Recuperación de los principales sistemas biosintéticos descritos en la literatura.
Detección de plantazolicina y bacilotiazoles.
Identificación de limitaciones en la cobertura del catálogo funcional.


**A1**


Procesamiento exitoso de un genoma fragmentado.
Recuperación de sistemas asociados a fengicina, bacilaeno, bacilibactina y bacilisina.
Detección de subtilosina A y sporulation killing factor.
Identificación de regiones parciales asociadas a surfactina.
Evidencia de la necesidad de ampliar el panel taxonómico y mejorar el tratamiento de BGCs fragmentados.


### Informes de validación

Los siguientes informes fueron generados mediante BioBacillus v1.2.0 experimental, utilizando la modalidad rápida de ARTS y el enfoque biotecnológico ALL.

| Cepa | Artículo de referencia | Informe PDF | Informe HTML |
|---|---|---|---|
| *Bacillus velezensis* DMW1 | [Yu et al. (2023)](https://doi.org/10.1128/spectrum.00038-23) | [Consultar PDF](examples/DMW1/Reporte_BioBacillus_DMW1.pdf) | [Consultar HTML](examples/DMW1/Reporte_BioBacillus_DMW1.html) |
| *Bacillus velezensis* FZB42 | [Fan et al. (2018)](https://doi.org/10.3389/fmicb.2018.02491) | [Consultar PDF](examples/FZB42/Reporte_BioBacillus_FZB42.pdf) | [Consultar HTML](examples/FZB42/Reporte_BioBacillus_FZB42.html) |
| *Bacillus subtilis* A1 | [Olanrewaju et al. (2021)](https://doi.org/10.1007/s12010-021-03660-3) | [Consultar PDF](examples/A1/Reporte_BioBacillus_A1.pdf) | [Consultar HTML](examples/A1/Reporte_BioBacillus_A1.html) |

Los informes incluyen la caracterización genómica, comparación taxonómica, arquitectura de regiones biosintéticas, coincidencias MIBiG, clasificación BiG-SCAPE, evidencias ARTS e interpretación del potencial biotecnológico.

Para visualizar los informes HTML de forma interactiva, se recomienda descargarlos y abrirlos en un navegador web con conexión a Internet.

Los informes se conservan tal como fueron generados por el programa, sin modificaciones posteriores, con el propósito de garantizar la trazabilidad de la evaluación preliminar.

## 11. Estructura del repositorio
text
BioBacillus/
├── app_biobacillus.py
├── biobacillus_pipeline_3.py
├── interpretacion_funcional.py
├── base_conocimiento_metabolitos.json
├── perfiles_biotecnologicos.json
├── referencias_bibliograficas.json
├── reintegrar_arts.py
├── auditar_referencias.py
├── validar_dmw1.py
├── tests_biobacillus.py
├── tests_resultado.txt
├── README.md
├── README_actualizacion.md
├── CHANGELOG.md
└── .gitignore


### Archivos principales


| Archivo | Descripción |
|---|---|
| app_biobacillus.py | Interfaz web y gestión de las ejecuciones. |
| biobacillus_pipeline_3.py | Integración de las herramientas bioinformáticas. |
| interpretacion_funcional.py | Motor de interpretación de evidencias funcionales. |
| base_conocimiento_metabolitos.json | Catálogo de familias biosintéticas. |
| perfiles_biotecnologicos.json | Reglas de asociación con aplicaciones potenciales. |
| referencias_bibliograficas.json | Fuentes científicas del catálogo. |
| reintegrar_arts.py | Reprocesamiento de resultados existentes. |
| auditar_referencias.py | Auditoría de referencias genómicas locales. |
| validar_dmw1.py | Validación de resultados de referencia. |
| tests_biobacillus.py | Pruebas unitarias y de regresión. |


## 12. Pruebas


Para ejecutar las pruebas unitarias:
bash
conda activate base


python tests_biobacillus.py


Las pruebas unitarias evalúan componentes del procesamiento y la integración de los resultados, pero no sustituyen la validación completa de las herramientas externas.


## 13. Limitaciones actuales


El panel de cepas tipo está limitado a tres especies.
El catálogo funcional no incluye todas las familias biosintéticas conocidas.
Los criterios de interpretación todavía no han sido calibrados mediante una validación independiente.
Los BGCs fragmentados pueden recibir una interpretación incompleta.
Las familias BiG-SCAPE obtenidas en ejecuciones independientes no son directamente comparables mediante sus identificadores.
El análisis filogenético de ARTS requiere controles de calidad adicionales.
No se dispone todavía de un algoritmo cuantitativo de priorización de BGCs validado.
No se realiza una caracterización integral de rutas metabólicas, enzimas o determinantes de bioseguridad.
Las predicciones genómicas no demuestran producción de metabolitos, eficacia biológica, seguridad ni viabilidad comercial.


## 14. Trabajo futuro


Las próximas etapas de desarrollo contemplan:


[ ] Ampliación del panel de cepas tipo.
[ ] Configuración flexible de referencias taxonómicas.
[ ] Ampliación de la base de conocimiento funcional.
[ ] Incorporación de plantazolicina, bacilotiazoles, subtilosina A y SKF.
[ ] Identificación de BGCs potencialmente fragmentados.
[ ] Análisis de cobertura complementaria entre contigs.
[ ] Comparación simultánea de múltiples genomas.
[ ] Integración de anotación funcional mediante eggNOG-mapper, KEGG y dbCAN.
[ ] Ampliación de los campos de aplicación biotecnológica.
[ ] Evaluación de determinantes genómicos relacionados con bioseguridad.
[ ] Desarrollo de un algoritmo propio de priorización de BGCs.
[ ] Validación científica independiente.
[ ] Automatización del proceso de instalación.
[ ] Mejora de la visualización y los informes interpretativos.


## 15. Referencias bibliográficas


Yu et al. (2023). Profiling of Antimicrobial Metabolites Synthesized by the Endophytic and Genetically Amenable Biocontrol Strain Bacillus velezensis DMW1. Microbiology Spectrum. https://doi.org/10.1128/spectrum.00038-23


2. Fan et al. (2018). Bacillus velezensis FZB42 in 2018: The Gram-Positive Model Strain for Plant Growth Promotion and Biocontrol. Frontiers in Microbiology, 9, 2491. https://doi.org/10.3389/fmicb.2018.02491


3. Olanrewaju et al. (2021). Genome Mining of Three Plant Growth-Promoting Bacillus Species from Maize Rhizosphere. Applied Biochemistry and Biotechnology. https://doi.org/10.1007/s12010-021-03660-3


4. Shen et al. (2022). Estudio de caracterización biosintética de los bacilotiazoles. ACS Catalysis. https://doi.org/10.1021/acscatal.1c05131


### Documentación de las herramientas integradas


FastANI: https://github.com/ParBLiSS/FastANI
antiSMASH: https://antismash.secondarymetabolites.org/
MIBiG: https://mibig.secondarymetabolites.org/
BiG-SCAPE: https://github.com/medema-group/BiG-SCAPE
ARTS: https://arts.ziemertlab.com/


## 16. Autores


Sebastián Rodríguez Castañeda.
Camila Riátiva Alarcón.


Universidad Nacional de Colombia  
Sede Medellín  
Colombia


## 17. Estado del proyecto


**Versión actual: 1.2.0 experimental**


BioBacillus es un proyecto académico y de investigación en desarrollo.


La presente versión corresponde a una primera implementación funcional, acompañada de una evaluación preliminar utilizando genomas de referencia.


## 18. Licencia y uso


La licencia de distribución del código se encuentra pendiente de definición.


Las herramientas externas y sus bases de datos están sujetas a sus respectivas licencias y condiciones de uso.


## Agradecimientos


A los desarrolladores de las herramientas bioinformáticas de acceso público que hacen posible la integración de metodologías de minería genómica y caracterización de productos naturales.


---


**BioBacillus — Del genoma al potencial biotecnológico.**


Universidad Nacional de Colombia | 2026
