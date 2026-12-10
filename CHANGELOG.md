# BioBacillus v1.2.0 experimental

- Motor interpretativo offline, catálogo versionado, reglas transparentes y referencias.
- Perfil biotecnológico, matriz funcional, repertorio, regiones exploratorias y anexo técnico en HTML y PDF.
- Exportación JSON/CSV, decisión por hit, huellas de la base y resumen web.
- Sin nuevas dependencias para el motor; no se altera la ejecución de herramientas ni el cálculo de ANI/ARTS.
- 35 pruebas superadas, 1 omitida por ausencia de Flask; 2 regresiones con datos ARTS reales.
- Validación WSL, catálogo completo, bioseguridad, filogenía y priorización científica pendientes.

# Cambios BioBacillus

## v1.1.4 experimental
- Identificación principal mediante panel de cepas tipo; no se usa el mejor hit como nombre de la consulta.
- Etiquetas discrepantes marcadas sin corregir ni eliminar referencias. Gráfica independiente y advertencias en PDF, HTML y estado web.
- Exportación JSON y CSV taxonómicos también en reintegración.
- Auditoría local opcional de referencias mediante FastANI y huellas SHA256; no reclasifica automáticamente.
- 27 pruebas pasadas, una omitida (Flask ausente), dos regresiones reales ARTS pasadas. Validación WSL y auditoría de los FASTA locales pendientes.

# BioBacillus v1.1.3 experimental

- ARTS: distingue `Yes`, `No` y `N/A` en filogenia; no descarta las demás evidencias por omisión intencional del análisis. Conserva estado por ocurrencia y modelo, y errores de parseo identificables.
- FastANI: reconocimiento de accesión base sin versión con advertencia explícita; las versiones distintas y duplicados se marcan para revisión. Se mantiene asignación provisional por panel completo de tres cepas tipo (ANI >=95%, AF de consulta >=65%).
- Modalidades explícitas rápida y exhaustiva. La segunda exige especie de Bacillus confirmada externamente. No activa filogenia basándose solo en ANI.
- Estados por módulo en manifiestos, HTML y PDF; interfaz distingue integración parcial y completada. Identifica descargas por corrida y evita caché de resultados.
- Reintegración de corridas previas con archivos originales y comprobación de FASTA; no vuelve a ejecutar herramientas. Maneja log local de ARTS como alternativa.
- Pruebas: 25 unitarias (24 superadas y 1 omitida por Flask ausente en desarrollo); dos regresiones con tablas reales de DMW1 (rápida y exhaustiva). No se ejecutó un análisis bioinformático nuevo en este entorno.
- El índice de priorización permanece suspendido. Validación de la filogenia y ejecución automática de v1.1.3 en el PC pendientes.
