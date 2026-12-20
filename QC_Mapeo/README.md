# Control de calidad, sincronización y mapeo (Obeso 1 vs. Obeso 2)

En esta parte del trabajo se ha realizado el control de calidad, la sincronización de los archivos FASTQ y el mapeo de los cinco personajes correspondientes a los grupos Obeso 1 y Obeso 2.

## Herramientas utilizadas

- FastQC v0.13.0
- MultiQC v1.35
- SeqKit v2.14.0
- Salmon v2.13.0

El análisis se ha realizado mediante línea de comandos en Ubuntu.

## Archivos de entrada

- Archivos FASTQ originales (R1 y R2 de los cinco personajes).
- `Referencia.fasta`: transcriptoma de referencia.
- `Transcrito_a_Gen.tsv`: relación entre transcritos y genes.
- `Design.csv`: información de las muestras.

## Archivos de salida

- `QC_Obesos`: informes del control de calidad inicial.
- `Graficas_QC_iniciales`: gráficas del control de calidad.
- `Fastqs_sincronizados`: archivos sincronizados y estadísticas de recuperación.
- `QC_sincronizados`: informes del control de calidad después de la sincronización.
- `Salmon_resultados`: resultados del mapeo y cuantificación de transcritos.
- `duplicate_clusters.tsv`: información sobre los transcritos con secuencias idénticas.

## Procedimiento y resultados

### 1. Control de calidad inicial

Se ha realizado el control de calidad de los archivos FASTQ mediante FastQC y MultiQC.

Los principales resultados obtenidos son:

- Valores medios Phred próximos a Q36.
- Porcentaje de duplicación entre el 0,2 y el 0,8 %.
- Contenido de GC entre el 45 y el 46 %.
- Longitud de las lecturas de 151 pb.
- Bajo porcentaje de adaptadores.

Debido a los resultados obtenidos, no se ha considerado necesario realizar un recorte de las lecturas.

### 2. Sincronización de los archivos FASTQ

Siguiendo las recomendaciones del profesor en el foro, se han sincronizado los archivos R1 y R2 mediante SeqKit.

Se ha comprobado que los identificadores de las lecturas coinciden y se encuentran en el mismo orden.

Los porcentajes de recuperación de las lecturas de cada archivo se encuentran entre el 93,45 y el 95,18 %.

### 3. Control de calidad tras la sincronización

Se ha realizado nuevamente el control de calidad con FastQC y MultiQC para comprobar que se mantiene la calidad de las lecturas después de la sincronización.

### 4. Indexación y mapeo con Salmon

Se ha creado el índice del transcriptoma de referencia utilizando un tamaño de k-mers de 31 nucleótidos.

De los 706 transcritos originales se han indexado 679. Se ha comprobado que los 27 transcritos agrupados por presentar secuencias idénticas pertenecen a los mismos genes que los transcritos conservados.

Tras realizar el mapeo con los archivos sincronizados, se han obtenido los siguientes resultados:

- Porcentaje de mapeo global del 100 % en los cinco personajes.
- Porcentaje de mapeo huérfano entre el 16,16 y el 23,65 %.

## Conclusiones

Los archivos presentan una elevada calidad antes y después de la sincronización. Los porcentajes de recuperación son similares entre ambos grupos.

Los archivos `quant.sf` obtenidos con Salmon se utilizarán posteriormente para la cuantificación a nivel de gen mediante tximport.
