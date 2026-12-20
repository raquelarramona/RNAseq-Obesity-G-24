# Análisis de enriquecimiento funcional
## Descripción
En este directorio se recogen los análisis de enriquecimiento funcional realizados a partir de los resultados del análisis de expresión diferencial del proyecto G24.
El objetivo es identificar los procesos biológicos, las rutas metabólicas y las funciones moleculares asociados a los genes diferencialmente expresados entre los dos grupos de individuos con obesidad:
- **Obeso1:** Abraham Simpson y Homer Simpson.
- **Obeso2:** Marge Simpson, Patty Bouvier y Selma Bouvier.

Para realizar el enriquecimiento funcional se parte de los resultados de expresión diferencial obtenidos previamente con edgeR.
La selección de genes se realiza aplicando los siguientes criterios:
- `PValue < 0.05`.
- `|logFC| > 0.5`.
Se utilizan distintas herramientas y bases de datos para identificar y comparar las funciones biológicas enriquecidas.

## Estructura del directorio
```text
Analisis_Nerea/
│
├── 01_GO_dotplot.png
├── 02_ekegg_dotplot.png
├── 03_Reactome_dotplot.png
├── 04_concept_map.png
├── 05_mapa_similitud.png
├── 06_gprofiler_manhattan.png
├── 07_gprofiler_manhattan_table.png
├── 08_tabla_gprofiler.csv
├── 09_enrichr_GO_BP.png
├── 10_enrichr_combinado.png
├── 11_gprofiler_anotado.png
├── 12_enrichr_GO_BP.csv
├── 12_enrichr_KEGG.csv
└── README.md
```

## Metodología

### 1. Selección de genes diferencialmente expresados
Se parte de la tabla de resultados del análisis de expresión diferencial (`res_df`).
Se seleccionan los genes que cumplen simultáneamente los siguientes criterios:
- Valor p inferior a 0,05.
- Valor absoluto de logFC superior a 0,5.
Los genes seleccionados se utilizan como entrada para los análisis de enriquecimiento funcional.

### 2. Enriquecimiento funcional con clusterProfiler
Se utiliza el paquete `clusterProfiler` para analizar el enriquecimiento en distintas bases de datos funcionales.
Para ello, los símbolos génicos (*Gene Symbols*) se convierten a identificadores ENTREZ mediante la función `bitr()`, utilizando la base de anotación `org.Hs.eg.db`.
Se realizan los siguientes análisis:

#### 2.1. Gene Ontology (GO)
Se utiliza la función `enrichGO()` para identificar términos enriquecidos de Gene Ontology correspondientes a la categoría **Biological Process (BP)**.
Se aplica el método Benjamini-Hochberg (BH) para corregir los valores p por comparaciones múltiples, estableciendo un umbral de significación de 0,05.
Los resultados se representan mediante un gráfico de puntos (*dotplot*) que muestra los 15 términos más representativos.
**Archivo generado:** `01_GO_dotplot.png`.

#### 2.2. KEGG
Se utiliza la función `enrichKEGG()` para identificar rutas metabólicas y vías de señalización enriquecidas en los genes seleccionados.
El análisis se realiza utilizando la base de datos KEGG para humanos (`hsa`) y un umbral de significación de 0,05.
Los resultados se visualizan mediante un gráfico de puntos.
**Archivo generado:** `02_ekegg_dotplot.png`.

#### 2.3. Reactome
Se emplea el paquete `ReactomePA` y la función `enrichPathway()` para identificar rutas biológicas enriquecidas en la base de datos Reactome.
Se utiliza la anotación correspondiente a humanos y el método Benjamini-Hochberg para la corrección de los valores p, con un umbral de 0,05.
Se obtiene una tabla con las rutas enriquecidas y se genera un gráfico de puntos con los 15 términos principales.
**Archivo generado:** `03_Reactome_dotplot.png`.

### 3. Visualización de relaciones entre genes y rutas
Además de identificar términos enriquecidos, se exploran las relaciones entre los genes y las funciones biológicas detectadas.

#### 3.1. Red de conceptos y genes
Se utiliza la función `cnetplot()` para construir una red que conecta los términos de Gene Ontology con los genes asociados.
Se incorporan los valores de logFC para representar los cambios de expresión de los genes.
El gráfico permite visualizar qué genes están relacionados con varios procesos biológicos y cómo se distribuyen los cambios de expresión.
**Archivo generado:** `04_concept_map.png`.

#### 3.2. Mapa de similitud entre términos
Se utiliza la función `pairwise_termsim()` para calcular la similitud entre los términos enriquecidos de Gene Ontology.
Posteriormente, mediante `emapplot()`, se genera una red en la que los términos funcionales similares aparecen conectados.
Esta representación permite identificar grupos de procesos biológicos relacionados entre sí.
**Archivo generado:** `05_mapa_similitud.png`.

### 4. Análisis GSEA
Se realiza un análisis de enriquecimiento basado en rangos mediante *Gene Set Enrichment Analysis* (GSEA).
A diferencia del enriquecimiento convencional, que utiliza únicamente una lista de genes significativos, GSEA utiliza todos los genes de la tabla de expresión diferencial, ordenados de mayor a menor según su valor de logFC.
Se emplea la función `gseGO()` para analizar los términos de Gene Ontology correspondientes a Biological Process (BP).
Los resultados permiten identificar conjuntos de genes asociados a procesos biológicos que presentan una tendencia coordinada de expresión:
- **Up:** procesos asociados a genes situados en la parte superior de la lista ordenada por logFC.
- **Down:** procesos asociados a genes situados en la parte inferior de la lista ordenada por logFC.
Si se obtienen términos significativos, se genera un gráfico de puntos separado según la dirección del enriquecimiento.

### 5. Enriquecimiento funcional con g:Profiler
Se utiliza el paquete `gprofiler2` para realizar un análisis complementario de enriquecimiento funcional mediante la herramienta g:Profiler.
Una de sus ventajas es que permite utilizar directamente los símbolos génicos, sin necesidad de convertirlos previamente a identificadores ENTREZ.
Se emplea la función `gost()` con:
- Organismo: humano (`hsapiens`).
- Método de corrección: FDR.
- Bases de datos consultadas:
  - GO:BP (Gene Ontology - Biological Process).
  - KEGG.
  - REAC (Reactome).
Los resultados se representan mediante un gráfico tipo Manhattan, que permite visualizar la significación de los términos enriquecidos.
También se identifican los cinco términos más significativos para generar una representación anotada con una tabla de resultados.
Además, se exporta una tabla CSV con los resultados del enriquecimiento, excluyendo las columnas que contienen listas.
**Archivos generados:**
- `06_gprofiler_manhattan.png`: gráfico tipo Manhattan de los resultados de g:Profiler.
- `07_gprofiler_manhattan_table.png`: gráfico con anotación de los términos más significativos.
- `08_tabla_gprofiler.csv`: tabla completa de resultados de g:Profiler.
- `11_gprofiler_anotado.png`: gráfico anotado generado mediante `publish_gostplot()`.

### 6. Enriquecimiento funcional con Enrichr
Se utiliza el paquete `enrichR` para realizar un análisis adicional de enriquecimiento funcional mediante diferentes bases de datos.
Esta herramienta permite consultar directamente los símbolos de los genes seleccionados y requiere conexión a Internet para recuperar los resultados.

#### 6.1. Análisis de Gene Ontology y KEGG
En primer lugar, se consultan las siguientes bases de datos:
- `GO_Biological_Process_2023`.
- `KEGG_2021_Human`.
- `Reactome_2022`.
- `WikiPathway_2023_Human`.
Se obtienen los términos enriquecidos y sus correspondientes valores de significación ajustados.
Se genera un gráfico de puntos para representar los 15 términos principales de Gene Ontology correspondientes a Biological Process.
También se exportan los resultados de GO Biological Process y KEGG en formato CSV.
**Archivos generados:**
- `09_enrichr_GO_BP.png`: gráfico de enriquecimiento de Gene Ontology Biological Process.
- `12_enrichr_GO_BP.csv`: tabla de resultados de GO Biological Process.
- `12_enrichr_KEGG.csv`: tabla de resultados de KEGG.

#### 6.2. Análisis combinado de distintas bases de datos
Se realiza un segundo análisis con Enrichr, consultando cinco bases de datos:
- DisGeNET.
- WikiPathway 2023.
- Reactome 2022.
- GO Biological Process 2023.
- KEGG 2021 Human.
Los resultados se filtran utilizando un valor de `Adjusted.P.value` inferior a 0,05.
Para cada base de datos se seleccionan los cuatro términos más significativos.
Posteriormente, se construye un gráfico de barras que integra los resultados de las distintas bases de datos.
En esta representación:
- El eje X muestra la significación mediante `-log10(p ajustado)`.
- El eje Y representa los términos funcionales enriquecidos.
- Los colores permiten distinguir las diferentes bases de datos.
- Se muestran los genes asociados a cada término.
- Una línea vertical discontinua señala el umbral de significación correspondiente a un valor p ajustado de 0,05.
**Archivo generado:** `10_enrichr_combinado.png`.

## Archivos generados
| Archivo | Descripción |
|---|---|
| `01_GO_dotplot.png` | Gráfico de enriquecimiento de Gene Ontology Biological Process mediante clusterProfiler. |
| `02_ekegg_dotplot.png` | Gráfico de enriquecimiento de rutas KEGG. |
| `03_Reactome_dotplot.png` | Gráfico de enriquecimiento de rutas Reactome. |
| `04_concept_map.png` | Red de relaciones entre genes y términos funcionales de GO. |
| `05_mapa_similitud.png` | Mapa de similitud entre términos enriquecidos de GO. |
| `06_gprofiler_manhattan.png` | Gráfico tipo Manhattan de los resultados de g:Profiler. |
| `07_gprofiler_manhattan_table.png` | Gráfico de g:Profiler con los términos más significativos anotados. |
| `08_tabla_gprofiler.csv` | Tabla de resultados de enriquecimiento obtenidos con g:Profiler. |
| `09_enrichr_GO_BP.png` | Gráfico de enriquecimiento de GO Biological Process mediante Enrichr. |
| `10_enrichr_combinado.png` | Gráfico combinado de los resultados de cinco bases de datos consultadas con Enrichr. |
| `11_gprofiler_anotado.png` | Gráfico anotado generado con `publish_gostplot()`. |
| `12_enrichr_GO_BP.csv` | Tabla de resultados de GO Biological Process obtenidos con Enrichr. |
| `12_enrichr_KEGG.csv` | Tabla de resultados de KEGG obtenidos con Enrichr. |

## Paquetes utilizados
Para ejecutar el análisis se emplean los siguientes paquetes de R:
- `clusterProfiler`
- `org.Hs.eg.db`
- `ggplot2`
- `ReactomePA`
- `enrichplot`
- `gprofiler2`
- `enrichR`
- `dplyr`
- `stringr`

## Reproducibilidad
El análisis completo se encuentra en el script de R correspondiente al enriquecimiento funcional.
Para reproducirlo es necesario disponer de:
- La tabla de resultados de expresión diferencial (`res_df`), obtenida previamente con edgeR.
- Los símbolos génicos correspondientes a los genes analizados.
- Los paquetes de R necesarios para ejecutar cada análisis.
- Conexión a Internet para las consultas realizadas mediante Enrichr.
También es necesario adaptar las rutas de salida de los archivos a la ubicación correspondiente en cada equipo.

## Consideraciones
- El análisis se realiza utilizando la anotación de **Homo sapiens** (`org.Hs.eg.db`, `hsa`, `human` y `hsapiens`). Si los datos correspondiesen a otra especie, habría que adaptar los identificadores y las bases de anotación.
- Los análisis de enriquecimiento convencional utilizan los genes que cumplen los criterios de selección (`PValue < 0.05` y `|logFC| > 0.5`).
- El análisis GSEA utiliza todos los genes de la tabla de expresión diferencial ordenados por logFC, no únicamente los genes significativos.
- Los resultados pueden variar entre herramientas debido a las diferencias en las bases de datos, los métodos estadísticos y los criterios de corrección utilizados.
- La significación estadística de un término enriquecido no implica necesariamente que todo el proceso biológico esté activado o inhibido. La interpretación debe tener en cuenta los genes asociados y la dirección de sus cambios de expresión.
