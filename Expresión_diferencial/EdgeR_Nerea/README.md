# Análisis de expresión diferencial mediante edgeR

## Descripción
Esta carpeta contiene los archivos correspondientes al análisis de expresión diferencial realizado mediante **edgeR** en el marco del proyecto de análisis de datos RNA-seq relacionados con la obesidad (G24).
El objetivo de este análisis es identificar los genes que presentan diferencias significativas en sus niveles de expresión entre los grupos **Obeso2 y Obeso1**, utilizando modelos estadísticos basados en la distribución binomial negativa.
Para ello, se utilizan los resultados de cuantificación obtenidos mediante Salmon, que se importan y agregan a nivel de gen mediante tximport. Posteriormente, se realiza el análisis de expresión diferencial con edgeR, incluyendo el filtrado de genes de baja expresión, la normalización TMM y la estimación de la dispersión.
Los resultados obtenidos permiten identificar genes upregulados y downregulados en Obeso2 respecto a Obeso1, así como seleccionar genes candidatos para el posterior análisis de enriquecimiento funcional.

## Objetivos
- Obtener una matriz de recuentos a nivel de gen a partir de los resultados de Salmon.
- Preparar los datos de expresión y los metadatos de las muestras.
- Filtrar genes con niveles de expresión insuficientes.
- Normalizar los datos mediante el método TMM (Trimmed Mean of M-values).
- Identificar genes diferencialmente expresados entre Obeso2 y Obeso1.
- Evaluar la significación estadística de los cambios de expresión.
- Representar los resultados mediante diferentes visualizaciones.
- Seleccionar genes candidatos para el posterior análisis de enriquecimiento funcional.

## Comparación objeto de estudio
La comparación realizada es:
**Obeso2 vs Obeso1**
Se estudian cinco muestras correspondientes a los siguientes individuos:
- **Obeso1:** Abraham Simpson y Homer Simpson.
- **Obeso2:** Marge Simpson, Patty Bouvier y Selma Bouvier.

La interpretación de los resultados se realiza tomando Obeso1 como grupo de referencia.
La interpretación del logFC es la siguiente:
- **Log2FC positivo:** genes con mayor expresión en Obeso2 (upregulados).
- **Log2C negativo:** genes con menor expresión en Obeso2 (downregulados).
Para identificar los genes diferencialmente expresados se consideran los valores de significación estadística y los criterios de selección establecidos durante el análisis.

## Estructura de la carpeta
```text
EdgeR_Nerea/
│
├── Figuras/
│   ├── MA_plot.png
│   ├── PCA.png
│   ├── Volcano_plot.png
│   └── Heatmap.png
│
├── Analisis_edge_Nerea.R
├── counts_genes.csv
├── edgeR_results_significant_FC1.csv
├── edgeR_results_significant_FDR.csv
├── edge_results.csv
├── metadata.csv
├── sessionInfo.txt
└── README.md
```

## Metodología
### 1. Importación de datos
Se utiliza el paquete `tximport` para importar los resultados de cuantificación generados con Salmon a partir de los archivos `quant.sf` de cada muestra.
Además, se emplea una tabla de correspondencia entre transcritos y genes (`Transcrito_a_Gen.tsv`) para resumir los datos a nivel génico.

### 2. Preparación de los datos
Se construye una matriz de recuentos génicos y se prepara la tabla de metadatos con la información de las cinco muestras incluidas en la comparación.
Se definen los dos grupos experimentales:
- Sobrepeso/Obeso1.
- Sobrepeso/Obeso2.

### 3. Análisis de expresión diferencial
El análisis se realiza mediante el paquete `edgeR`, siguiendo estos pasos:
1. Creación del objeto `DGEList` con la matriz de recuentos y los grupos experimentales.
2. Filtrado de genes con baja expresión, conservando aquellos que presentan un valor de CPM superior a 1 en al menos dos muestras.
3. Normalización de los datos mediante el método TMM (*Trimmed Mean of M-values*).
4. Construcción de la matriz de diseño para comparar Obeso2 frente a Obeso1.
5. Estimación de la dispersión.
6. Ajuste del modelo mediante `glmFit`.
7. Contraste de hipótesis mediante `glmLRT`.

Los resultados incluyen los siguientes parámetros:
- **logFC:** cambio de expresión entre los grupos en escala log2.
- **logCPM:** expresión media en escala log2 de CPM.
- **PValue:** valor p asociado al contraste.
- **FDR:** valor p ajustado por comparaciones múltiples.

### 4. Selección de genes diferencialmente expresados
Se generan dos tablas de resultados filtrados:
- `edgeR_results_significant_FDR.csv`: genes con FDR inferior a 0,05.
- `edgeR_results_significant_FC1.csv`: genes con FDR inferior a 0,05 y valor absoluto de logFC superior a 0,5.
Por tanto, el segundo archivo contiene genes que cumplen simultáneamente ambos criterios.

### 5. Visualización de resultados
Se realizan distintas representaciones gráficas para explorar los resultados del análisis:
- **MA plot:** representa el cambio de expresión (logFC) frente a la expresión media, permitiendo identificar genes con cambios de expresión entre los grupos.
- **PCA:** permite visualizar la distribución de las muestras y explorar las diferencias entre los grupos experimentales.
- **Volcano plot:** representa la relación entre el cambio de expresión (logFC) y la significación estadística (FDR).
- **Heatmap:** muestra los patrones de expresión de los 50 genes con menor FDR, facilitando la comparación entre muestras.
- **Gráficos de expresión génica:** permiten observar y comparar la expresión normalizada de los genes diferencialmente expresados entre ambos grupos.

## Archivos generados
| Archivo | Descripción |
|---|---|
| `Analisis_edge_Nerea.R` | Script de R utilizado para realizar el análisis de expresión diferencial. |
| `counts_genes.csv` | Matriz de recuentos génicos utilizada en el análisis. |
| `edge_results.csv` | Tabla completa con los resultados del análisis de expresión diferencial. |
| `edgeR_results_significant_FDR.csv` | Resultados filtrados por FDR inferior a 0,05. |
| `edgeR_results_significant_FC1.csv` | Resultados filtrados por FDR inferior a 0,05 y valor absoluto de logFC superior a 0,5. |
| `metadata.csv` | Información de las muestras y sus respectivos grupos experimentales. |
| `sessionInfo.txt` | Información de la versión de R y de los paquetes utilizados. |
| `Figuras/` | Directorio destinado a almacenar las representaciones gráficas del análisis. |

## Paquetes utilizados
Para ejecutar el análisis se emplean los siguientes paquetes de R:
- `tximport`
- `edgeR`
- `readr`
- `ggplot2`
- `pheatmap`
- `RColorBrewer`
- `EnhancedVolcano`
- `ggrepel`
- `reshape2`

## Reproducibilidad
El análisis completo se encuentra en el script `Analisis_edge_Nerea.R`.
Para reproducirlo, es necesario disponer de los archivos de cuantificación de Salmon (`quant.sf`), de la tabla de correspondencia entre transcritos y genes y de los metadatos de las muestras.
También será necesario adaptar las rutas de acceso a los archivos a la ubicación correspondiente en cada equipo.
La información sobre las versiones de R y de los paquetes utilizados se recoge en `sessionInfo.txt`.
