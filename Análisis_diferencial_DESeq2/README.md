
# Análisis de expresión diferencial mediante edgeR

## Descripción
Esta carpeta contiene los archivos correspondientes al análisis de expresión diferencial realizado mediante **DESeq2** en el marco del proyecto de análisis de datos RNA-seq relacionados con la obesidad (G24).

Para ello, se utilizan los resultados de cuantificación obtenidos mediante Salmon, que se importan y agregan a nivel de gen mediante tximport. Posteriormente, se realiza el análisis de expresión diferencial con DESeq2.
Los resultados obtenidos permiten identificar genes upregulados y downregulados en Obeso2 respecto a Obeso1, así como seleccionar genes candidatos para el posterior análisis de enriquecimiento funcional.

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

├── Graficos/
│   ├── PCA.png
│   ├── Volcano.png
│   └── Heatmap_DEGs.png
│
├── Script
│   ├── DESeq2
│ 
└── README.md
```

## Paquetes utilizados
Para ejecutar el análisis se emplean los siguientes paquetes de R:
- `tximport`
- `DESeq2`
- `readr`
- `ggplot2`
- `pheatmap`
- `RColorBrewer`
- `EnhancedVolcano`
- `ggrepel`
- `reshape2`
