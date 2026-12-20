setwd("C:/Users/NEREA/Desktop/ACTIVIDAD_GRUPAL/Analisis_A/5_ExpresionDiferencial_A_Nerea")

library(tximport) # Para importar datos de Salmon
library(edgeR) # Para análisis de expresión diferencial
library(readr) # Para lectura de archivos
library(ggplot2)  # Para gráficos
library(pheatmap) # Para heatmaps
library(RColorBrewer) # Para paletas de colores
library(EnhancedVolcano)# Para volcano plot mejorado
library(ggrepel)# Para etiquetas sin solapamiento
library(reshape2) # Para transformar datos

# PASO 1: CONFIGURACIÓN DE ARCHIVOS Y METADATOS

# Definir nombres de las muestras

muestras_n<-c("AbrahamSimpson","HomerSimpson","MargeSimpson","PattyBouvier","SelmaBouvier")

# Definir dónde están los archivos quant.sf dentro de cada muestra

Archivos <- setNames(
  file.path(
    "C:/Users/NEREA/Desktop/ACTIVIDAD_GRUPAL/Analisis_A/0_Control_calidad_Noelia/Salmon_resultados",
    muestras_n,
    "quant.sf"
  ),
  muestras_n
)

# PASO 2: IMPORTAR DATOS DE SALMON CON TXIMPORT

# Indicar cuál es el archivo para unificar los transcritos a los genes

tx2gene <- read.delim(
  file.path("C:/Users/NEREA/Desktop/ACTIVIDAD_GRUPAL/Analisis_A/0_Control_calidad_Noelia/Transcrito_a_Gen.tsv"),
  header = FALSE
)

# IMPORTANTE!!! Cambio header a FALSE porque sino se pone en el encabezado un gen

# Importar salmon a nivel de gen de acuerdo a nuestros archivos. 
txi <- tximport(
  Archivos,
  type    = "salmon",
  tx2gene = tx2gene
)

# Asignar nombres de muestras a las columnas de las matrices
colnames(txi$counts) <- muestras_n      # Matriz de conteos
colnames(txi$abundance) <- muestras_n   # Matriz de abundancias (TPM)
colnames(txi$length) <- muestras_n      # Matriz de longitudes efectivas

# Comprobación de que se ha creado todo correctamente. 
dim(txi$counts)
head(txi$counts)


# Extraer la matriz de conteos por gen
# Esta matriz es la entrada directa a edgeR y la base de todo análisis diferencial
counts <- txi$counts
# cargamos metadata
metadata <- read.csv("Design.csv", stringsAsFactors = FALSE)
rownames(metadata) <- metadata$Sample

metadata <- metadata[-4:-6,] # quedarnos con los 5 individuos Obesos

group <- factor(metadata$Condition, levels=c("Sobrepeso/Obeso1", "Sobrepeso/Obeso2"))


# PASO 3: CREAR OBJETO DGEList PARA edgeR

cts <- round(counts)
y <- DGEList(counts=cts, group=group)

# PASO 4: FILTRADO DE TRANSCRITOS CON BAJA EXPRESIÓN

# Filtrar transcritos con expresión muy baja para quitar ruido. Mantener solo transcritos con >1 CPM (counts per million) en al menos 2 muestras. Esto reduce ruido y mejora el poder estadístico
keep <- rowSums(cpm(y) > 1) >= 2
y <- y[keep, , keep.lib.sizes=FALSE]

# PASO 5: NORMALIZACIÓN TMM

# Normalización por TMM (Trimmed Mean of M-values)
# EdgeR no normaliza automáticamente, debemos hacerlo explícitamente
# Corrige diferencias en:

y <- calcNormFactors(y, method="TMM")


# PASO 6: DISEÑO EXPERIMENTAL Y ESTIMACIÓN DE DISPERSIÓN

# Crear matriz de diseño para el modelo lineal
design <- model.matrix(~ group)
colnames(design) <- c("Intercept", "Obeso2_vs_Obeso1")

# Estimar dispersión (variabilidad) de los datos
y <- estimateDisp(y, design=design)

# PASO 7: ANÁLISIS DE EXPRESIÓN DIFERENCIAL

# Ajustar modelo con Quasi-Likelihood (más robusto que GLM estándar)
# glmQLFit es más conservador y controla mejor la tasa de falsos positivos
# Sin embargo, nos da error así que usamos glmFit()

fit <- glmFit(y, design)

# Realizar test de expresión diferencial
lrt <- glmLRT(fit, coef = 2)

# Extraer resultados
res <- topTags(lrt, n = Inf)$table


# PASO 8: OBTENER Y GUARDAR RESULTADOS

# Obtener TODOS los genes analizados
results <- topTags(lrt, n=Inf)$table

# Guardar todos los resultados
write.csv(results, "resultados_expdif_edgeR_Nerea/edge_results.csv", row.names=TRUE)

# Filtrar genes significativos con FDR < 0.05 y |logFC| > 1
deg <- results[results$FDR < 0.05 & abs(results$logFC) > 0.5, ]
write.csv(deg, "resultados_expdif_edgeR_Nerea/edgeR_results_significant_FC1.csv", row.names=TRUE)

# Filtrar genes significativos solo por FDR < 0.05 (sin umbral de fold change)
degFDR <- results[results$FDR < 0.05, ]
write.csv(degFDR, "resultados_expdif_edgeR_Nerea/edgeR_results_significant_FDR.csv", row.names=TRUE)

# Guardar metadatos
write.csv(metadata, "resultados_expdif_edgeR_Nerea/metadata.csv", row.names=TRUE)


# 9. VISUALIZACIONES
# 1. MA PLOT
# Muestra expresión promedio (eje X) vs cambio de expresión (eje Y)
# Permite detectar sesgos relacionados con el nivel de expresión

# Definir umbrales de significancia
FDR_threshold <- 0.05
logFC_threshold <- 0.5

# Decidir qué genes son significativos
status <- decideTests(lrt, p.value=FDR_threshold)

# Crear MA plot con colores personalizados
# values=c(1, -1) indica que queremos colorear los que suben (1) y bajan (-1)
# col=c("red", "blue") asigna rojo a los que suben y azul a los que bajan
plotMD(lrt, status=status, values=c(1, -1), col=c("red", "blue"),
       main="MA Plot: Obeso2 vs Obeso1",
       hl.cex=1.5, bg.cex=1, legend=FALSE)

# Añadir leyenda
legend("topleft", legend=c("Sobreexpresado", "Downexpresado", "No significativo"),
       col=c("red", "blue", "black"), pch=16, cex=0.8, bty="n")

# Añadir líneas de referencia
abline(h=0, col="gray", lty=2) # Línea de sin cambio
abline(h=0.5, col="black", lty=2) # Umbral superior
abline(h=-0.5, col="black", lty=2)  # Umbral inferior

# Etiquetar genes candidatos (con logFC > 0.5)
genes_candidatos <- results[abs(results$logFC) > 0.7, ]
if(nrow(genes_candidatos) > 0) {
  text(x=genes_candidatos$logCPM, 
       y=genes_candidatos$logFC, 
       labels=rownames(genes_candidatos), 
       cex=0.8, pos=1, col="black")
}


# 2. PCA

logCPM <- cpm(
  y,
  log = TRUE,
  prior.count = 2,
  normalized.lib.sizes = TRUE
)

# PCA

pca <- prcomp(
  t(logCPM),
  scale. = FALSE)


# Porcentaje de varianza explicada

pct <- round(
  100 * pca$sdev^2 / sum(pca$sdev^2),
  1
)

pca_df <- data.frame(
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2],
  grupo = metadata$Condition,
  muestra = rownames(metadata)
)

p_pca <- ggplot(
  pca_df,
  aes(PC1, PC2, colour = grupo, label = muestra)
) +
  geom_point(size = 3) +
  geom_text_repel(size = 3) +
  xlab(paste0("PC1: ", pct[1], "% varianza")) +
  ylab(paste0("PC2: ", pct[2], "% varianza")) +
  ggtitle("PCA (logCPM)") +
  theme_bw()

p_pca

# Este PCA permite comprobar si las muestras de Obeso1 y Obeso2 presentan perfiles
# de expresión diferenciados.
# Los dos individuos Obeso1 están agrupados.
# Respecto individuos Obeso2, dos están agrupados y otro (Patty Bouvier) separado.


# 3. VOLCANO PLOT 
# Muestra la relación entre cambio de expresión (logFC) y significancia (FDR)

# Crear vector de colores personalizados
# Primero ponemos todo en gris (No Significativo)
keyvals <- rep('darkgrey', nrow(results))
names(keyvals) <- rep('No significativo', nrow(results))

# Rojo los que aumentan (logFC > 0.5 y FDR < 0.05)
keyvals[which(results$logFC > 0.5 & results$FDR < 0.05)] <- 'red'
names(keyvals)[which(results$logFC > 0.5 & results$FDR < 0.05)] <- 'Sobreexpresados'

# Azul los que bajan (logFC < -0.5 y FDR < 0.05)
keyvals[which(results$logFC < -0.5 & results$FDR < 0.05)] <- 'blue'
names(keyvals)[which(results$logFC < -0.5 & results$FDR < 0.05)] <- 'Downexpresados'

# Identificar genes para etiquetar
genes_significativos <- rownames(results)[which(names(keyvals) %in% c('Sobreexpresados', 'Downexpresados'))]
genes_limite <- rownames(results)[which(results$FDR < 0.05)]

# Crear volcano plot 
EnhancedVolcano(results,
                title=" ",
                subtitle = "Volcano: Obeso2 vs Obeso1",
                lab=rownames(results),
                x="logFC",
                y="FDR",
                ylim=c(-0.5, max(-log10(results$FDR), na.rm=TRUE) + 1),
                xlim=c(min(results$logFC, na.rm=TRUE) - 0.5, max(results$logFC, na.rm=TRUE) + 0.5),
                selectLab=unique(c(genes_significativos, genes_limite)),
                xlab=bquote(~Log[2]~ 'fold change'),
                ylab=bquote(~-Log[10]~ "FDR"),
                pCutoff=0.05,
                FCcutoff=0.5,
                pointSize=2.5,
                labSize=5.5,
                colCustom=keyvals,
                colAlpha=0.8,
                legendPosition='bottom',
                legendLabSize=10,
                legendIconSize=2,
                drawConnectors=TRUE,
                widthConnectors=0.01,
                colConnectors="black",
                arrowheads=FALSE)

# Otra opción
etiquetas <- setNames(
  ifelse(res_df$logFC < -0.5 & res_df$PValue < 0.05, "red",
         ifelse(res_df$logFC > 0.5  & res_df$PValue < 0.05, "blue", "grey70")),
  
  ifelse(res_df$logFC < -0.5 & res_df$PValue < 0.05, "Down en Obeso2",
         ifelse(res_df$logFC > 0.5  & res_df$PValue < 0.05, "Up en Obeso2", "NS"))
)
volcano_plot <- EnhancedVolcano(toptable = res_df, subtitle = "Comparación Obeso2 vs Obeso1 con edgeR", 
                                lab = rownames(res_df),
                                x = "logFC",
                                y = "PValue",
                                colCustom = etiquetas,
                                FCcutoff = 0.5,
                                pCutoff = 0.05, drawConnectors = T, widthConnectors = 0.5)

volcano_plot

# 4. HEATMAP
# Muestra patrones de expresión de los genes más diferencialmente expresados
# Agrupa muestras y genes según similitud

# Calcular logCPM de todas las muestras
logCPM <- cpm(y, log=TRUE)

# Seleccionar los top genes (ordenados por FDR, los más significativos primero)
# No podemos pintar 20,000 genes, así que cogemos los Top 30-50
n_top <- min(50, nrow(results))
nombres_genes <- rownames(results)[order(results$FDR)][1:n_top]

# Recortar la matriz: solo las filas de esos genes top
matriz_heatmap <- logCPM[nombres_genes, ]

# Crear tabla de anotaciones (leyenda de las columnas)
anotaciones_muestras <- data.frame(Grupo=y$samples$group)
rownames(anotaciones_muestras) <- colnames(matriz_heatmap)

# Definir colores de las condiciones como en PCA
annotation_colors <- list(
  Condition = c(
    "Sobrepeso/Obeso1" = "pink",
    "Sobrepeso/Obeso2" = "lightblue"
  )
)

# Crear y guardar heatmap
# Existen 29 genes con varianza 0

# Calcular varianza por gen
var_genes <- apply(matriz_heatmap, 1, var)

# Eliminar genes con varianza cero
matriz_heatmap <- matriz_heatmap[var_genes > 0, ]

pheatmap(
  matriz_heatmap,
  annotation_col=anotaciones_muestras,  # Añadir barra de grupos
  annotation_colors=annotation_colors,  # Colores de la barra
  color = colorRampPalette(c("blue2", "white", "red3"))(50),
  cluster_cols = TRUE,
  cluster_rows = TRUE,
  show_rownames = TRUE,
  main = "DEGs (logCPM)",
  clustering_method = "complete",
  #filename = "Heatmap_DEGs.png",
  width = 6,
  height = 5,
  dpi = 300
)

# Heatmap de todos los genes variables

var_genes <- apply(logCPM, 1, sd) > 0

mat_all <- logCPM[var_genes, , drop = FALSE]

mat_all <- t(scale(t(mat_all)))

mat_all <- mat_all[
  complete.cases(mat_all),
  ,
  drop = FALSE
]

pheatmap(
  mat_all,
  annotation_col = annotation_col,
  annotation_colors = annotation_colors,
  color = colorRampPalette(
    c("blue2", "white", "red3")
  )(50),
  main = "Todos los genes con varianza > 0",
  width = 6,
  height = 7
)

# 5. Gráfico de expresión de los genes DEGs
# Representamos la expresión de DEGs en cada grupo
# Hacemos una tabla de expresión normalizada por muestra
# Utilizamos CPM normalizados mediante TMM

norm_counts <- cpm(
  y,
  normalized.lib.sizes = TRUE
)

norm_counts <- round(norm_counts, 2)

# write.csv(
#   norm_counts,
#   "resultados_edgeR_Nerea/tabla_expresion_normalizada_por_persona.csv"
# )

if (nrow(deg) > 0) {
  long <- do.call(
    rbind,
    lapply(deg$Gene, function(g) {
      
      data.frame(
        Gene = g,
        muestra = colnames(norm_counts),
        conteo = as.numeric(norm_counts[g, ]),
        grupo = metadata$Condition
      )
      
    })
  )
  
  p_box <- ggplot(
    long,
    aes(
      grupo,
      conteo,
      colour = grupo
    )
  ) +
    
    geom_point(
      size = 3,
      position = position_jitter(
        width = 0.1,
        height = 0,
        seed = 1
      )
    ) +
    
    stat_summary(
      fun = mean,
      geom = "crossbar",
      width = 0.5,
      colour = "black",
      linewidth = 0.3
    ) +
    
    facet_wrap(
      ~ Gene,
      scales = "free_y", ncol=4
    ) +
    
    labs(
      y = "CPM normalizados",
      x = NULL,
      title = "Expresión de los genes diferencialmente expresados"
    ) +
    
    theme_bw() +
    
    theme(
      legend.position = "none"
    )
  
} else {
  message("No se encontraron genes diferencialmente expresados.")
}

p_box  

# ------------------------------------------------------------------------------
# Información de la sesión
# ------------------------------------------------------------------------------

sink("resultados_expdif_edgeR_Nerea/sessionInfo.txt")

sessionInfo()

sink()
