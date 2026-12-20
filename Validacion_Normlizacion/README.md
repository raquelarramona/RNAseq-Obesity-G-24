# ==============================================================================
# Análisis exploratorio de niveles de expresión y validación de normalización
# Comparativa: Obeso 1 (Familia Simpson) vs Obeso 2 (Familia Bouvier)
# ==============================================================================

library(ggplot2)
library(pheatmap)

# 1. Carga de matrices de conteos brutos (tximport) y normalizados (DESeq2)
raw <- read.csv("counts_genes.csv", row.names = 1)
norm <- read.csv("counts_normalizados_DESeq2.csv", row.names = 1)

# 2. Resumen estadístico antes vs. después de normalizar
# Permite comprobar la homogeneidad de profundidades y la estabilidad de medianas
resumen_norm <- data.frame(
  Muestra = colnames(raw),
  Grupo = c("Obeso1", "Obeso1", "Obeso2", "Obeso2", "Obeso2"),
  Total_Bruto = round(colSums(raw), 1),
  Total_Norm = round(colSums(norm), 1),
  Mediana_Bruta = apply(raw, 2, median),
  Mediana_Norm = round(apply(norm, 2, median), 2),
  SD_Norm = round(apply(norm, 2, sd), 2)
)
write.csv(resumen_norm, "estadisticas_normalizacion.csv", row.names = FALSE)

# 3. Gráfico de control de normalización (Boxplot comparativo en escala log2)
png("Fig1_Control_Normalizacion.png", width = 1200, height = 650, res = 130)
par(mfrow = c(1, 2), mar = c(9, 4.5, 4, 1.5))
rango_y <- range(log2(c(as.matrix(raw), as.matrix(norm)) + 1))

boxplot(log2(raw + 1), las = 2, col = "#F4A582", ylim = rango_y,
        main = "Conteos brutos (tximport)", ylab = "log2(Conteos + 1)")
boxplot(log2(norm + 1), las = 2, col = "#92C5DE", ylim = rango_y,
        main = "Conteos normalizados (DESeq2)", ylab = "log2(Conteos norm + 1)")
dev.off()

# 4. Análisis de Componentes Principales (PCA) sobre expresión normalizada (log2)
log_norm <- log2(norm + 1)
pca <- prcomp(t(log_norm), scale. = FALSE)
var_exp <- round(100 * (pca$sdev^2 / sum(pca$sdev^2)), 1)

pca_df <- data.frame(
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2],
  Personaje = rownames(pca$x),
  Grupo = c("Obeso 1 (Simpson)", "Obeso 1 (Simpson)", 
            "Obeso 2 (Bouvier)", "Obeso 2 (Bouvier)", "Obeso 2 (Bouvier)")
)

p_pca <- ggplot(pca_df, aes(x = PC1, y = PC2, color = Grupo, label = Personaje)) +
  geom_point(size = 4) +
  geom_text(vjust = -1, size = 3.5, show.legend = FALSE) +
  theme_minimal(base_size = 13) +
  labs(title = "PCA de perfiles de expresión génica",
       x = paste0("PC1 (", var_exp[1], "% varianza)"),
       y = paste0("PC2 (", var_exp[2], "% varianza)")) +
  xlim(min(pca_df$PC1) - 1, max(pca_df$PC1) + 1)

ggsave("Fig2_PCA_Muestras.png", p_pca, width = 7, height = 5, dpi = 300)

# 5. Matriz de correlación entre muestras (coeficiente de Pearson)
cor_mat <- cor(log_norm, method = "pearson")
anotacion <- data.frame(
  Grupo = c("Obeso1", "Obeso1", "Obeso2", "Obeso2", "Obeso2"),
  row.names = colnames(norm)
)

pheatmap(cor_mat,
         annotation_col = anotacion,
         display_numbers = TRUE,
         main = "Correlación de expresión entre muestras (Pearson)",
         filename = "Fig3_Correlacion_Muestras.png",
         width = 6,
         height = 5)

# 6. Ranking de genes por coeficiente de variación (CV %) entre individuos
variabilidad <- data.frame(
  Gen = rownames(norm),
  Media_Obeso1 = round(rowMeans(norm[, 1:2]), 2),
  Media_Obeso2 = round(rowMeans(norm[, 3:5]), 2),
  CV_porcentaje = round(apply(norm, 1, sd) / rowMeans(norm) * 100, 1)
)
variabilidad <- variabilidad[order(-variabilidad$CV_porcentaje), ]
write.csv(variabilidad, "ranking_variabilidad_genes.csv", row.names = FALSE)
