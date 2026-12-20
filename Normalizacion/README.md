# Validación de Normalización y Análisis Exploratorio de Expresión Génica (Obeso 1 vs. Obeso 2)

Este directorio contiene el script en R, las tablas estadísticas y las figuras generadas para evaluar la normalización y explorar los niveles de expresión génica en la comparativa Obeso 1 (Abraham Simpson, Homer Simpson) frente a Obeso 2 (Marge Simpson, Patty Bouvier, Selma Bouvier).

---

## Estructura de archivos

* **Archivos de entrada (generados previamente con `tximport` y `DESeq2`):**
  * `counts_genes.csv`: Matriz de conteos brutos agrupados a nivel de gen (37 genes).
  * `counts_normalizados_DESeq2.csv`: Matriz de conteos normalizados mediante `DESeq2`.
* **Archivos de salida generados:**
  * `estadisticas_normalizacion.csv`: Métricas descriptivas por muestra antes y después de normalizar.
  * `Fig1_Control_Normalizacion.png`: Comparación visual (boxplots) de las distribuciones antes y después de la normalización.
  * `Fig2_PCA_Muestras.png`: Análisis de Componentes Principales (PCA) sobre los perfiles de expresión normalizados.
  * `Fig3_Correlacion_Muestras.png`: Heatmap de correlación de Pearson entre muestras.
  * `ranking_variabilidad_genes.csv`: Ranking de los 37 genes ordenados por su coeficiente de variación (CV) entre muestras.

---

## Justificación del flujo de trabajo y explicación del código

El análisis se ha dividido en 4 bloques principales en R (`ggplot2` y `pheatmap`), diseñados para validar técnicamente los datos antes del contraste de expresión diferencial:

### 1. Evaluación estadística de la normalización (`estadisticas_normalizacion.csv`)
* **Código empleado:** Cálculo de sumas totales (`colSums`), medianas (`median`) y desviaciones estándar (`sd`) por muestra sobre las matrices bruta y normalizada.
* **¿Por qué se ha hecho?:** Para comprobar si la normalización era realmente necesaria y verificar que no introduce artefactos. Aunque el total de lecturas mapeadas por individuo es muy homogéneo (1.256–1.264 lecturas), al integrar los datos de `tximport`, `DESeq2` corrige las diferencias de longitud efectiva de transcrito entre individuos manteniendo la mediana exacta en `32` en todas las muestras.

### 2. Control visual de distribuciones (`Fig1_Control_Normalizacion.png`)
* **Código empleado:** Transformación logarítmica ($\log_2(\text{conteos} + 1)$) y representación mediante diagramas de cajas (`boxplot`) con escalas verticales unificadas (`ylim`).
* **¿Por qué se ha hecho?:** La escala $\log_2$ estabiliza la asimetría propia de los datos de RNA-seq y permite visualizar de forma directa cómo la normalización ajusta la dispersión entre genes (revelando la variabilidad real oculta en los conteos brutos) sin desplazar las medianas entre grupos.

### 3. Reducción de dimensionalidad y similitud entre muestras (`Fig2_PCA_Muestras.png` y `Fig3_Correlacion_Muestras.png`)
* **Código empleado:** Análisis de Componentes Principales (`prcomp`) y cálculo de matriz de correlación lineal (`cor(..., method = "pearson")`) representada con clustering jerárquico (`pheatmap`).
* **¿Por qué se ha hecho?:** Para comprobar si los niveles de expresión global permiten separar biológicamente a ambos grupos de obesidad antes de aplicar contrastes estadísticos gen a gen:
  * El **PCA** demuestra que el primer componente principal (**PC1**) explica el **85,1 % de la varianza** total y separa limpiamente a la familia Simpson (*Obeso 1*) de la familia Bouvier (*Obeso 2*).
  * La **matriz de correlación** confirma una alta consistencia interna dentro de cada grupo ($r = 0,71 - 0,88$) y correlación negativa al comparar individuos de grupos distintos ($r = -0,46$ a $-0,63$).

### 4. Ranking de variabilidad génica (`ranking_variabilidad_genes.csv`)
* **Código empleado:** Cálculo de medias por grupo (`rowMeans`) y del Coeficiente de Variación ($\text{CV} = \frac{\text{SD}}{\text{Media}} \times 100$) para cada uno de los 37 genes.
* **¿Por qué se ha hecho?:** Para filtrar el ruido de fondo (genes con expresión constante en todos los personajes) e identificar qué genes concentran la divergencia metabólica entre ambos grupos. Este paso aísla **8 genes candidatos principales** (`LEPR`, `SH2B1`, `POMC`, `PCSK1` sobreexpresados en *Obeso 1*; `MC4R`, `UBR2`, `FTO`, `SIM1` sobreexpresados en *Obeso 2*), facilitando la interpretación del posterior análisis diferencial (`DESeq2`) y el enriquecimiento de rutas biológicas.

---

## Requisitos para reproducir el script

* **R** (>= 4.0)
* Librerías necesarias:
  ```r
  install.packages(c("ggplot2", "pheatmap"))
  ```
---

## Script

```r
library(ggplot2)
library(pheatmap)

# 1. Cargar los dos archivos que generó la compañera
raw <- read.csv("counts_genes.csv", row.names = 1)
norm <- read.csv("counts_normalizados_DESeq2.csv", row.names = 1)

# 2. Resumen estadístico antes vs después de normalizar (para Metodología)
resumen_norm <- data.frame(
  Muestra = colnames(raw),
  Grupo = c("Obeso1", "Obeso1", "Obeso2", "Obeso2", "Obeso2"),
  Total_Bruto = round(colSums(raw), 1),
  Total_Norm = round(colSums(norm), 1),
  Mediana_Bruta = apply(raw, 2, median),
  Mediana_Norm = round(apply(norm, 2, median), 2),
  SD_Norm = round(apply(norm, 2, sd), 2)
)
print(resumen_norm)
write.csv(resumen_norm, "estadisticas_normalizacion.csv", row.names = FALSE)

# 3. Gráfico 1: Comparación de distribuciones Antes vs Después de normalizar
png("Fig1_Control_Normalizacion.png", width = 1200, height = 650, res = 130)

# Aumentamos el margen inferior (primer valor = 9) para que quepan los nombres enteros
par(mfrow = c(1, 2), mar = c(9, 4.5, 4, 1.5))

# Definimos el mismo rango en el eje Y para que sean directamente comparables
rango_y <- range(log2(c(as.matrix(raw), as.matrix(norm)) + 1))

boxplot(log2(raw + 1), las = 2, col = "#F4A582", ylim = rango_y,
        main = "Conteos brutos (tximport)", ylab = "log2(Conteos + 1)")

boxplot(log2(norm + 1), las = 2, col = "#92C5DE", ylim = rango_y,
        main = "Conteos normalizados (DESeq2)", ylab = "log2(Conteos norm + 1)")

dev.off()

# 4. Gráfico 2: PCA de las muestras a partir de expresión normalizada (log2)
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

# 5. Gráfico 3: Matriz de correlación entre personajes
cor_mat <- cor(log_norm, method = "pearson")
anotacion <- data.frame(Grupo = c("Obeso1", "Obeso1", "Obeso2", "Obeso2", "Obeso2"),
                        row.names = colnames(norm))

pheatmap(cor_mat,
         annotation_col = anotacion,
         display_numbers = TRUE,
         main = "Correlación de expresión entre muestras (Pearson)",
         filename = "Fig3_Correlacion_Muestras.png", width = 6, height = 5)

# 6. Ranking de genes con mayor variabilidad entre muestras
variabilidad <- data.frame(
  Gen = rownames(norm),
  Media_Obeso1 = round(rowMeans(norm[, 1:2]), 2),
  Media_Obeso2 = round(rowMeans(norm[, 3:5]), 2),
  CV_porcentaje = round(apply(norm, 1, sd) / rowMeans(norm) * 100, 1)
)
variabilidad <- variabilidad[order(-variabilidad$CV_porcentaje), ]
print(head(variabilidad, 12))
write.csv(variabilidad, "ranking_variabilidad_genes.csv", row.names = FALSE)
```
write.csv(variabilidad, "ranking_variabilidad_genes.csv", row.names = FALSE)
```
