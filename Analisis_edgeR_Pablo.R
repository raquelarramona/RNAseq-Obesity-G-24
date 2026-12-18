# Expresión diferencial con edgeR: Obeso1 vs Obeso2
# Pablo llorca

#Paquete edgeR
library(edgeR)

# Carga de Datos, tienen que estar en la misma carpeta
counts <- read.csv("counts_genes.csv", row.names = 1)
counts <- round(as.matrix(counts))
grupo <- factor(c("Obeso1", "Obeso1", "Obeso2", "Obeso2", "Obeso2"))

# Objeto edgeR, filtrado y normalización
y <- DGEList(counts = counts, group = grupo)
y <- y[filterByExpr(y), , keep.lib.sizes = FALSE]
y <- calcNormFactors(y)

# Primer plot 
plotMDS(y, col = c("red", "blue")[grupo], pch = 16, cex = 2)

#Vemos que aparecen tres puntos separados y dos de ellos dentro del mimso grup

# 4. Expresión diferencial
y <- estimateCommonDisp(y)
test <- exactTest(y)
res <- topTags(test, n = Inf)$table
res

#Tabla con todos los genes
write.csv(res, "tabla_resultados_edgeR.csv")

# Genes significativos
sig <- res[res$FDR < 0.05 & abs(res$logFC) > log2(1.5), ]
sig

#Guardamos la tabla SOLO CON LOS SIGNIFICATIVOS 
write.csv(sig, "genes_significativos.csv")

# Nos salen los mismos genes 
# MC4R, LEPR, PCSK1, POMC, SH2B1, FTO, SIM1, UBR2. 

#Podemos tambine plotear con un volcano y un heatmap a ver que tal 

# Volcano plot
plot(res$logFC, -log10(res$FDR), pch = 16,
     col = ifelse(rownames(res) %in% rownames(sig), "red", "grey"),
     xlab = "log2 Fold Change", ylab = "-log10(FDR)", main = "Volcano plot")
text(sig$logFC, -log10(sig$FDR), labels = rownames(sig), pos = 3, cex = 0.7)


#El heatmap 
logcpm <- cpm(y, log = TRUE)
heatmap(logcpm[rownames(sig), ], scale = "row", margins = c(10, 6), main = "Genes diferenciales")


#Los gráicos así osn de prueba se pueden mejorar bastante con nuevos paquetes 

#Carga de paquetes 
library(ggplot2)
library(ggrepel)
library(pheatmap)

# Volcano plot mejorado

res$Gene <- rownames(res)
res$Expresion <- "No significativo"
res$Expresion[res$FDR < 0.05 & res$logFC >  log2(1.5)] <- "Mayor en Obeso2"
res$Expresion[res$FDR < 0.05 & res$logFC < -log2(1.5)] <- "Mayor en Obeso1"

volcano <- ggplot(res, aes(logFC, -log10(FDR), colour = Expresion)) +
  geom_point(size = 3) +
  geom_text_repel(data = subset(res, Expresion != "No significativo"),
                  aes(label = Gene), size = 3.5, show.legend = FALSE) +
  scale_colour_manual(values = c("Mayor en Obeso1" = "red",
                                 "Mayor en Obeso2" = "blue",
                                 "No significativo" = "grey70")) +
  geom_vline(xintercept = c(-log2(1.5), log2(1.5)), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  labs(title = "Volcano plot: Obeso2 vs Obeso1 (edgeR)",
       x = "log2 Fold Change", y = "-log10(FDR)", colour = NULL) +
  theme_bw()

#LO vemos 
print(volcano)

# Heatmap mejorado
anotacion <- data.frame(Grupo = grupo, row.names = colnames(logcpm))

pheatmap(logcpm[rownames(sig), ], scale = "row",
         annotation_col = anotacion,
         annotation_colors = list(Grupo = c(Obeso1 = "red", Obeso2 = "blue")),
         color = colorRampPalette(c("navy", "white", "firebrick"))(50),
         cellwidth = 40, cellheight = 20, angle_col = 45,
         main = "Genes diferenciales Obeso1 vs Obeso2")


#Ahora si podemos ver como se separan mejor, sobretodo en el heatmap la diferenica entre grupos 
