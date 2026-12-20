###############################################################################
################ COMPARACIÓN DATOS ORIGINALES VS SINCRONIZADOS ################
###############################################################################

# 1. PREPARACIÓN DEL ENTORNO: LIBRERÍAS

library(BiocManager)
library(ggplot2)
library(tidyverse)


# 2. CARGAR Y PREPARAR DATOS
# 2.1. Importar archivo txt de datos "Originales" (FASTQ originales)

original <- read.table("C:/Users/NEREA/Downloads/Estadisticas_Mapeo_Original.txt", header = FALSE, col.names = c("Ruta", "Variable", "Separador", "Valor"))

original <- original %>%
  separate(Ruta, into = c("Carpeta", "Individuo"),         # extraer los nombres
           sep = "/", extra = "drop") %>%
  mutate(Valor = as.numeric(gsub(",", "", Valor))) %>%     # formato númerico
  select(Individuo, Variable, Valor) %>%                   # conservar esas columnas
  pivot_wider(names_from = Variable, values_from = Valor)  # columnas

# 2.2 Añadimos una columna para calcular el % mapeo huérfano
# A pesar del 99% inicial de mapeo, la mayoría

original <- original %>%
  mutate(percent_orphan = (num_orphan / num_processed)*100) %>%
  mutate(percent_mapped_final = percent_mapped - percent_orphan)

# 2.3. Importamos archivo txt de datos "sincronizados" (FASTQ sincronizados)
sincronizados <- read.table("C:/Users/NEREA/Downloads/Estadisticas_Mapeo_Sincronizados.txt", header = FALSE, col.names = c("Ruta", "Variable", "Separador", "Valor"))

sincronizados <- sincronizados %>%
  separate(Ruta, into = c("Carpeta", "Individuo"),         # extraer los nombres
           sep = "/", extra = "drop") %>%
  mutate(Valor = as.numeric(gsub(",", "", Valor))) %>%     # formato númerico
  select(Individuo, Variable, Valor) %>%                   # conservar esas columnas
  pivot_wider(names_from = Variable, values_from = Valor)  # columnas

# 2.4. Calculamos también las columnas de % mapeo huérfano y global final

sincronizados <- sincronizados %>%
  mutate(percent_orphan = (num_orphan / num_processed)*100) %>%
  mutate(percent_mapped_final = percent_mapped - percent_orphan)


# 3. GRAFICAR DIFERENCIAS
# 3.1. Ahora, graficamos para ver diferencias conjuntas Original vs Sincronizado para cada muestra

# Combinamos las dos tablas

original$Metodo <- "Original"
sincronizados$Metodo <- "Sincronizados"

comparacion <- bind_rows(original, sincronizados)

# Comparamos el número de fragmentos procesados
ggplot(comparacion, aes(x = Individuo, y = num_processed, fill = Metodo)) +
  geom_col(position = "dodge") +
  labs(x = "Individuo", y = "Número de fragmentos procesados") +
  scale_fill_manual(values = c("salmon", "steelblue")) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# Comparamos el número de fragmentos mapeados
ggplot(comparacion, aes(x = Individuo, y = num_mapped, fill = Metodo)) +
  geom_col(position = "dodge") +
  labs(x = "Individuo", y = "Número de fragmentos mapeados") +
  scale_fill_manual(values = c("salmon", "steelblue")) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# Comparamos el número de fragmentos procesados y mapeados en cada muestra

comparacion_pares <- comparacion %>%
  pivot_longer(
    cols = c(num_processed, num_mapped),
    names_to = "Estadistica",
    values_to = "Fragmentos"
  )

ggplot(comparacion_pares,
       aes(x = Individuo, y = Fragmentos, fill = Estadistica)) +
  geom_col(position = "dodge") +
  facet_wrap(~ Metodo) +
  scale_fill_manual(
    values = c("steelblue", "salmon"),
    labels = c("Procesados", "Mapeados")
  ) +
  labs(x = "Individuo", y = "Número de fragmentos", fill = NULL) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# Comparamos con esa nueva tabla los porcentajes mapeo total (a priori), 
# mapeo húerfanos y mapeo global final

comparacion_pares_porcentajes <- comparacion_pares %>%
  pivot_longer(
    cols = c("percent_mapped", "percent_orphan", "percent_mapped_final"),
    names_to = "Grupos",
    values_to = "Porcentaje"
  )

ggplot(comparacion_pares_porcentajes,
       aes(x = Individuo, y = Porcentaje, fill = Grupos)) +
  geom_col(position = "dodge") +
  facet_wrap(~ Metodo) +
  scale_fill_manual(
    values = c(
      percent_mapped = "steelblue",
      percent_orphan = "salmon",
      percent_mapped_final = "olivedrab4"
    ),
    breaks = c("percent_mapped", "percent_orphan", "percent_mapped_final"),
    labels = c("Mapeo global", "Mapeo huérfano", "Mapeo no huérfano")
  ) +
  labs(x = "Individuo", y = "Porcentaje de mapeo (%)", fill = NULL) +
  ylim(0, 100) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))


# 4. SACAR TABLA CON DIFERENTES CANTIDADES DE SECUENCIAS POR INDIVIDUO

# Primero cargar archivo
data_multiqc_original <- read.table("C:/Users/NEREA/Downloads/fastqc_sequence_counts_plot_original.txt", header = TRUE)

# Calcular total de lecturas en una nueva columna
data_multiqc_original$Total_Reads <- data_multiqc_original$Unique_Reads + data_multiqc_original$Duplicate_Reads

# Lo mismo para el archivo del análisis con FASTQ sincronizados
data_multiqc_sincronizados <- read.table("C:/Users/NEREA/Downloads/fastqc_sequence_counts_plot_sincronizados.txt", header = TRUE)
data_multiqc_sincronizados$Total_Reads <- data_multiqc_sincronizados$Unique_Reads + data_multiqc_sincronizados$Duplicate_Reads


# Combinamos las dos tablas

data_multiqc_original$Metodo <- "Original"
data_multiqc_sincronizados$Metodo <- "Sincronizados"

data_multiqc_total <- bind_rows(data_multiqc_original, data_multiqc_sincronizados) %>%
  separate(Sample, into = c("Name", "Fichero")) %>%
  select("Name", "Fichero", "Total_Reads", "Metodo")

# Transformar la tabla al formato final
# Queremos poner dos filas (R1 y R2) y tantas columnas como individuos, separando por Método

library(tidyr)
library(dplyr)

numero_lecturas <- data_multiqc_total %>%
  pivot_wider(
    names_from = c(Metodo, Name),
    values_from = Total_Reads,
    names_glue = "{Name}_{Metodo}"
  )

# numero_lecturas <- numero_lecturas %>%
#   mutate(Separacion = "")
# 
# numero_lecturas <- numero_lecturas %>%
#   select(Fichero, ends_with("Original"), Separacion, ends_with("Sincronizados"))

# names(numero_lecturas) <- gsub(
#   "_Original|_Sincronizados", "",
#   names(numero_lecturas)
# )


# 5. UNIR LA GRÁFICA CON LA TABLA PARA CORRELACIONAR
library(patchwork)

grafico <- ggplot(comparacion_pares_porcentajes,
       aes(x = Individuo, y = Porcentaje, fill = Grupos)) +
  geom_col(position = "dodge") +
  facet_wrap(~ Metodo) +
  scale_fill_manual(
    values = c(
      percent_mapped = "steelblue",
      percent_orphan = "salmon",
      percent_mapped_final = "olivedrab4"
    ),
    breaks = c("percent_mapped", "percent_orphan", "percent_mapped_final"),
    labels = c("Mapeo global", "Lecturas huérfanas", "Lecturas no huérfanas")
  ) +
  labs(x = "", y = "Porcentaje de mapeo (%)", fill = NULL) +
  ylim(0, 100) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
            legend.position = "top",
            legend.direction = "horizontal"
  ) +
  guides(fill = guide_legend(nrow = 1))

# grafico / patchwork::wrap_table(numero_lecturas) #este no deja porque nombres están duplicados

# install.packages("gridExtra")
library(gridExtra)
library(grid)

# Convertir gráfico a gtable
g <- ggplotGrob(grafico)

# Crear tabla sin encabezados
tabla <- tableGrob(
  numero_lecturas,
  rows = NULL,
  cols = NULL
)

# Ajustar anchos de la tabla
tabla$widths <- unit(rep(1, length(tabla$widths)), "null")

# Combinar gráfico y tabla
plot_junto <- grid.arrange(
  g,
  tabla,
  ncol = 1,
  heights = c(3, 0.4)
)

ggsave("C:/Users/NEREA/Downloads/plot_junto.jpg", dpi=300)
