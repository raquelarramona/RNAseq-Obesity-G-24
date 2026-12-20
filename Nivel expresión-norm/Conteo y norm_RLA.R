#Creación de matriz de conteo a partir de archivos quant.sf obtenidos con Salmon. 
#Raquel Larramona

install.packages("BiocManager")

BiocManager::install(c("tximport","DESeq2"))
library("tximport")
library("DESeq2")

#definir nombres de las muestras
muestras_n<-c("AbrahamSimpson","HomerSimpson","MargeSimpson","PattyBouvier","SelmaBouvier")

#Definir donde estan los archivos quant.sf dentro de cada muestra

Archivos <- setNames(
  file.path(
    "C:/Users/Raquel/Desktop/Master bioinformatica/Secuenciacion y omicas de prox generacion/Actividades/mubio03_act2/mubio03_act2/Resultados_Noelia/Resultados_Noelia/Salmon_resultados",
    muestras_n,
    "quant.sf"
  ),
  muestras_n
)

# indico cual es el arvhivo para unificar los transcritos a los genes

tx2gene <- read.delim(
  file.path("C:/Users/Raquel/Desktop/Master bioinformatica/Secuenciacion y omicas de prox generacion/Actividades/mubio03_act2/mubio03_act2/Resultados_Noelia/Resultados_Noelia", "Transcrito_a_Gen.tsv"),
  header = TRUE
)

#Importar salmon a nivel de gen de acuerdo a nuestros archivos. 
txi <- tximport(
  Archivos,
  type    = "salmon",
  tx2gene = tx2gene
)

#comprobación de que se ha creado todo correctamente. 
dim(txi$counts)
head(txi$counts)

#exportar matriz de conteo

counts <- as.data.frame(txi$counts)

write.csv(
  counts,
  file = "counts_genes.csv",
  quote = FALSE
)

#realizar normalización con DESeq2

help("DESeq2")

#determinación de muestras, en este caso unicamente para identificarlas
coldata <- data.frame(
  row.names = muestras_n,
  condition = factor(rep("muestra", length(muestras_n)))
)

#creacion de objeto DESeq2 desde tximport y unicamente normalización (por eso diseño es 1
dds <- DESeqDataSetFromTximport(
  txi,
  colData = coldata,
  design = ~ 1
)

#se aplica la funcion estimateSizeFactors para calcular los factores de tamaño, en este caso se usa por defecto y aplica la media de los transcritos.
dds <- estimateSizeFactors(dds)
normalizationFactors(dds) #normalizacion en cada gen y muestra

#creación archivo counts normalizados
counts_norm <- counts(dds, normalized = TRUE)
head(counts_norm)

write.csv(
  counts_norm,
  "counts_normalizados_DESeq2.csv"
)
