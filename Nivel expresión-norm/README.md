# Creación de matriz de conteo a partir de archivos quant.sf obtenidos con Salmon. 
```
## contenido carpeta

```
Novel expression-norm/
├── Conteo Tximport                      # Contiene el CSV con el conteo de genes (unificando sus transcritos) en cada individuo
├── Normalización DESeq2      # Contiene CSV con el conteo de genes normalizado según la medida de los transcritos
├── Conteo y norm_RLA.R           # Codigo en R partiendo de los datos obtenidos en Salmon
├── Enviroment_count_norm.RData    # Ambiente de R para continuar posteriormente con el analisis diferencial en DESeq2
├── README
```
## Paquetes necesarios para este analisis
```
"tximport" version 1.40.0
"DESeq2" version 1.52.0
```
## Archivos de entrada
```
quant.sf de "AbrahamSimpson"
quant.sf de "HomerSimpson"
quant.sf de "MargeSimpson"
quant.sf de "PattyBouvier"
quanti.sf de "SelmaBouvier"
Transcrito_a_Gen.tsv
```
## Archivos de salida
```
Counts_genes.csv
conts_normalizados.csv
```
### ver archivo código R para más información del analisis
