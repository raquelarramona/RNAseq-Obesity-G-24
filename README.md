# Análisis de expresión diferencial de genes relacionados con la obesidad mediante RNA-seq (G24)

## Descripción del proyecto
Este repositorio contiene el desarrollo de una actividad práctica de bioinformática centrada en el análisis de expresión diferencial a partir de datos simulados de RNA-seq.
El objetivo es estudiar las diferencias en los perfiles de expresión de genes relacionados con la obesidad entre dos grupos de individuos, utilizando muestras simuladas de personajes del universo de *Los Simpson*.
El análisis se centra exclusivamente en la comparación entre los grupos **Obeso1 y Obeso2**, con el propósito de identificar los genes que presentan cambios significativos en sus niveles de expresión entre ambos perfiles metabólicos.

## Objetivos
- Realizar el control de calidad y el alineamiento de las lecturas RNA-seq.
- Obtener y cuantificar los niveles de expresión génica.
- Evaluar la necesidad de normalización de los datos.
- Identificar genes diferencialmente expresados entre los grupos Obeso1 y Obeso2.
- Comparar los resultados obtenidos mediante DESeq2 y edgeR.
- Realizar un análisis de enriquecimiento funcional de los genes identificados.
- Interpretar los resultados desde una perspectiva biológica, considerando su posible relación con la obesidad.
- Representar los principales hallazgos en un póster científico.

## Datos de partida
Los datos proporcionados consisten en archivos FASTQ que simulan lecturas de RNA-seq correspondientes a ocho personajes del universo de *Los Simpson*. Las muestras se distribuyen en tres perfiles metabólicos:

| Grupo | Personajes |
|---|---|
| Obeso1 | Abraham Simpson y Homer Simpson |
| Obeso2 | Marge Simpson, Patty Bouvier y Selma Bouvier |
| Normopeso | Bart Simpson, Lisa Simpson y Maggie Simpson |

Aunque los datos incluyen los tres perfiles metabólicos, este proyecto se centra únicamente en la comparación entre **Obeso1 y Obeso2**.

## Comparación objeto de estudio
La comparación realizada es:

**Obesos2 vs Obesos1**
El objetivo es identificar los genes diferencialmente expresados en el grupo Obeso2 tomando como referencia el grupo Obeso1.
Por tanto, la interpretación de los resultados se realizará desde la perspectiva de Obeso2:
- **Genes upregulados:** genes cuya expresión es mayor en Obeso2 respecto a Obeso1.
- **Genes downregulados:** genes cuya expresión es menor en Obeso2 respecto a Obeso1.
Se prestará especial atención a los genes relacionados con la obesidad incluidos en el listado proporcionado para la actividad.

## Flujo de análisis
El proyecto sigue un flujo de trabajo compuesto por cinco etapas principales:

### 1. Control de calidad y alineamiento (QC & Alignment)
En esta primera etapa se realiza el control de calidad de las lecturas RNA-seq para evaluar su integridad y detectar posibles problemas técnicos.
Posteriormente, se lleva a cabo el alineamiento de las lecturas frente a un genoma o transcriptoma de referencia, según el procedimiento establecido.

**Objetivos de esta etapa:**
- Evaluar la calidad de las lecturas.
- Identificar posibles adaptadores, secuencias de baja calidad y otros problemas.
- Alinear las lecturas con la referencia.
- Obtener los datos necesarios para la cuantificación de la expresión génica.

### 2. Cuantificación de la expresión y normalización
A partir de las lecturas obtenidas se genera una matriz de expresión génica que recoge los recuentos asociados a cada gen en cada muestra.
Los transcritos correspondientes a un mismo gen se agrupan para facilitar la interpretación de los resultados.
Se evalúan las diferencias en profundidad de secuenciación y otros factores técnicos para determinar la necesidad de normalizar los datos antes del análisis diferencial.

**Objetivos de esta etapa:**
- Obtener una matriz de recuentos por gen y muestra.
- Evaluar la distribución de los niveles de expresión.
- Comprobar posibles diferencias técnicas entre muestras.
- Aplicar los procedimientos de normalización correspondientes.

### 3. Análisis de expresión diferencial (DESeq2 & edgeR)
Se realiza el análisis de expresión diferencial para identificar los genes que presentan cambios en su expresión entre los grupos Obeso2 y Obeso1.
Para ello se utilizan dos herramientas ampliamente empleadas en el análisis de datos RNA-seq:
- **DESeq2:** permite identificar genes diferencialmente expresados mediante modelos estadísticos basados en distribuciones de recuentos.
- **edgeR:** realiza el análisis diferencial utilizando modelos basados en la distribución binomial negativa.
Se comparan los resultados obtenidos con ambas herramientas para evaluar la consistencia de los genes identificados observandose que el calculo del FDR es diferente en algunos genes por las estrategias previas de filtrado de cada herramientas.

**Interpretación de los resultados:**
- Log2FoldChange positivo: mayor expresión en Obeso2 (upregulación).
- Log2FoldChange negativo: menor expresión en Obeso2 (downregulación).
- Se consideran los valores de significación estadística y los criterios de selección establecidos para identificar los genes diferencialmente expresados.

### 4. Análisis de enriquecimiento funcional
A partir de los genes diferencialmente expresados se realiza un análisis de enriquecimiento funcional para explorar los procesos biológicos y las rutas metabólicas en las que podrían estar implicados.
El análisis permite estudiar si los genes identificados están relacionados con procesos como:
- Regulación del metabolismo energético.
- Metabolismo de lípidos.
- Homeostasis de la glucosa.
- Adipogénesis.
- Señalización hormonal.
- Procesos inflamatorios asociados a la obesidad.
Esta etapa facilita la interpretación biológica de los resultados, proporcionando una visión funcional de los cambios de expresión observados.

### 5. Interpretación de resultados y elaboración del póster científico
Por último, se integran los resultados obtenidos durante el análisis para interpretar las diferencias entre los dos grupos estudiados.
Se presta especial atención a los genes con cambios de expresión más relevantes y a su posible relación con los mecanismos biológicos asociados a la obesidad.
Los principales resultados se representan mediante visualizaciones científicas, entre ellas:
- Volcano plots para identificar genes diferencialmente expresados.
- Heatmaps para visualizar los patrones de expresión entre muestras.
- Tablas de expresión por gen y personaje.
- Representaciones de enriquecimiento funcional y rutas metabólicas.
Finalmente, se sintetizan los resultados en un póster científico siguiendo la plantilla proporcionada para la actividad.

## Estructura del repositorio
El repositorio se organiza siguiendo las distintas etapas del flujo de análisis:
```text
├── QC_Mapeo/
│   └── Control de calidad y alineamiento de lecturas RNA-seq
│
├── Nivel_expresión-norm/
│   └── Cuantificación de expresión génica y normalización
│
├── Normalizacion/
│   └── Normalización y estadísticas derivadas.
│
├── Expresión_diferencial/
│   └── edgeR/
│  
├── Expresión_diferencial_DESeq2/
│   └── DESeq2/
│ 
│ 
├── 04_Analisis_enriquecimiento/
│   └── Análisis de enriquecimiento funcional y rutas metabólicas
│
├── 05_Poster/
│   └── Poster/
│
└── README.md
```

## Resultados esperados
A través de este análisis se pretende:
1. Obtener perfiles de expresión génica comparables entre Obeso1 y Obeso2.
2. Identificar genes upregulados y downregulados en Obeso2.
3. Evaluar la concordancia entre los resultados de DESeq2 y edgeR.
4. Identificar procesos biológicos y rutas metabólicas potencialmente relacionados con las diferencias observadas.
5. Interpretar los resultados en el contexto de la obesidad.
6. Comunicar los principales hallazgos mediante un póster científico.

## Autores
Proyecto realizado en grupo (G24) como parte de la actividad práctica de análisis de expresión diferencial mediante RNA-seq: Nerea Bakartxo Otegui, Noelia Alday, Nuria Crespo, Pablo Llorca, Patricia Mª Santiago, Raquel Larramona
