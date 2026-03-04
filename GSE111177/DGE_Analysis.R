if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("DESeq2")

# Cargar paquetes
library(DESeq2)

# 1. Cargar matriz de cuentas
exp_raw_counts <- read.delim(
  "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE111177/Data/GSE111177_raw_counts_GRCh38.p13_NCBI.tsv.gz",
  row.names = 1
)
# 2. Cargar metadata (fenotipo)
coldata <- readRDS("Data/GSE111177_feno_limpio.RDS")

colnames(coldata)


#Comparar el efecto de la terapia controlando el paciente (ya que son muestras pareadas Pre y Post de los mismos pacientes):
dds <- DESeqDataSetFromMatrix(
  countData = exp_raw_counts,
  colData = coldata,
  design = ~ treatment
)


dds <- DESeq(dds)

res <- results(dds, name="condition_Post_ADT_vs_Pre_ADT")

# Shrink opcional de los log2FC
resLFC <- lfcShrink(dds, coef="condition_Post_ADT_vs_Pre_ADT", type="apeglm")
