# ============================================================
# LimpiezaRawcounts_GSE147493.R
# ============================================================

library(DESeq2)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(data.table)

# ============================================================
# PASO 1: Leer rawcounts
# ============================================================
rawcounts <- fread(
  "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE147493/Data/GSE147493_raw_counts_GRCh38.p13_NCBI.tsv.gz"
)
cat("Dimensiones originales:", dim(rawcounts), "\n")
cat("Primeras columnas:", colnames(rawcounts)[1:5], "\n")
print(rawcounts[1:3, 1:3])

# ============================================================
# PASO 2: EntrezID como rownames
# ============================================================
ids_entrez <- as.character(rawcounts$GeneID)  # OJO: columna se llama GeneID en tsv
rawcounts_mat <- as.matrix(rawcounts[, -1])   # sacar primera columna
rownames(rawcounts_mat) <- ids_entrez

cat("Primeros rownames:", head(rownames(rawcounts_mat), 5), "\n")
cat("Rango de valores:", range(rawcounts_mat), "\n")

# ============================================================
# PASO 3: Normalizar con DESeq2
# ============================================================
colData <- data.frame(
  condicion = rep("mismo_tipo", ncol(rawcounts_mat)),
  row.names = colnames(rawcounts_mat)
)

dds         <- DESeqDataSetFromMatrix(countData = rawcounts_mat, colData = colData, design = ~ 1)
dds         <- estimateSizeFactors(dds)
norm_counts <- counts(dds, normalized = TRUE)

cat("Dimensiones normalizadas:", dim(norm_counts), "\n")
cat("Primeros rownames norm_counts:", head(rownames(norm_counts), 5), "\n")

saveRDS(norm_counts,
        "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE147493/Data/GSE147493_rawcounts_deseq2.rds")

# ============================================================
# PASO 4: Filtrar genes HRD con rownames ENSG
# ============================================================
gene_set_before <- readLines(
  "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/BRCAness/expHRD/data/FINAL_98_GENE_ENSG_ID_repo.csv"
)
partes_total   <- unlist(strsplit(gene_set_before[3], ","))
genes_hrd      <- partes_total[-1]
genes_hrd      <- genes_hrd[genes_hrd != ""]
genes_hrd_ensg <- genes_hrd[startsWith(genes_hrd, "ENSG")]

entrez_hrd <- mapIds(org.Hs.eg.db,
                     keys      = genes_hrd_ensg,
                     column    = "ENTREZID",
                     keytype   = "ENSEMBL",
                     multiVals = "first")

mapeo <- data.frame(
  ENSG     = c(names(entrez_hrd[!is.na(entrez_hrd)]),
               "LOC349196",
               "ENSG00000258647",   # LINC00930
               "ENSG00000248569",   # CRSP89
               "ENSG00000260335",   # LOC606724
               "ENSG00000253771",   # TPTE2P1
               "ENSG00000277925"),  # TERC
  EntrezID = c(as.character(entrez_hrd[!is.na(entrez_hrd)]),
               "349196", "100144604", "441089", "606724", "646405", "7012"),
  stringsAsFactors = FALSE
)

cat("Genes HRD presentes:", sum(mapeo$EntrezID %in% rownames(norm_counts)), "\n")
cat("Genes HRD ausentes:", sum(!mapeo$EntrezID %in% rownames(norm_counts)), "\n")

mapeo_ausente <- mapeo[!mapeo$EntrezID %in% rownames(norm_counts), ]
cat("Genes ausentes:\n")
print(mapeo_ausente)

mapeo_presente  <- mapeo[mapeo$EntrezID %in% rownames(norm_counts), ]
GSE147493_HRD   <- norm_counts[mapeo_presente$EntrezID, ]
rownames(GSE147493_HRD) <- mapeo_presente$ENSG

cat("\nDimensiones tras filtrar:", dim(GSE147493_HRD), "\n")

# Agregar fila de ceros para ENSG00000260176
fila_ceros <- matrix(0, nrow = 1, ncol = ncol(GSE147493_HRD),
                     dimnames = list("ENSG00000260176", colnames(GSE147493_HRD)))
GSE147493_HRD <- rbind(GSE147493_HRD, fila_ceros)
cat("Dimensiones finales:", dim(GSE147493_HRD), "\n")

saveRDS(GSE147493_HRD,
        "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE147493/Data/GSE147493_HRD_input.rds")

write.csv(
  GSE147493_HRD,
  "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/BRCAness/expHRD/data/GSE147493/GSE147493_HRD_input.csv",
  row.names = TRUE
)


