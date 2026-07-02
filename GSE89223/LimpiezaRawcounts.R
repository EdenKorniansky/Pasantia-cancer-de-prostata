library(data.table)
library(DESeq2)
library(org.Hs.eg.db)
library(AnnotationDbi)

# ============================================================
# PASO 1: Limpiar — EntrezID como rownames
# ============================================================
rawcounts <- fread(
  "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE89223/GSE89223_raw_counts_GRCh38.p13_NCBI.tsv.gz"
)

ids_entrez    <- as.character(rawcounts$GeneID)
rawcounts_mat <- as.matrix(rawcounts[, -1])
rownames(rawcounts_mat) <- ids_entrez

cat("Dimensiones:", dim(rawcounts_mat), "\n")
cat("Rango de valores:", range(rawcounts_mat), "\n")

# ============================================================
# PASO 2: Normalizar con DESeq2
# ============================================================
colData <- data.frame(
  condicion = rep("mismo_tipo", ncol(rawcounts_mat)),
  row.names = colnames(rawcounts_mat)
)

dds         <- DESeqDataSetFromMatrix(countData = rawcounts_mat, colData = colData, design = ~ 1)
dds         <- estimateSizeFactors(dds)
norm_counts <- counts(dds, normalized = TRUE)

cat("Dimensiones normalizadas:", dim(norm_counts), "\n")

saveRDS(norm_counts,
        "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE89223/GSE89223_rawcounts_deseq2.rds")

# ============================================================
# PASO 3: Filtrar 355 genes HRD (+ fila ceros para ENSG00000260176)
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

# Mapeo completo incluyendo casos manuales y TERC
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

mapeo_presente <- mapeo[mapeo$EntrezID %in% rownames(norm_counts), ]
GSE89223_HRD   <- norm_counts[mapeo_presente$EntrezID, ]
rownames(GSE89223_HRD) <- mapeo_presente$ENSG

cat("Dimensiones finales:", dim(GSE89223_HRD), "\n")

# Agregar fila de ceros para ENSG00000260176 (novel transcript sin EntrezID)
fila_ceros <- matrix(0, nrow = 1, ncol = ncol(GSE89223_HRD),
                     dimnames = list("ENSG00000260176", colnames(GSE89223_HRD)))
GSE89223_HRD <- rbind(GSE89223_HRD, fila_ceros)
cat("Dimensiones tras agregar novel transcript:", dim(GSE89223_HRD), "\n")

saveRDS(GSE89223_HRD,
        "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE89223/GSE89223_HRD_input.rds")
cat("Guardado GSE89223_HRD_input.rds\n")

write.csv(
  GSE89223_HRD,
  "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/BRCAness/expHRD/data/GSE89223/GSE89223_HRD_input.csv",
  row.names = TRUE
)
