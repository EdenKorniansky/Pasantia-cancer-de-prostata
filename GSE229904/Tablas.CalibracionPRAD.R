#PARA LA CALIBRACION NECESITO UNA TABLA CON LOS SCARHRD DE LOS PACIENTES Y OTRA CON SU EXPRESION GENETICA


#PARTE 1: PARA LA TABLA DE SCARHRD ANALOGA A OV_HRD:
# La tabla de analisis de scarHRD en pacientes pan-cancer se obtuvo del paper:
#https://link.springer.com/article/10.1186/s40364-015-0033-4
#Se descargo la tabla Additional file 8: Table S1. (download TXT )

# ============================================================
# PASO 1: Bajar los IDs oficiales de TCGA-PRAD desde GDC
# ============================================================
#if (!require("BiocManager")) install.packages("BiocManager")
#BiocManager::install("TCGAbiolinks")
library(TCGAbiolinks)

# Bajar clinical data de TCGA-PRAD para obtener los IDs oficiales
query_prad <- GDCquery(
  project      = "TCGA-PRAD",
  data.category = "Clinical",
  data.type    = "Clinical Supplement",
  data.format  = "BCR Biotab"
)
GDCdownload(query_prad)
clinical_prad <- GDCprepare(query_prad)

# clinical_prad es una lista, la tabla principal es esta:
tabla_pacientes <- clinical_prad$clinical_patient_prad

# Ver las primeras filas
head(tabla_pacientes)

# Las primeras 2 filas son metadata (CDE_ID, etc), hay que saltearlas
# Extraer IDs saltando las dos primeras filas de encabezado
ids_prad_oficiales <- unique(tabla_pacientes$bcr_patient_barcode)

# Sacar las filas de metadata que no son IDs reales
ids_prad_oficiales <- ids_prad_oficiales[!ids_prad_oficiales %in% 
                                           c("bcr_patient_barcode", "CDE_ID:2003301")]

cat("IDs oficiales PRAD:", length(ids_prad_oficiales), "\n")
head(ids_prad_oficiales)

# ============================================================
# PASO 2: Leer el archivo de Marquard 2015
# ============================================================
tabla <- read.delim("C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE229904/tablas/scarHRDcalibracionPRAD.txt")
View(tabla)

# Renombrar columna HRD-LOH que tiene guion
colnames(tabla)[colnames(tabla) == "HRD-LOH"] <- "HRD.LOH"

cat("Total pacientes en Marquard:", nrow(tabla), "\n")
head(tabla)


# ============================================================
# PASO 3: Filtrar por IDs oficiales de TCGA-PRAD
# ============================================================
# Los IDs en Marquard tienen formato TCGA-XX-XXXX (mismo que clinical)
tabla_prad <- tabla[tabla$Tumor %in% ids_prad_oficiales, ]
cat("Pacientes PRAD encontrados:", nrow(tabla_prad), "\n")


# ============================================================
# PASO 4: Quedarse solo con las columnas necesarias
# y calcular scarHRD como cuarta columna
# ============================================================

tabla_prad <- tabla_prad[, c("Tumor", "NtAI", "LST", "HRD.LOH")]
tabla_prad$scarHRD <- tabla_prad$NtAI + tabla_prad$LST + tabla_prad$HRD.LOH

cat("\nPrimeras filas:\n")
head(tabla_prad)

cat("\n--- Estadisticas scarHRD PRAD ---\n")
cat("Min:   ", min(tabla_prad$scarHRD), "\n")
cat("Max:   ", max(tabla_prad$scarHRD), "\n")
cat("Media: ", mean(tabla_prad$scarHRD), "\n")
cat("HRD-high (>=42):", sum(tabla_prad$scarHRD >= 42), "de", nrow(tabla_prad), "\n")



# ============================================================
# PASO 5: Guardar — equivalente al OV_HRD.csv
# ============================================================

# Tabla completa (Tumor, NtAI, LST, HRD.LOH, scarHRD)
write.csv(
  tabla_prad,
  "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE229904/tablas/PRAD_HRD_completa.csv",
  row.names = FALSE
)

# Tabla reducida equivalente a OV_HRD.csv (solo ID + scarHRD)
PRAD_HRD <- data.frame(
  row.names = tabla_prad$Tumor,
  HRD       = tabla_prad$scarHRD
)
write.csv(
  PRAD_HRD,
  "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE229904/tablas/PRAD_HRD.csv",
  row.names = TRUE
)

saveRDS(PRAD_HRD,
        "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE229904/tablas/PRAD_HRD.rds")


#PARA LA TABLA DE EXPRESION GENETICA ANALOGA A TCGA_OV_DEG_test.ENSG.drop.csv (back_data)

#VOY A SEGUIR ESTE FLUJO DE TRABAJO:

#Bajar RNA-seq TCGA-PRAD completo (UCSC Xena o GDC) 
#↓ 
#Filtrar a los 325 pacientes de PRAD_HRD y pasar IDs symbol a Ensembl
#↓
#Filtrar a los 356 genes HRD (FINAL_98_GENE_ENSG_ID_repo.csv) 
#↓ 
#Normalizar con DESeq2 
#↓ 
#PRAD_DEG_test.ENSG.csv → reemplaza a TCGA_OV_DEG_test.ENSG.drop.csv 




library(dplyr)

# ============================================================
# PASO 1: Leer la tabla de expresion de Xena - Firebrowse
# ============================================================
TCGA_PRAD_x <- read.delim("C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE229904/tablas/TCGA.PRAD.sampleMap_HiSeqV2.gz")

cat("Dimensiones originales:", dim(TCGA_PRAD_x), "\n")  # genes x pacientes

cat("Primeros IDs:", colnames(TCGA_PRAD_x)[1:5], "\n")

TCGA_PRAD_f <- read.delim("C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE229904/tablas/TCGA_PRAD_firebrowse/PRAD.rnaseqv2__illuminahiseq_RSEM.txt", header=FALSE)

cat("Dimensiones originales:", dim(TCGA_PRAD_f), "\n")  # genes x pacientes

cat("Primeros IDs:", colnames(TCGA_PRAD_f)[1:5], "\n")

# PASO 1: Usar fila 1 como colnames
colnames(TCGA_PRAD_f) <- as.character(TCGA_PRAD_f[1, ])
TCGA_PRAD_f <- TCGA_PRAD_f[-1, ]  # borrar fila 1

# PASO 2: Borrar fila 2 (metadata gene_id / normalized_count)
TCGA_PRAD_f <- TCGA_PRAD_f[-1, ]  # ahora la fila 2 original es la fila 1

# PASO 3: Limpiar IDs de genes
# Formato ?|entrezID → entrezID
# Formato SYMBOL|entrezID → SYMBOL|entrezID (dejar intacto)

ids_genes <- TCGA_PRAD_f[, "Hybridization REF"]

ids_genes_limpios <- ifelse(
  startsWith(ids_genes, "?|"),        # si empieza con ?|
  gsub("^\\?\\|", "", ids_genes),     # sacar el ?| y dejar solo el entrezID
  ids_genes                            # sino dejarlo intacto
)

rownames(TCGA_PRAD_f) <- ids_genes_limpios
TCGA_PRAD_f <- TCGA_PRAD_f[, -1]  # borrar la columna de genes



# ============================================================
# PASO 2: Limpiar IDs de columnas
# TCGA.XJ.A83F.01 → TCGA-XJ-A83F
# ============================================================

#PARA XENA

ids_originales <- colnames(TCGA_PRAD_x)

# Reemplazar puntos por guiones y sacar el ultimo bloque
ids_limpios <- gsub("\\.", "-", ids_originales)         # puntos → guiones
ids_limpios <- sub("-[^-]*$", "", ids_limpios)           # sacar ultimo bloque (-01)

colnames(TCGA_PRAD_x) <- ids_limpios
cat("\nPrimeros IDs limpios:", colnames(TCGA_PRAD_x)[1:5], "\n")


#PARA FIREBROWSE

#Quedarse solo con muestras tumorales (4to campo 01-09)
# Formato: TCGA-2A-A8VL-01A-21R-A37L-07
cuarto_campo <- sapply(colnames(TCGA_PRAD_f), function(x){
  partes <- unlist(strsplit(x, "-"))
  substr(partes[4], 1, 2)  # primeros 2 caracteres del 4to bloque (ej: "01" de "01A")
})

cat("Valores unicos del 4to campo:\n")
print(table(cuarto_campo))

# Filtrar: quedarse solo con 01-09
muestras_tumor <- names(cuarto_campo[as.numeric(cuarto_campo) <= 9])
TCGA_PRAD_f <- TCGA_PRAD_f[, muestras_tumor]
cat("\nMuestras tras filtrar tumor:", ncol(TCGA_PRAD_f), "\n")

#Truncar a 3 bloques y verificar duplicados
ids_3bloques <- sapply(colnames(TCGA_PRAD_f), function(x){
  partes <- unlist(strsplit(x, "-"))
  paste(partes[1:3], collapse = "-")
})

cat("\nDuplicados en 3 bloques:", sum(duplicated(ids_3bloques)), "\n")
#OJO: hay 1 duplicado!
# Ver cual es el duplicado
duplicado <- ids_3bloques[duplicated(ids_3bloques)]
cat("ID duplicado:", duplicado, "\n")

# Ver las dos muestras que generan ese duplicado
muestras_duplicadas <- colnames(TCGA_PRAD_f)[ids_3bloques == duplicado]
cat("Muestras originales duplicadas:\n")
print(muestras_duplicadas)

#"TCGA-V1-A9O5-06A-11R-A41O-07" "TCGA-V1-A9O5-01A-11R-A41O-07"
#ME QUEDO CON LA SEGUNDA PORQUE ES 01A, AL PARECER ESTE VALOR APARECIA EN EL CUARTO CAMPO

# Quedarse con 01A (tumor primario) y descartar 06A (metastasis)
# Aplicar ids_3bloques descartando el duplicado (primer ocurrencia = 06A, segunda = 01A)
# Como queremos 01A que aparece segundo, descartamos el primero

TCGA_PRAD_f <- TCGA_PRAD_f[, !duplicated(ids_3bloques, fromLast = TRUE)]
ids_3bloques_final <- ids_3bloques[!duplicated(ids_3bloques, fromLast = TRUE)]
colnames(TCGA_PRAD_f) <- ids_3bloques_final

cat("Dimensiones finales:", dim(TCGA_PRAD_f), "\n")
cat("Duplicados:", sum(duplicated(colnames(TCGA_PRAD_f))), "\n")
cat("Primeros colnames:", head(colnames(TCGA_PRAD_f), 5), "\n")

saveRDS(TCGA_PRAD_f, 
        "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE229904/tablas/TCGA_PRAD_f.rds")

# ============================================================
# PASO 3: Filtrar a los 325 pacientes de PRAD_HRD
# ============================================================

PRAD_HRD <- read.csv(
  "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE229904/tablas/PRAD_HRD.csv",
  row.names = 1
)

#Para xena

ids_prad_hrd <- rownames(PRAD_HRD)
ids_prad_hrd

# Ahora cruzar con TCGA_PRAD_x
cat("\nPacientes en PRAD_HRD:", length(ids_prad_hrd), "\n")
cat("Pacientes en Xena:", ncol(TCGA_PRAD_x), "\n")
cat("Pacientes en comun:", sum(ids_prad_hrd %in% colnames(TCGA_PRAD_x)), "\n")


# Filtrar columnas
ids_comunes <- ids_prad_hrd[ids_prad_hrd %in% colnames(TCGA_PRAD_x)]
TCGA_PRAD_filtrado_x <- TCGA_PRAD_x[, ids_comunes]
cat("Dimensiones tras filtrar pacientes:", dim(TCGA_PRAD_filtrado), "\n")



# Para firebrowse
PRAD_HRD <- read.csv(
  "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE229904/tablas/PRAD_HRD.csv",
  row.names = 1
)
ids_prad_hrd <- rownames(PRAD_HRD)

# Ver cuantos coinciden
cat("\nPacientes en PRAD_HRD:", length(ids_prad_hrd), "\n")
cat("Pacientes en Firebrowse:", ncol(TCGA_PRAD_f), "\n")
cat("Pacientes en comun:", sum(ids_prad_hrd %in% colnames(TCGA_PRAD_f)), "\n")

# Filtrar columnas
ids_comunes_f <- ids_prad_hrd[ids_prad_hrd %in% colnames(TCGA_PRAD_f)]
TCGA_PRAD_filtrado_f <- TCGA_PRAD_f[, ids_comunes_f]
View(TCGA_PRAD_filtrado_f)
cat("Dimensiones tras filtrar pacientes:", dim(TCGA_PRAD_filtrado_f), "\n")

saveRDS(TCGA_PRAD_filtrado_f, 
        "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE229904/tablas/TCGA_PRAD_filtrado_f.rds")



# ============================================================
# PASO 4: Normalizacion con DESeq2 TCGA_PRAD_filtrado_f
# ============================================================


library(DESeq2)

# Verificar que los valores son numericos
# Firebrowse entrega character por el proceso de limpieza, hay que convertir
TCGA_PRAD_filtrado_f_num <- apply(TCGA_PRAD_filtrado_f, 2, as.numeric)
rownames(TCGA_PRAD_filtrado_f_num) <- rownames(TCGA_PRAD_filtrado_f)

cat("Clase de los valores:", class(TCGA_PRAD_filtrado_f_num[1,1]), "\n")
cat("Rango de valores:", range(TCGA_PRAD_filtrado_f_num, na.rm=TRUE), "\n")

# DESeq2 requiere enteros - redondear
TCGA_PRAD_filtrado_f_int <- round(TCGA_PRAD_filtrado_f_num)

# Crear colData
colData_prad <- data.frame(
  condicion = rep("tumor", ncol(TCGA_PRAD_filtrado_f_int)),
  row.names = colnames(TCGA_PRAD_filtrado_f_int)
)

# Crear objeto DESeq2
dds_prad <- DESeqDataSetFromMatrix(
  countData = TCGA_PRAD_filtrado_f_int,
  colData   = colData_prad,
  design    = ~ 1
)

# Estimar factores de tamaño y normalizar
dds_prad <- estimateSizeFactors(dds_prad)

# Obtener matriz normalizada
TCGA_PRAD_norm_f <- counts(dds_prad, normalized = TRUE)

cat("Dimensiones normalizadas:", dim(TCGA_PRAD_norm_f), "\n")
cat("Primeros valores:\n")
print(TCGA_PRAD_norm_f[1:3, 1:3])

# Guardar
saveRDS(TCGA_PRAD_norm_f,
        "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE229904/tablas/TCGA_PRAD_norm_f.rds")



# ============================================================
# PASO 5: Filtrar a los 356 genes HRD en TCGA_PRAD_norm_f
# con rownames en formato ENSG
# ============================================================

# Leer el gene set
gene_set_before <- readLines(
  "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/BRCAness/expHRD/data/FINAL_98_GENE_ENSG_ID_repo.csv"
)

# Ver estructura
for (linea in gene_set_before) {
  partes <- unlist(strsplit(linea, ","))
  cat(" -", partes[1], ":", length(partes) - 1, "genes\n")
}

# Tomar SOLO la tercera fila (HRD_GENE_TOTAL = 356 genes)
partes_total  <- unlist(strsplit(gene_set_before[3], ","))
genes_hrd     <- partes_total[-1]
genes_hrd     <- genes_hrd[genes_hrd != ""]
cat("\nGenes HRD extraidos (TOTAL):", length(genes_hrd), "\n")

# Separar ENSG de no-ENSG
genes_hrd_ensg   <- genes_hrd[startsWith(genes_hrd, "ENSG")]
genes_hrd_noensg <- genes_hrd[!startsWith(genes_hrd, "ENSG")]
cat("Genes en formato ENSG:", length(genes_hrd_ensg), "\n")
cat("Genes sin formato ENSG:", genes_hrd_noensg, "\n")

# Convertir ENSG → EntrezID automatico
library(org.Hs.eg.db)
library(AnnotationDbi)

entrez_hrd <- mapIds(org.Hs.eg.db,
                     keys      = genes_hrd_ensg,
                     column    = "ENTREZID",
                     keytype   = "ENSEMBL",
                     multiVals = "first")

cat("\nGenes con EntrezID automatico:", sum(!is.na(entrez_hrd)), "\n")
cat("Genes SIN EntrezID (NA):", sum(is.na(entrez_hrd)), "\n")

# Construir tabla de mapeo ENSG → EntrezID
# incluyendo casos manuales y LOC349196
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

# ENSG00000260176 se descarta: sin EntrezID en ninguna base de datos NI TAMPOCO AL BUSCARLOS EN EL SCRIPT DE LU.
cat("\nTotal genes en mapeo:", nrow(mapeo), "\n")  # 354

# Extraer EntrezID de cada rowname de la tabla normalizada
entrez_en_tabla <- sapply(rownames(TCGA_PRAD_norm_f), function(x){
  tail(unlist(strsplit(x, "\\|")), 1)
})

# Para cada gen del mapeo, encontrar su rowname en la tabla
mapeo$rowname_tabla <- names(entrez_en_tabla)[match(mapeo$EntrezID, entrez_en_tabla)]

cat("Genes presentes en tabla:", sum(!is.na(mapeo$rowname_tabla)), "\n")
cat("Genes ausentes en tabla:", sum(is.na(mapeo$rowname_tabla)), "\n")

# Filtrar y asignar ENSG como rownames directamente
mapeo_presente <- mapeo[!is.na(mapeo$rowname_tabla), ]
TCGA_PRAD_HRD_f <- TCGA_PRAD_norm_f[mapeo_presente$rowname_tabla, ]
rownames(TCGA_PRAD_HRD_f) <- mapeo_presente$ENSG

cat("\nDimensiones finales:", dim(TCGA_PRAD_HRD_f), "\n")
cat("Primeros rownames (ENSG):\n")
print(head(rownames(TCGA_PRAD_HRD_f), 5))


# Guardar
saveRDS(TCGA_PRAD_HRD_f,
        "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE229904/tablas/TCGA_PRAD_test_f.rds")
cat("Guardado TCGA_PRAD_HRD_f.rds con", nrow(TCGA_PRAD_HRD_f), "genes y rownames ENSG\n")


# Guardar tablas de calibración PRAD en la carpeta de expHRD

# PRAD_HRD.csv — equivalente a OV_HRD.csv
write.csv(
  PRAD_HRD,
  "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/BRCAness/expHRD/data/PRAD_HRD.csv",
  row.names = TRUE
)
cat("Guardado PRAD_HRD.csv\n")

# TCGA_PRAD_test_f.csv — equivalente a TCGA_OV_DEG_test.ENSG.drop.csv
write.csv(
  TCGA_PRAD_test_f,
  "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/BRCAness/expHRD/data/TCGA_PRAD_test_f.csv",
  row.names = TRUE
)
cat("Guardado TCGA_PRAD_test_f.csv\n")