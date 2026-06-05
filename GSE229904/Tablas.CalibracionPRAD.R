#PARA LA CALIBRACION NECESITO UNA TABLA CON LOS SCARHRD DE LOS PACIENTES Y OTRA CON SU EXPRESION GENETICA


#PARA LA TABLA DE SCARHRD ANALOGA A OV_HRD:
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

TCGA_PRAD_f <- read.delim("C:/Users/edenk/OneDrive/PASANT~1/GSE229~1/tablas/GDACBR~1.0/GDACBR~1.0/PRADRN~1.TXT", header=FALSE)

cat("Dimensiones originales:", dim(TCGA_PRAD_f), "\n")  # genes x pacientes

cat("Primeros IDs:", colnames(TCGA_PRAD_f)[1:5], "\n")


# PASO 1: Usar fila 1 como colnames
colnames(TCGA_PRAD_f) <- as.character(TCGA_PRAD_f[1, ])
TCGA_PRAD_f <- TCGA_PRAD_f[-1, ]  # borrar fila 1

# PASO 2: Borrar fila 2 (metadata gene_id / normalized_count)
TCGA_PRAD_f <- TCGA_PRAD_f[-1, ]  # ahora la fila 2 original es la fila 1

# PASO 3: Limpiar IDs de genes (?|100130426 → 100130426)
# La primera columna se llama "Hybridization REF" y tiene los genes
rownames(TCGA_PRAD_f) <- gsub(".*\\|", "", TCGA_PRAD_f[, "Hybridization REF"])
TCGA_PRAD_f <- TCGA_PRAD_f[, -1]  # borrar la columna de genes

#PASO 4: Quedarme con las muestras tumorales. cuarto campo 01-09
# PASO 1: Usar fila 1 como colnames
colnames(TCGA_PRAD_f) <- as.character(TCGA_PRAD_f[1, ])
TCGA_PRAD_f <- TCGA_PRAD_f[-1, ]  # borrar fila 1

# PASO 2: Borrar fila 2 (metadata gene_id / normalized_count)
TCGA_PRAD_f <- TCGA_PRAD_f[-1, ]

# PASO 3: Limpiar IDs de genes (?|100130426 → 100130426)
rownames(TCGA_PRAD_f) <- gsub(".*\\|", "", TCGA_PRAD_f[, "Hybridization REF"])
TCGA_PRAD_f <- TCGA_PRAD_f[, -1]

# PASO 4: Quedarse solo con muestras tumorales (4to campo 01-09)
# Extraer el 4to campo de cada ID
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

# PASO 5: Truncar a 3 bloques (TCGA-2A-A8VL)
ids_3bloques <- sapply(colnames(TCGA_PRAD_f), function(x){
  partes <- unlist(strsplit(x, "-"))
  paste(partes[1:3], collapse = "-")
})
cat("\nDuplicados antes de resolver:", sum(duplicated(ids_3bloques)), "\n")
cat("Duplicados:", sum(duplicated(colnames(TCGA_PRAD_f))), "\n")


# ============================================================
# PASO 2: Limpiar IDs de columnas
# TCGA.XJ.A83F.01 → TCGA-XJ-A83F
# ============================================================

#Para xena

ids_originales <- colnames(TCGA_PRAD_x)

# Reemplazar puntos por guiones y sacar el ultimo bloque
ids_limpios <- gsub("\\.", "-", ids_originales)         # puntos → guiones
ids_limpios <- sub("-[^-]*$", "", ids_limpios)           # sacar ultimo bloque (-01)

colnames(TCGA_PRAD_x) <- ids_limpios
cat("\nPrimeros IDs limpios:", colnames(TCGA_PRAD_x)[1:5], "\n")


#Para firebrowse

# Limpiar IDs de pacientes (quedarse con los 3 primeros bloques)
# TCGA-2A-A8VL-01A-21R-A37L-07 → TCGA-2A-A8VL
limpieza_ids <- sapply(colnames(TCGA_PRAD_f), function(x){
  partes <- unlist(strsplit(x, "-"))
  paste(partes[1:3], collapse = "-")
})
colnames(TCGA_PRAD_f) <- limpieza_ids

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

ids_prad_hrd <- PRAD_HRD[[1]]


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
ids_prad_hrd <- PRAD_HRD[[1]]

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
# PASO 4: Filtrar a los 356 genes HRD
# ============================================================
# Leer el gene set
# Leer el gene set
gene_set_before <- readLines(
  "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/BRCAness/expHRD/data/FINAL_98_GENE_ENSG_ID_repo.csv"
)


for (linea in gene_set_before) {
  partes <- unlist(strsplit(linea, ","))
  cat(" -", partes[1], ":", length(partes) - 1, "genes\n")
}

# Tomar SOLO la tercera fila (HRD_GENE_TOTAL)
partes_total <- unlist(strsplit(gene_set_before[3], ","))
genes_hrd <- partes_total[-1]  # sacar el nombre del set
genes_hrd <- genes_hrd[genes_hrd != ""]

cat("\nGenes HRD extraidos (solo TOTAL):", length(genes_hrd), "\n")
cat("Tienen formato ENSG?:", all(startsWith(genes_hrd, "ENSG")), "\n")

# Ver cuales no tienen formato ENSG
no_ensg <- genes_hrd[!startsWith(genes_hrd, "ENSG")]
cat("Genes que NO tienen formato ENSG:\n")
print(no_ensg)

#Era de esperarse el gen LOC349196 no tiene formato ENS
# Sacar LOC349196 y quedarse con los 355 que tienen formato ENSG
genes_hrd_ensg <- genes_hrd[startsWith(genes_hrd, "ENSG")]
cat("Genes con formato ENSG:", length(genes_hrd_ensg), "\n")

# Convertir ENSG → SYMBOL
library(org.Hs.eg.db)
library(AnnotationDbi)

simbolos_hrd <- mapIds(org.Hs.eg.db,
                       keys      = genes_hrd_ensg,
                       column    = "SYMBOL",
                       keytype   = "ENSEMBL",
                       multiVals = "first")

cat("Genes con simbolo encontrado:", sum(!is.na(simbolos_hrd)), "\n")
cat("Genes SIN simbolo (NA):", sum(is.na(simbolos_hrd)), "\n")

# Ver cuales no se pudieron mapear
no_mapeados <- names(simbolos_hrd[is.na(simbolos_hrd)])
cat("ENSG sin simbolo:\n")
print(no_mapeados)






#En total 7 genes no mapearon:
#"ENSG00000260176"  → es el novel transcript que coincide con la vez pasada
#"ENSG00000277925" → ?????????????????????????????????????????????
#"ENSG00000258647" → tmb coincide con la vez pasada: symbol: LINC00930
#"ENSG00000248569" →  tmb coincide con la vez pasada: symbol: CRSP89
#"ENSG00000260335"  →  tmb coincide con la vez pasada: symbol: LOC606724
#"ENSG00000253771" →  tmb coincide con la vez pasada: symbol: TPTE2P1
#+ “LOC349196” →  tmb coincide con la vez pasada: symbol: LINC00965


# Verificar cuales de los simbolos encontrados por tu companera estan en Xena
simbolos_manuales <- c("LOC349196 ", "CRSP89", "LOC606724", "TPTE2P1", "LINC00965")
cat("¿Cuales estan en Xena?\n")
print(simbolos_manuales[simbolos_manuales %in% rownames(TCGA_PRAD_filtrado)])
cat("¿Cuales NO estan en Xena?\n")
print(simbolos_manuales[!simbolos_manuales %in% rownames(TCGA_PRAD_filtrado)])



#BUSQUEDA DEL MATCH SYMBOL-ENSG:


# ============================================================
# PASO 5: Guardar
# ============================================================
write.csv(
  TCGA_PRAD_HRD,
  "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE229904/tablas/PRAD_DEG_test_simbolos.csv",
  row.names = TRUE
)
cat("\nGuardado PRAD_DEG_test_simbolos.csv\n")
