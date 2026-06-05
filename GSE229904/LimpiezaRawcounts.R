library(dplyr)

rawcounts <- read.delim("C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE229904/GSE229904_raw_counts_GRCh38.p13_NCBI (1).tsv.gz")
View(rawcounts)


saveRDS(rawcounts, "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE229904/tablas/rawcounts_limpio.rds")

#tabla feno que contiene solo RNA-seq y primary tumor (abajo esta como lo habia hecho en otro archivo)
feno <- readRDS("C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE229904/TablaFenotipica1.rds")

#Creo una tabla llamada feno1 a partir de feno, esta tiene que dejar aquellas filas que sean RNAseq y tumor primario
#feno1 <- feno %>%
#  dplyr::filter(library_strategy == "RNA-Seq" & source_name_ch1 == "primary tumor")



#la tabla rawcounts se amolda a feno
#lo que deberia ocurrir es que como feno tiene 140 filas (pacientes), rawcounts pase a tener esa cantidad de columnas(pacientes).. acutalmente tiene 176

#que rawcounts se quede con los pacientes de feno filtrada
rawcounts <- rawcounts %>%
  dplyr::select('GeneID', any_of(feno$geo_accession))

rownames(rawcounts) <- rawcounts$GeneID
rawcounts <- rawcounts[,-1]


#Elimino el EntrezID 105369209 dado que mapea con otro Entrez para el mismo Ensembl.
rawcounts <- rawcounts[rownames(rawcounts) != "105369209", ]


saveRDS(rawcounts, "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE229904/tablas/rawcounts_filtrado_RNAseqTumor.rds")


#Ver si son exactamente iguales (mismo orden)
all(rownames(feno) == colnames(rawcounts)) #TRUE

#Ver si tienen los mismos pacientes (sin importar el orden)
setequal(rownames(feno), colnames(rawcounts)) #TRUE


#Pacientes que están en feno1 pero NO en rawcounts:
setdiff(rownames(feno), colnames(rawcounts))

#Pacientes que están en rawcounts pero NO en feno1:
setdiff(colnames(rawcounts), rownames(feno1))






##PREPARACION DE LA TABLA RAWCOUNTS PARA LLEVARLA A rawcountsHRD:


#NORMLAIZO CON DESEQ2 
library(DESeq2)
# DESeq2 requiere un data frame con información de las muestras (colData).
# Como todas tus muestras son del mismo tipo, creamos un colData simple.
colData <- data.frame(
  condicion = rep("mismo_tipo", ncol(rawcounts)),
  row.names = colnames(rawcounts)
)


print(colData)

dds <- DESeqDataSetFromMatrix(countData = rawcounts, #rawcounts es la matriz de expresion raw
                              colData = colData,
                              design = ~ 1)

# Estimar los factores de tamaño. Este es el paso clave de la normalización.
dds <- estimateSizeFactors(dds)

# Obtener la matriz de conteos normalizados.
# La opción 'normalized=TRUE' aplica los factores de tamaño a los conteos crudos.
matriz_normalizada <- counts(dds, normalized = TRUE)
View(matriz_normalizada)
# para guardarlo en un csv
saveRDS(matriz_normalizada, "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE229904/tablas/rawcounts_filtrado_norm.rds")













#(INTENTO FALLIDO)
#CAMBIO LA NOMENCLATURA A ENSEMBL
library(biomaRt)

ensembl <- useMart(
  biomart = "ENSEMBL_MART_ENSEMBL", 
  dataset = "hsapiens_gene_ensembl",
  host = "https://grch37.ensembl.org" #version 37 aclarada por el paper!
)

# Vector de IDs Entrez (los rownames de rawcounts)
IDgenes <- rownames(rawcounts)

# Traducción: Entrez → Ensembl

mapping <- getBM(
  attributes = c("entrezgene_id", "ensembl_gene_id"),
  filters = "ensembl_gene_id",
  values = IDgenes,
  mart = ensembl
)
head(mapping)

#Paso 1: agregar Entrez como columna
rawcounts$entrezgene_id <- rownames(rawcounts)

#Paso 2: merge entre rawcounts y mapping manteniendo todos los genes originales
#pone NA cuando no mapea
rawcounts_mapped <- merge(
  rawcounts,
  mapping,
  by = "entrezgene_id",
  all.x = TRUE
)

#Confirmacion
#repeticiones de los entrez
table(table(rawcounts_mapped$entrezgene_id))
table(table(rawcounts_mapped$ensembl_gene_id))


#Paso 3: ver cuántos no mapearon --> 14601 genes no se tradujeron
sum(is.na(rawcounts_mapped$ensembl_gene_id))


#Paso 4: eliminar los que no mapearon (si rawcountsHRD necesita Ensembl sí o sí)
#rawcounts_mapped <- rawcounts_mapped[!is.na(rawcounts_mapped$ensembl_gene_id), ]












#(NUEVO INTENTO)
#RESULUCION DE NOMUENCLATURA:
#USANDO EL DATASET Human.GRCh38.p13.annot.tsv.gz TRADUZCO LOS GENES DE ID ENTREZ A ENSEMBL. SI NO TIENEN REGISTRO DE ENSEMBL LOS DEJO EN ID ENTREZ.

annot_38 <- read.delim("C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE229904/tablas/Human.GRCh38.p13.annot.tsv.gz", colClasses = "character")

raw_deseq <- readRDS("C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE229904/tablas/rawcounts_filtrado_norm.rds")



# Renombrar la primera columna vacía a algo manejable
raw_deseq <- as.data.frame(raw_deseq)
raw_deseq$GeneID <- rownames(raw_deseq)
rownames(raw_deseq) <- NULL


# Ahora el script funciona normal
idx_38 <- match(raw_deseq$GeneID, annot_38$GeneID)
ensembl_ids_38 <- annot_38$EnsemblGeneID[idx_38]

raw_deseq$GeneID <- ifelse(!is.na(ensembl_ids_38) & ensembl_ids_38 != "",
                           ensembl_ids_38,
                           raw_deseq$GeneID)

# Verificar que funcionó
cat("IDs reemplazados por Ensembl:", sum(grepl("^ENSG", raw_deseq$GeneID)), "\n")
cat("IDs conservados (Entrez):", sum(!grepl("^ENSG", raw_deseq$GeneID)), "\n")

write.csv(raw_deseq,
          "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE229904/raw_deseq_ensembl_38.csv",
          row.names = FALSE, quote = FALSE)

#Resultado:
#27.077 genes reemplazados por Ensembl ID ✔
#12.299 genes conservaron su Entrez ID (porque no tenían Ensembl en la tabla de anotaciones)






#Clone el repositorio de github de expHRD (se encuentra dentro de la carpeta BRCAness). 
#Hay una carpeta que se llama data que contiene un archivo .csv que contiene todos los genes Ensembl que se necesitan como output.

#Obj: chequear que los genes dentro de ese archivo coincidan con los genes ensembl de mi tabla raw_deseq_ensembl.


# Leer el csv y extraer los IDs de la fila HRD_GENE_TOTAL
genes_utiles <- read.csv("C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/BRCAness/expHRD/data/FINAL_98_GENE_ENSG_ID_repo.csv", header=FALSE)

# Extraer la fila TOTAL y eliminar el label y celdas vacías
ids_utiles <- unlist(genes_utiles[genes_utiles[,1] == "HRD_GENE_TOTAL", -1])
ids_utiles <- ids_utiles[ids_utiles != "" & !is.na(ids_utiles)]

# Corroborar cuáles están en raw_deseq_ensembl
presentes    <- ids_utiles[ids_utiles %in% raw_deseq$GeneID]
ausentes     <- ids_utiles[!ids_utiles %in% raw_deseq$GeneID]

cat("Total genes en lista:", length(ids_utiles), "\n")
cat("Presentes en raw_deseq_ensembl:", length(presentes), "\n")
cat("Ausentes:", length(ausentes), "\n")

# Ver cuáles faltan
print(ausentes)


#Total genes en lista: 356 
#Presentes en raw_deseq_ensembl: 350 
#Ausentes: 6 

#"ENSG00000260176" "ENSG00000258647"    "LOC349196"  "ENSG00000248569" "ENSG00000260335" "ENSG00000253771"




#VERIFICAR QUE GENES SON LOS QUE SE UTILIZAN EN LA TABLA DE EJEMPLO QUE TENGO EN EL RESPOSITORIO 
test_expHRD<- read.csv("C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/BRCAness/expHRD/data/TCGA_OV_DEG_test.ENSG.drop.csv")

# Corroborar cuáles están en raw_deseq
presentes    <- ids_utiles[ids_utiles %in% test_expHRD$X]
ausentes     <- ids_utiles[!ids_utiles %in% test_expHRD$X]

cat("Total genes en lista:", length(ids_utiles), "\n")
cat("Presentes en raw_deseq_ensembl:", length(presentes), "\n")
cat("Ausentes:", length(ausentes), "\n")
#Confirmo que el dataset de referencia usa todos los genes utiles.








#VERIFICAR SI ESTO MISMO PASA USANDO EL GEMONA HUMANO 37 QUE USA EL PAPER

#Problema: formato incorrecto y no tiene Entrez ID
anno_37 <- read.delim("C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE229904/Homo_sapiens.GRCh37.87.chr.gtf.gz", comment.char="#")
View(anno_37)                   








#VERIFICAR EL ENTREZ DE LOS 6 ENSEMBL FALTANTES Y VER SI ESTAN EN LA TABLA
#En base a los ENSG buscar cuales son sus Entrez ID y ver si estan en la tabla raw_deseq_ensembl.

# Cargar librería
library(biomaRt)

# Tus 6 genes faltantes
ausentes <- c("ENSG00000260176", "ENSG00000258647", "LOC349196", 
              "ENSG00000248569", "ENSG00000260335", "ENSG00000253771")

# Conectarse a Ensembl GRCh38
mart <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl")

# Filtrar solo los que son ENSG (LOC349196 no es un Ensembl ID)
ausentes_ensg <- ausentes[grepl("^ENSG", ausentes)]

# Buscar Entrez ID para cada ENSG
mapeo_ausentes <- getBM(
  attributes = c("ensembl_gene_id", "entrezgene_id", "external_gene_name"),
  filters    = "ensembl_gene_id",
  values     = ausentes_ensg,
  mart       = mart
)

print(mapeo_ausentes)



#LOC349196 no es un Ensembl ID sino un símbolo de gen NCBI, así que lo separé del resto. Para ese podés buscarlo aparte con:

mapeo_LOC <- getBM(
  attributes = c("ensembl_gene_id", "entrezgene_id", "external_gene_name"),
  filters    = "external_gene_name",
  values     = "LOC349196",
  mart       = mart
)
print(mapeo_LOC)






#MAPEO LO MISMO QUE ARRIBA PERO CON EL GRch37:

mart_37 <- useEnsembl(biomart = "genes",
                      dataset = "hsapiens_gene_ensembl",
                      host = "https://grch37.ensembl.org")

# Buscar Entrez para los 5 ENSG
mapeo_ausentes_37 <- getBM(
  attributes = c("ensembl_gene_id", "entrezgene_id", "external_gene_name"),
  filters    = "ensembl_gene_id",
  values     = ausentes_ensg,
  mart       = mart_37
)
print(mapeo_ausentes_37)

#GENES RECUPERADOS: 
# ENSG00000248569        441089  CTC-512J14.5
#ENSG00000258647     100144604   LINC00930

#Esos Entrez estan en mi tabla raw_deseq_ensembl?
entrez_recuperados <- c("441089", "100144604")

presentes <- entrez_recuperados[entrez_recuperados %in% raw_deseq_ensembl$GeneID]
ausentes_final <- entrez_recuperados[!entrez_recuperados %in% raw_deseq_ensembl$GeneID]

cat("Presentes en la tabla:", presentes, "\n")
cat("Ausentes en la tabla:", ausentes_final, "\n")


# Buscar LOC349196
mapeo_LOC_37 <- getBM(
  attributes = c("ensembl_gene_id", "entrezgene_id", "external_gene_name"),
  filters    = "external_gene_name",
  values     = "LOC349196",
  mart       = mart_37
)
print(mapeo_LOC_37)




#TRADUCCION DE LOS 5 GENES AUSENTES ENCONTRADOS!
#ENSG00000260176  Novel transcript
#ENSG00000258647 100144604 
#LOC349196  349196 
#ENSG00000248569 441089
#ENSG00000260335 606724
#ENSG00000253771 646405


reemplazos <- c(
  "100144604" = "ENSG00000258647",
  "349196"    = "LOC349196",
  "441089"    = "ENSG00000248569",
  "606724"    = "ENSG00000260335",
  "646405"    = "ENSG00000253771"
)

raw_deseq$GeneID <- ifelse(
  raw_deseq$GeneID %in% names(reemplazos),
  reemplazos[raw_deseq$GeneID],
  raw_deseq$GeneID
)

# Verificar
cat("Genes reemplazados manualmente:\n")
print(raw_deseq$GeneID[raw_deseq$GeneID %in% reemplazos])




#VUELVO A CORROBORAR CUANTOS GENES PRESENTES EN RAWCOUNTS TENGO FRENTE A LOS 365 QUE SE REQUIEREN

genes_utiles <- read.csv("C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/BRCAness/expHRD/data/FINAL_98_GENE_ENSG_ID_repo.csv", header=FALSE)

# Extraer la fila TOTAL y eliminar el label y celdas vacías
ids_utiles <- unlist(genes_utiles[genes_utiles[,1] == "HRD_GENE_TOTAL", -1])
ids_utiles <- ids_utiles[ids_utiles != "" & !is.na(ids_utiles)]

# Corroborar cuáles están en raw_deseq_ensembl
presentes    <- ids_utiles[ids_utiles %in% raw_deseq$GeneID]
ausentes     <- ids_utiles[!ids_utiles %in% raw_deseq$GeneID]

cat("Total genes en lista:", length(ids_utiles), "\n")
cat("Presentes en raw_deseq_ensembl:", length(presentes), "\n")
cat("Ausentes:", length(ausentes), "\n")

# Ver cuáles faltan
print(ausentes)
#Ausentes: 1 ERA LO ESPERADO, PERFECTO!!!




#ARMO TABLA CON LOS 355 GENES QUE LOGRE TRADUCIR + EL QUE NO PUDE TRADUCIR CON EXPRESION 0
# Filtrar raw_deseq_ensembl para quedarse solo con los 355
tabla_355 <- raw_deseq[raw_deseq$GeneID %in% ids_utiles, ]


cat("Genes recuperados:", nrow(tabla_355), "\n")
#Antes me habian dado 365 genes porque tenia un Ensembl duplicado ("ENSG00000130703") porque 2 Entrez mapeaban a uno mismo, por eso elimine uno de ellos y resolvi


cat("Filas duplicadas:", sum(duplicated(tabla_355$GeneID)), "\n")
print(tabla_355$GeneID[duplicated(tabla_355$GeneID)])




# Agregar fila de ceros para ENSG00000260176
fila_ceros <- data.frame(
  GeneID = "ENSG00000260176",
  matrix(0, nrow = 1, ncol = ncol(tabla_355) - 1,
         dimnames = list(NULL, colnames(tabla_355)[-1]))
)

tabla_356 <- rbind(tabla_355, fila_ceros)
cat("Genes totales tras agregar faltante:", nrow(tabla_356), "\n")

rownames(tabla_356) <- tabla_356$GeneID
tabla_356 <- tabla_356[-1]



# Guardar
saveRDS(tabla_356,
          "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/BRCAness/expHRD/data/Input_expHRD.rds")



saveRDS(tabla_356,
        "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE229904/tablas/Input_expHRD.rds")


write.csv(
  tabla_356,
  "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE229904/tablas/Input_expHRD.csv",
  row.names = FALSE,
  quote = FALSE
)

write.csv(
  tabla_356,
  "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/BRCAness/expHRD/data/Input_expHRD.csv",
  row.names = FALSE,
  quote = FALSE
)
