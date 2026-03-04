library(dplyr)

rawcounts <- read.delim("C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE229904/GSE229904_raw_counts_GRCh38.p13_NCBI (1).tsv.gz")
View(rawcounts)


saveRDS(rawcounts, "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE229904/rawcounts_limpio.rds")

#tabla feno que contiene solo RNA-seq y primary tumor (abajo esta como lo habia hecho en otro archivo)
feno <- readRDS("C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE229904/TablaFenotipica1.rds")

#Creo una tabla llamada feno1 a partir de feno, esta tiene que dejar aquellas filas que sean RNAseq y tumor primario
#feno1 <- feno %>%
#  dplyr::filter(library_strategy == "RNA-Seq" & source_name_ch1 == "primary tumor")



#la tabla rawcounts se amolda a feno
#lo que deberia ocurrir es que como feno tiene 140 filas (pacientes), rawcounts pase a tener esa cantidad de columnas(pacientes).. acutalmente tiene 176

rawcounts <- rawcounts %>%
  dplyr::select('GeneID', any_of(feno$geo_accession))

rownames(rawcounts) <- rawcounts$GeneID
rawcounts <- rawcounts[,-1]

saveRDS(rawcounts, "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE229904/rawcounts_limpio_RNAseqTumor.rds")


#Ver si son exactamente iguales (mismo orden)
all(rownames(feno) == colnames(rawcounts)) #TRUE

#Ver si tienen los mismos pacientes (sin importar el orden)
setequal(rownames(feno), colnames(rawcounts)) #TRUE


#Pacientes que están en feno1 pero NO en rawcounts:
setdiff(rownames(feno), colnames(rawcounts))

#Pacientes que están en rawcounts pero NO en feno1:
setdiff(colnames(rawcounts), rownames(feno1))


#PREPARACION DE LA TABLA RAWCOUNTS PARA LLEVARLA A rawcountsHRD:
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
  filters = "entrezgene_id",
  values = IDgenes,
  mart = ensembl
)
head(mapping)

#Paso 1: agregar Entrez como columna
rawcounts$entrezgene_id <- rownames(rawcounts)

#Paso 2: merge manteniendo todos los genes originales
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
write.csv(
  matriz_normalizada,
  file = "GSE229904_rawcounts_limpio_deseq.csv",
  quote = FALSE,
  row.names = TRUE
)
