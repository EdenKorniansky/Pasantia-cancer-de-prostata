library(dplyr)

normcountsTPM <- read.delim("C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE229904/GSE229904_norm_counts_TPM_GRCh38.p13_NCBI.tsv.gz")
View(normcountsTPM)


saveRDS(normcountsTPM, "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE229904/normcountsTPM_limpio.rds")

#tabla feno que contiene solo RNA-seq y primary tumor (abajo esta como lo habia hecho en otro archivo)
feno <- readRDS("C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE229904/TablaFenotipica1.rds")

#Creo una tabla llamada feno1 a partir de feno, esta tiene que dejar aquellas filas que sean RNAseq y tumor primario
#feno1 <- feno %>%
#  dplyr::filter(library_strategy == "RNA-Seq" & source_name_ch1 == "primary tumor")

#la tabla normcountsTPM se amolda a feno
#lo que deberia ocurrir es que como feno tiene 140 filas (pacientes), normcounts pase a tener esa cantidad de columnas(pacientes).. acutalmente tiene 176


normcountsTPM <- normcountsTPM %>%
  dplyr::select('GeneID', any_of(feno$geo_accession))

rownames(normcountsTPM) <- normcountsTPM$GeneID
normcountsTPM <- normcountsTPM[,-1]

saveRDS(normcountsTPM, "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE229904/normcountsTPM_limpio_RNAseqTumor.rds")


#Ver si son exactamente iguales (mismo orden)
all(rownames(feno) == colnames(normcountsTPM)) #TRUE

#Ver si tienen los mismos pacientes (sin importar el orden)
setequal(rownames(feno), colnames(normcountsTPM)) #TRUE


#Pacientes que están en feno1 pero NO en normcountsTPM:
setdiff(rownames(feno), colnames(normcountsTPM))

#Pacientes que están en normcountsTPM pero NO en feno1:
setdiff(colnames(normcountsTPM), rownames(feno1))
