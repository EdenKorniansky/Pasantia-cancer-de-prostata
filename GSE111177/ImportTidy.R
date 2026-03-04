library(gt)
library(gtsummary)
library(dplyr)
library(GEOquery)
library(biomartr)

#IMPORTO DATASETS#######################
exp <- read.delim("C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE111177/Data/GSE111177_norm_counts_FPKM_GRCh38.p13_NCBI.tsv.gz")
                  
View(exp)
                  
#Importo dataset fenotipico el cual lo busco desde R
#BiocManager::install("GEOquery") # esto es solo si necesitqramos instalarlo
set=getGEO("GSE111177")
saveRDS(set, "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE111177/Data/GSE111177_feno_crudo.RDS")
#Para carar el set sin tener que volverlo a descargar, corro el siguiente comando
#set = readRDS("GSE147493_crudo.RDS") comunmente no lo ejecuto pero si algun dia se necesita genial



length(set) # para ver si hay más de un objeto, si el resultado es 1 es correcto
eset <- set[[1]] # accedés al único objeto ExpressionSet
feno_original <- pData(eset) #obtengo la data del fenotipo
View(feno_original)


#LIMPIEZA#####################

#Hacer una funcion que se de cuenta que columnas tienen el mismo dato repetido.

#sapply() aplica la misma función a cada columna de df
#length(unique(x)) > 1 Cuenta cuántos valores distintos tiene la columna.
#Si tiene más de 1, devuelve TRUE → se queda.
#Si tiene solo 1, devuelve FALSE → se borra.
#El vector de TRUE/FALSE dice qué columnas se mantienen.

remove_constant_cols <- function(df) {
  df[ , sapply(df, function(x) length(unique(x)) > 1)]
}

feno.sin.col.redundantes=remove_constant_cols(feno_original)

feno <- feno.sin.col.redundantes

feno<- feno[,-(3:13)]

#Elimino :ch1 en los nombres de las columnas que lo contengan

reemplazar_espacios <- function(nombres) {
  gsub(" ", "_", nombres)
}

names(feno) <- reemplazar_espacios(names(feno))


colnames(feno) <- gsub("\\:ch1$", "", colnames(feno))

colnames(feno)[3] <- "age_at_diagnosis"


#me quedo con el ultimo caracter de algunas columnas (NO TIENEN 888=NA)
library(stringr)
feno$metastasis <- str_sub(feno$metastasis, -1)
feno$recurrence <- str_sub(feno$recurrence, -1)


#Si aparece ": 888" = NA, sino quedarse con el ultimo caracter
#PARA NEOADJUVANT ADT DURATION
feno$neoadjuvant_adt_duration <- ifelse(
  grepl(": 888$", feno$neoadjuvant_adt_duration),  # si termina en ": 888"
  NA,                                     # poner NA
  sub(".*: ", "", feno$neoadjuvant_adt_duration)  # si no, quedarse con lo que sigue a ": "
)
# Pasar a numérico
feno$neoadjuvant_adt_duration <- as.numeric(feno$neoadjuvant_adt_duration)

#PARA PRIMARY GLEASON SCORE
feno$primary_gleason_grade <- ifelse(
  grepl(": 888$", feno$primary_gleason_grade),  # si termina en ": 888"
  NA,                                     # poner NA
  sub(".*: ", "", feno$primary_gleason_grade)  # si no, quedarse con lo que sigue a ": "
)
# Pasar a numérico
feno$primary_gleason_grade <- as.numeric(feno$primary_gleason_grade)


#PARA SECONDARY GLEASON SCORE
feno$neoadjuvant_adt_duration <- as.numeric(feno$neoadjuvant_adt_duration)

#PARA PRIMARY GLEASON SCORE
feno$secondary_gleason_grade <- ifelse(
  grepl(": 888$", feno$secondary_gleason_grade),  # si termina en ": 888"
  NA,                                     # poner NA
  sub(".*: ", "", feno$secondary_gleason_grade)  # si no, quedarse con lo que sigue a ": "
)
# Pasar a numérico
feno$secondary_gleason_grade <- as.numeric(feno$secondary_gleason_grade)




#como es mas de 1 caracter me quedo con los caracteres siguentes a ": "
feno$psa_at_time_of_diagnosis <- sub(".*: ", "", feno$psa_at_time_of_diagnosis)
# Convertir a numérico si querés que quede como número
feno$psa_at_time_of_diagnosis <- as.numeric(feno$psa_at_time_of_diagnosis)


#cambio a factor/numerico
feno$metastasis <- as.factor(feno$metastasis)
feno$primary_gleason_grade <- as.factor(feno$primary_gleason_grade)
feno$secondary_gleason_grade <- as.factor(feno$secondary_gleason_grade)
feno$recurrence <- as.factor(feno$recurrence)
feno$sample_type <- as.factor(feno$sample_type)
feno$treatment <- as.factor(feno$treatment)

feno$neoadjuvant_adt_duration <- as.numeric(feno$neoadjuvant_adt_duration)
feno$psa_at_time_of_diagnosis <- as.numeric(feno$psa_at_time_of_diagnosis)
feno$age_at_diagnosis <- as.numeric(feno$age_at_diagnosis)

#Creo un anueva columna de ID_paciente
feno$ID_paciente <- sub("-.*", "", feno$title)


saveRDS(feno, file = "Data/GSE111177_feno_limpio.RDS")



