feno <- readRDS("C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE89223/GSE89223_Feno_Limpio.RDS")

#elimino columna source_name_ch1 que es redundante a la columna tissue
feno <- feno[,-3]
#me quedo solo con el tipo de tejido que es la primera palabra que aparece por fila
feno$tissue <- sub(" .*", "", feno$tissue)


exp <- read.delim("C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE89223/IDdeGenes.gz")
#Me llama la atencion que los valores no son decimales

#paso a rownames las filas de GeneID
rownames(exp) <- exp$GeneID
exp <- exp[,-1]

#transloco exp para que los pacientes esten en rownames
exp = t(exp)

#creo una columna de ID pacientes para mergear las tablas
feno$ID.patient <- rownames(feno)

class(exp)
exp <- as.data.frame(exp) #porque es una matriz
exp$ID.patient <- rownames(exp)
head(exp[, c(1:3, ncol(exp))]) # verifico que se agrego la columna porque no se puede visualizar en la tabla


tabla_unificada <- merge(feno, exp, by = "ID.patient", all = TRUE)

rownames(tabla_unificada) <- tabla_unificada$ID.patient
tabla_unificada <- tabla_unificada[,-1]
# elimino geo_accession??

saveRDS(tabla_unificada, "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE89223/TablasUnificadas_GSE89223.RDS")
