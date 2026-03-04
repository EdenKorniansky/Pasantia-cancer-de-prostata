library(gt)
library(gtsummary)
library(dplyr)
library(GEOquery)
library(biomartr)

#Importo dataset fenotipico el cual lo tengo descargado desde GEO
exp <- read.delim("C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE147493/Data/GSE147493_norm_counts_TPM_GRCh38.p13_NCBI.tsv.gz")
View(exp)


#Importo dataset fenotipico el cual lo busco desde R
#BiocManager::install("GEOquery") # esto es solo si necesitqramos instalarlo
set=getGEO("GSE147493")
saveRDS(set, "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE147493/Data/GSE147493_crudo.RDS")
#Para carar el set sin tener que volverlo a descargar, corro el siguiente comando
#set = readRDS("GSE147493_crudo.RDS") comunmente no lo ejecuto pero si algun dia se necesita genial


length(set) # para ver si hay más de un objeto, si el resultado es 1 es correcto
eset <- set[[1]] # accedés al único objeto ExpressionSet
feno <- pData(eset) #obtengo la data del fenotipo
View(feno)

################################################################################3
#Hacer una funcion que se de cuenta que columnas tienen el mismo dato repetido.

#sapply() aplica la misma función a cada columna de df
#length(unique(x)) > 1 Cuenta cuántos valores distintos tiene la columna.
#Si tiene más de 1, devuelve TRUE → se queda.
#Si tiene solo 1, devuelve FALSE → se borra.
#El vector de TRUE/FALSE dice qué columnas se mantienen.

remove_constant_cols <- function(df) {
  df[ , sapply(df, function(x) length(unique(x)) > 1)]
}

feno.sin.col.redundantes=remove_constant_cols(feno)
###################################################################################


#Limpieza de datos de dataset fenotipico
#Elimino columnas innecesarias
feno <- feno %>% select(title, geo_accession, `disease stage:ch1`, `metastasis:ch1`)


#La columna title comienza a llamarse biopsy tisue que donde cada fila contiene un codigo
feno$biopsy_tissue <- sub(".* ", "", feno$title)  # toma la última palabra
feno$title <- NULL  # elimina la columna original si querés

#Elimino :ch1 en los nombres de las columnas que lo contengan
colnames(feno) <- gsub("\\:ch1$", "", colnames(feno))
colnames(feno)[2] <- "disease_stage"

#Elimino la palabra metastasis dentro de la columna metastasis
feno <- feno %>%
  mutate(metastasis = ifelse(metastasis == "No metastasis", "No", "Yes"))

#convierto en factor disease_stage y metastasis
feno$disease_stage <- as.factor(feno$disease_stage)
feno$metastasis <- as.factor(feno$metastasis)


# hacemos la tabla linda

tab1 = feno %>%
  select(-geo_accession, -biopsy_tissue) %>%
  tbl_summary()

gtsave(data = as_gt(tab1), filename = "prueba.gt.feno.png")
#Hay un biopsy tissue para cada paciente, no se repite
#Metastasis -> 62 YES --> 63%
table(feno$metastasis) 




# modificar tabla exp y feno sincronizadas

class(exp$GeneID)

# para que sea nobre de fila, no tiene que haber repetidos y no tiene que haber NAs
any(duplicated(exp$GeneID)) #no hay duplicados
any(is.na(exp$GeneID)) #no hay valores faltantes

rownames(exp)=as.character(exp$GeneID)
exp=exp[-1]

all(colnames(exp)%in%rownames(feno)) # todos los nombres de las columnas de exp, estan en los nombres de filas de feno
all(rownames(feno)%in%colnames(exp)) # todos los nombres de las filas de feno, estan en los nombres de columnas de exp

# ver si estan en el mismo orden
rownames(feno)==colnames(exp)

# se ordena las columnas de exp en base a las filas de feno
exp=exp[,rownames(feno)]




#Guardar la tabla ya limpia para usar en otro script y no tener que correr de cero todo este
saveRDS(feno,"C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE147493/Data/GSE147493_feno_limpio.RDS")
saveRDS(exp,"C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE147493/Data/GSE147493_exp_limpio.RDS" )

feno = readRDS("C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE147493/Data/GSE147493_feno_limpio.RDS")

exp = readRDS("C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE147493/Data/GSE147493_exp_limpio.RDS")




#Hacer un vector de los IDgenes de feno para traducirlos en ensembl llevandolos a otra tabla

#install.packages("BiocManager")
#BiocManager::install("biomaRt")

library(biomaRt)

ensembl <- useMart(
  biomart = "ENSEMBL_MART_ENSEMBL", 
  dataset = "hsapiens_gene_ensembl",
  host = "https://grch37.ensembl.org" #version 37 aclarada por el paper!
)

# Vector de IDs Entrez (los rownames de tu tabla exp)
IDgenes <- rownames(exp)

# Traducción: Entrez → Ensembl + símbolo + tipo de gen + nombre cromosoma + posicion inicial + posicion final.

mapping <- getBM(
  attributes = c("entrezgene_id", "ensembl_gene_id", "hgnc_symbol", "gene_biotype", "chromosome_name", "start_position", "end_position"),
  filters = "entrezgene_id",
  values = IDgenes,
  mart = ensembl
)
head(mapping)


#Quiero crear en base a la tabla original exp una nueva tabla que se llame exp_na donde la primera columna sea enterez, la segunda ensemblID donde aquellos que se puedan traducir pongan su id traducido y los que no NA y la ultima columna el tipo de gen.


#RESOLUCION PROBLEMA 1:

#crea el dataframe
exp_na <- data.frame(entrezgene_id = IDgenes)

# Unimos usando left join para mantener todos los entrez IDs de exp
exp_na <- merge(
  exp_na, mapping,
  by = "entrezgene_id",
  all.x = TRUE  # <- esto asegura que los que no matchean queden como NA
)
#!!!!!!!!!
#Tiene 44mil filas (original = 39mil) porque algunos tienen un enterz que se traducen a muchos ENSEMBL.


#Si en "CHROMOSOME_NAME" hay un numero entre 1 y 22 o una letra X-Y-MT sera un cromosoma normal o de referencia, sino sera el alternativo o hapolipo.
exp_na$location_type <- ifelse(
  exp_na$chromosome_name %in% c(as.character(1:22), "X", "Y", "MT"),
  "Cromosoma Normal (Referencia)",
  "Contig Alternativo/Haplotipo"
)

#Para aquellos que el chromosome_name es NA, el location_type tambien
exp_na$location_type[is.na(exp_na$chromosome_name)] <- NA

saveRDS(exp_na,"C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE147493/Data/Exp_NA.RDS")
exp_na = readRDS("C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE147493/Data/Exp_NA.RDS")

#queremos una nueva tabla que contenga solo los genes con cromosoma de referencia
exp_na_unico <- exp_na[exp_na$location_type == "Cromosoma Normal (Referencia)",]


saveRDS(exp_na_unico,"C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE147493/Data/Exp_NA_unico.RDS")
exp_na_unico = readRDS("C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE147493/Data/Exp_NA_unico.RDS")

#Al seguir habiendo 1 ID entrez para muchos ensembl, creo una nueva tabla que contenga a solo estos casos
duplicados2=exp_na_unico %>% 
  filter(gene_biotype=="protein_coding") %>% 
  filter(!isUnique(entrezgene_id))

saveRDS(duplicados2,"C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE147493/Data/Problema1_Duplicados.RDS")
duplicados2 = readRDS("C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE147493/Data/Problema1_Duplicados.RDS")

write.csv(duplicados2, "Problema1_Duplicados.csv", row.names = FALSE)





#CODIGO SABRI
#Siguen habiendo duplicados, ej: 1 entrez para 2 ensembl. Ej: entrez=10000
BiocManager::install("clusterProfiler")
library(clusterProfiler)
BiocManager::install("org.Hs.eg.db")
library(org.Hs.eg.db)

converted <- bitr(exp$GeneID,
                  fromType = "ENTREZID",
                  toType = "ENSEMBL",
                  OrgDb = org.Hs.eg.db)


converted$ENSEMBL[converted$ENTREZID == "100008586"] #"ENSG00000236362"

#RARO..
converted$ENSEMBL[converted$ENTREZID == "100037417"] #"ENSG00000099974" "ENSG00000099977" "ENSG00000275758" "ENSG00000275003"
exp_na$ensembl_gene_id[exp_na$entrezgene_id == "100037417"] #"ENSG00000099977" "ENSG00000099974"



#PROBLEMA 2: PENDIENTE!

#Verifico que existe el problema con un ejemplo
duplicados <- exp_na_unico$ensembl_gene_id[duplicated(exp_na_unico$ensembl_gene_id)]
unique(duplicados)

ids_rep_ejemplo <- exp_na_unico$entrezgene_id[exp_na_unico$ensembl_gene_id == "ENSG00000207133"& !is.na(exp_na_unico$ensembl_gene_id)]   
#"100033417" "100033419"  IDs entrez que comparten el mismo ensembl "ENSG00000207133"



#PROBLEMA 3: QUE TIENEN EN COMUN ESTOS GENES QUE NO SE TRADUCEN??    PENDIENTE!
#Hago una tabla con los genes que su enterz no puede traducirse
#Tienen estos genes algo en comun por lo cual no pueden ser traducidos?
enterz_sintraducir <- is.na(exp_na$ensembl_gene_id)
sum(enterz_sintraducir) #14601 --> cantidad de genes

tabla_genes_sintraducir <- exp_na[is.na(exp_na$ensembl_gene_id),]
tabla_genes_sintraducir <- tabla_genes_sintraducir[order(as.numeric(tabla_genes_sintraducir$entrezgene_id)), ]












#CUANDO YA HAGA UNA LIMPIEZA DE MIS DATOS VOY A PODER HACER ESTA PARTE, TRADUCIR LOS ROWNAMES A ENSEMBL.

# Copia para trabajar
exp_tmp <- exp

# Agregamos columna con Entrez IDs
exp_tmp$entrezgene_id <- rownames(exp_tmp)

# Merge entre expresión y mapeo
exp_merged <- merge(mapping, exp_tmp, by = "entrezgene_id")



#Hay ensembl ID duplicados!! no puedo hacerlo rwoname asi nomas, de bo sacar las replicas
duplicados <- exp_merged$ensembl_gene_id[duplicated(exp_merged$ensembl_gene_id)]
duplicados_unicos <- unique(duplicados) # Mostrar los duplicados únicos

exp_sin_duplicados <- exp_merged[!duplicated(exp_merged$ensembl_gene_id), ]


# Asignar Ensembl IDs como rownames
rownames(exp_sin_duplicados) <- exp_sin_duplicados$ensembl_gene_id


#Limpiar columnas auxiliares
exp_ensembl <- exp_sin_duplicados[, !(colnames(exp_sin_duplicados) %in% c("entrezgene_id", "ensembl_gene_id", "hgnc_symbol", "gene_biotype"))]


library(Biobase)
View(exp_na[which(!isUnique(exp_na$ensembl_gene_id)),])
