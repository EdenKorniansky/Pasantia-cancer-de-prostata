#-----------------------------------------------------------------------------------
#tabla genes Nico
tabla_genesFirmaMasHK <- readRDS("C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE229904/tabla_genesCandidatosMasHK.RDS")

#Agregar una columna de IDentrez a la tabla de siete genes
library(biomaRt)
ensembl <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl")

ids_ensembl <- tabla_genesFirmaMasHK$ID_ENSEMBL

# Usamos getBM para obtener la correspondencia
mapping <- getBM(
  attributes = c("ensembl_gene_id", "entrezgene_id"),
  filters = "ensembl_gene_id",
  values = ids_ensembl,
  mart = ensembl
)

tabla_genesFirmaMasHK <- merge(
  tabla_genesFirmaMasHK,
  mapping,
  by.x = "ID_ENSEMBL",        # nombre en tu tabla original
  by.y = "ensembl_gene_id",   # nombre en la tabla de mapping
  all.x = TRUE
)

#-----------------------------------------------------------------------------
# dejar en la tabla unificada solo los 16 genes que se encuentran en la tabla anterior

# Convertir genes a caracteres para comparar con nombres de columnas
genes_interes <- as.character(tabla_genesFirmaMasHK$entrezgene_id)

# Paso 1: Determinar qué genes realmente están en la tabla
genes_en_tabla <- intersect(genes_interes, colnames(tabla_unificada))

# Paso 2:Confirmar columnas fenotípicas (todas menos las columnas con nombres de genes entrez)
col_fenotipicas <- colnames(tabla_unificada[,1:22])

class(genes_en_tabla)
class(col_fenotipicas)
col_fenotipicas <- as.character(unlist(col_fenotipicas))

# Paso 3: Construir nueva tabla solo con fenotipos y genes de interés
tabla_unificada_genes <- tabla_unificada[, c(col_fenotipicas, genes_en_tabla)]


#---------------------------------------------------------------------------
#pasar a ID ensembl los ID entrez

# Paso 1: Obtener correspondencia entre entrez y ensembl de tabla_genesFirmaMasHK
# Solo nos interesa el mapping que ya tenés
mapping <- tabla_genesFirmaMasHK[, c("entrezgene_id", "ID_ENSEMBL")]

# Paso 2: Filtrar el mapping para los genes que están en tabla_unificada_genes (solo entrez)
mapping <- mapping[mapping$entrezgene_id %in% colnames(tabla_unificada_genes), ]

# Paso 3: Generar un vector que asocie entrez -> ensembl
# Usamos named vector para facilitar reemplazo de nombres
entrez_to_ensembl <- setNames(as.character(mapping$ID_ENSEMBL), as.character(mapping$entrezgene_id))

# Paso 4: Renombrar las columnas genes en tabla_unificada_genes que son IDs entrez por sus Ensembl
# Primero identificamos las columnas genes entrez en la tabla
genes_entrez_cols <- intersect(names(entrez_to_ensembl), colnames(tabla_unificada_genes))

# Ahora reemplazamos esos nombres en colnames
colnames(tabla_unificada_genes)[
  colnames(tabla_unificada_genes) %in% genes_entrez_cols
] <- entrez_to_ensembl[genes_entrez_cols]



saveRDS(tabla_unificada_genes, "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE229904/TablasUnificadas_16Genes_GSE229904.RDS")
