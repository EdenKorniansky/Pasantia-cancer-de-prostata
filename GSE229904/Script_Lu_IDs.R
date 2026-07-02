# Leer el archivo tal como lo hace el programa
gene_lines <- readLines('FINAL_98_GENE_ENSG_ID_repo.csv')
# Función para extraer y limpiar los IDs únicos
extract_ids <- function(lines) {
  all_ids <- c()
  for (line in lines) {
    elements <- unlist(strsplit(line, ","))
    ids <- elements[-1] # Quitar etiqueta de categoría
    ids <- ids[ids != "" & !is.na(ids)]
    all_ids <- c(all_ids, ids)
  }
  return(unique(all_ids))
}

ids_unicos <- sort(extract_ids(gene_lines))
# Resultado: 356 IDs únicos.


library(dplyr)
library(jsonlite)
library(tidyr)

# 1. Consulta a la API de HGNC (La "Piedra Rosetta")
url <- "https://rest.genenames.org/fetch/all"
hgnc_data <- fromJSON(url)$response$docs

# 2. Estructuración de la tabla de mapeo
hgnc_map <- hgnc_data %>%
  dplyr::select(SYMBOL = symbol, ENSEMBL = ensembl_gene_id, ENTREZID = entrez_id) %>%
  mutate(across(everything(), ~ sapply(., function(x) if(is.null(x)) NA else x[1])))

# 3. Cruce con la lista de 356 y tratamiento de Locus IDs
mapeo_final_hgnc <- data.frame(ENSEMBL = ids_unicos, stringsAsFactors = FALSE) %>%
  left_join(hgnc_map, by = "ENSEMBL") %>%
  mutate(
    # Parche para identificadores tipo LOC (Entrez directo)
    ENTREZID = ifelse(ENSEMBL == "LOC349196", "349196", ENTREZID),
    SYMBOL = ifelse(ENSEMBL == "LOC349196", "LINC00965", SYMBOL)
  )



if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("org.Hs.eg.db")

library(org.Hs.eg.db)

library(AnnotationDbi)

# todos los Entrez IDs
entrez_ids <- keys(org.Hs.eg.db, keytype = "ENTREZID")

# obtener columnas
tabla <- select(
  org.Hs.eg.db,
  keys = entrez_ids,
  keytype = "ENTREZID",
  columns = c("SYMBOL", "ENSEMBL", "GENENAME","GENETYPE", "MAP")
)

write.csv(tabla, file = "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE229904/tabla_guia_IDs")


# Buscar ENSG00000277925 y ENSG00000260176 en la tabla de HGNC
ensg_buscar <- c("ENSG00000277925", "ENSG00000260176")

cat("=== Busqueda en HGNC ===\n")
resultado_hgnc <- mapeo_final_hgnc[mapeo_final_hgnc$ENSEMBL %in% ensg_buscar, ]
print(resultado_hgnc)

cat("\n=== Busqueda en org.Hs.eg.db ===\n")
resultado_orgdb <- tabla[tabla$ENSEMBL %in% ensg_buscar, ]
print(resultado_orgdb)
