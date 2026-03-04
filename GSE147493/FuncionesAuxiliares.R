#1) Revisar si todos los nombres de columnas de la tabla genómica están en los IDs de la tabla fenotípica
#2) Reordenar ambas para que queden en el mismo orden de pacientes.

sync_pheno_exp <- function(pheno, exp) {
  # 1️⃣ Extraer IDs
  pheno_ids <- rownames(pheno)
  exp_ids <- colnames(exp)
  exp_ids <- exp_ids[exp_ids != "GeneID"]  # Sacar columna de genes
  
  # 2️⃣ Chequear faltantes en cada sentido
  #setdiff(x, y) → devuelve los elementos que están en x pero NO en y
  
  #Dame todos los pacientes que están en la tabla genómica pero NO en la tabla fenotípica.
  missing_in_pheno <- setdiff(exp_ids, pheno_ids)
  
  #Dame todos los pacientes que están en la tabla fenotipica pero NO en la tabla expmica.
  missing_in_exp  <- setdiff(pheno_ids, exp_ids)
  
  if (length(missing_in_pheno) > 0) {
    warning("Estos IDs NO están en la tabla fenotípica:\n",
            paste(missing_in_pheno, collapse = ", "))
  }
  
  if (length(missing_in_exp) > 0) {
    warning("Estos IDs NO están en de expresion:\n",
            paste(missing_in_exp, collapse = ", "))
  }
  
  # 3️⃣ Mantener solo IDs comunes
  #intersect(x, y) devuelve los elementos que están en ambos vectores.
  common_ids <- intersect(pheno_ids, exp_ids)
  #common_ids es un vector con solo los pacientes que existen en ambas tablas.
  #Las tablas se van a guiar por el orden que quedo aca
  
  # 4️⃣ Reordenar
  pheno_sync <- pheno[match(common_ids, pheno_ids), ]
  exp_sync  <- exp[ , c("GeneID", common_ids)]
  
  saveRDS(feno_sync, "feno_sync.RDS")
  saveRDS(exp_sync, "exp_sync.RDS")
  
  # 5️⃣ Devolver
  return(list(
    pheno = pheno_sync,
    exp  = exp_sync
  ))
}

#Como feno esta en formato ExpressionSet, arriba de todo ya cambio el formato a data.frame asi no me salta mas error
sync_pheno_exp(feno, exp)


