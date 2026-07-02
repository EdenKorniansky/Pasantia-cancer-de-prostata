# ============================================================
# Comparacion_OV_vs_PRAD.R
# Comparacion de result tables OV vs PRAD para cada dataset
# ============================================================

library(ggplot2)
library(ggpubr)

base_path <- "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/BRCAness/expHRD/output"

datasets <- c("GSE229904", "GSE111177", "GSE89223", "GSE147493","GSE147250")

# ============================================================
# FUNCION: cargar y comparar result tables de un dataset
# ============================================================
comparar_dataset <- function(dataset) {
  
  ov   <- read.csv(file.path(base_path, dataset, paste0("result_table_", dataset, "_calib_OV.csv")),   row.names = 1)
  prad <- read.csv(file.path(base_path, dataset, paste0("result_table_", dataset, "_calib_PRAD.csv")), row.names = 1)
  
  cat("\n========================================\n")
  cat("DATASET:", dataset, "\n")
  cat("========================================\n")
  
  # expHRD (deberia ser identico)
  cat("\n--- expHRD ---\n")
  cat("OV:   min=", round(min(ov$expHRD),2),  " max=", round(max(ov$expHRD),2),  " media=", round(mean(ov$expHRD),2),  "\n")
  cat("PRAD: min=", round(min(prad$expHRD),2), " max=", round(max(prad$expHRD),2), " media=", round(mean(prad$expHRD),2), "\n")
  cat("expHRD identico OV vs PRAD:", isTRUE(all.equal(ov$expHRD, prad$expHRD)), "\n")
  
  # p_HRD
  cat("\n--- p_HRD ---\n")
  cat("OV:   min=", round(min(ov$p_HRD),2),   " max=", round(max(ov$p_HRD),2),   " media=", round(mean(ov$p_HRD),2),   "\n")
  cat("PRAD: min=", round(min(prad$p_HRD),2),  " max=", round(max(prad$p_HRD),2),  " media=", round(mean(prad$p_HRD),2),  "\n")
  cat("Rango p_HRD OV:  ", round(max(ov$p_HRD)   - min(ov$p_HRD),2),   "unidades\n")
  cat("Rango p_HRD PRAD:", round(max(prad$p_HRD) - min(prad$p_HRD),2), "unidades\n")
  
  # HRD-high
  cat("\n--- HRD-high (p_HRD >= 42) ---\n")
  cat("OV:  ", sum(ov$p_HRD >= 42),   "de", nrow(ov),   "\n")
  cat("PRAD:", sum(prad$p_HRD >= 42), "de", nrow(prad), "\n")
  
  # Correlacion entre p_HRD OV y PRAD
  cor_pHRD <- cor(ov$p_HRD, prad$p_HRD)
  cat("\nCorrelacion p_HRD OV vs PRAD:", round(cor_pHRD, 4), "\n")
  
  return(invisible(list(ov = ov, prad = prad)))
}

# ============================================================
# CORRER PARA CADA DATASET
# ============================================================
resultados <- lapply(datasets, comparar_dataset)
names(resultados) <- datasets

# ============================================================
# PLOT COMPARATIVO: expHRD vs p_HRD para OV y PRAD
# ============================================================
for (dataset in datasets) {
  
  ov   <- resultados[[dataset]]$ov
  prad <- resultados[[dataset]]$prad
  
  # Construir tabla larga para ggplot
  df_plot <- data.frame(
    paciente    = c(rownames(ov),   rownames(prad)),
    expHRD      = c(ov$expHRD,      prad$expHRD),
    p_HRD       = c(ov$p_HRD,       prad$p_HRD),
    calibracion = c(rep("OV", nrow(ov)), rep("PRAD", nrow(prad)))
  )
  
  p <- ggplot(df_plot, aes(x = expHRD, y = p_HRD, color = calibracion)) +
    geom_point(alpha = 0.7, size = 2) +
    geom_hline(yintercept = 42, linetype = "dashed", color = "black") +
    scale_color_manual(values = c("OV" = "steelblue", "PRAD" = "red")) +
    theme_bw() +
    labs(
      title = paste0(dataset, " — expHRD vs p_HRD: OV vs PRAD"),
      x = "expHRD",
      y = "p_HRD",
      color = "Calibracion"
    ) +
    annotate("text", x = min(df_plot$expHRD), y = 44, 
             label = "umbral HRD-high (42)", hjust = 0, size = 3, color = "black")
  
  ggsave(
    file.path(base_path, dataset, paste0("comparacion_OV_vs_PRAD_", dataset, ".png")),
    plot = p, device = "png", units = "px", width = 1500, height = 1200
  )
  cat("\nGuardado plot comparativo:", dataset, "\n")
}

cat("\n\nFINALIZADO\n")

