# ============================================================
# CAL_exp_HRD_GSE147493.R
# Pipeline expHRD aplicado a GSE147493
# Calibracion con TCGA-OV (modelo original del paper)
# ============================================================

library(GSVA)
library(ggplot2)
library(ggpubr)

args = c('0', './../data/TCGA_OV_DEG_test.ENSG.drop.csv', 
         './../output/OUT_TABLE.csv', './../output/OUT_plot.png', 
         'confidence', 0.95)

# ============================================================
# PASO 1: Leer back_data (TCGA-OV, n=58)
# ============================================================
read_RNA <- function(option){
  if (option == "0"){
    data <- read.csv(
      'C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/BRCAness/expHRD/data/TCGA_OV_DEG_test.ENSG.drop.csv',
      header = TRUE, sep = ',', row.names = 1, check.names = FALSE
    )
  }
  return(data)
}

back_data <- as.matrix(read_RNA(args[1]))

# ============================================================
# PASO 2: Leer input GSE147493
# ============================================================
data <- read.csv(
  "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/BRCAness/expHRD/data/GSE147493/GSE147493_HRD_input.csv",
  header = TRUE, sep = ",", row.names = 1, check.names = FALSE
)
data <- as.matrix(data)

cat("Dimensiones back_data:", dim(back_data), "\n")
cat("Dimensiones data GSE147493:", dim(data), "\n")

# ============================================================
# PASO 3: Leer gene set (356 genes HRD)
# ============================================================
gene_set_before <- readLines(
  'C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/BRCAness/expHRD/data/FINAL_98_GENE_ENSG_ID_repo.csv'
)

gene_set <- list()
bigname  <- c()
for (m in 1:length(gene_set_before)){
  names <- c(); temp <- c(); j <- 1
  for (i in unlist(strsplit(gene_set_before[m], ','))){
    if (i == '') break
    if (j == 1){ names <- append(names, i); j <- j+1; next }
    temp <- append(temp, i)
  }
  bigname  <- append(bigname, names)
  gene_set <- append(gene_set, list(names = temp))
}
names(gene_set) <- bigname

# ============================================================
# PASO 4: ssGSEA sobre back_data → modelo de regresion
# ============================================================
param  <- ssgseaParam(back_data, gene_set, normalize = FALSE)
ssGSEA <- gsva(param, verbose = FALSE)
ssGSEA[3,] <- ssGSEA[1,] - ssGSEA[2,]

hrd_score <- read.csv(
  'C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/BRCAness/expHRD/data/OV_HRD.csv',
  row.names = 1, check.names = FALSE
)

new_df <- cbind(hrd_score$HRD, ssGSEA[3,])
colnames(new_df) <- c('HRD', 'expHRD')
new_df <- as.data.frame(new_df)

model <- lm(HRD ~ expHRD, data = new_df)

# ============================================================
# PASO 5: Funcion de prediccion y validacion
# ============================================================
cal_HRD <- function(expHRD, model){
  temp_df <- data.frame(expHRD)
  colnames(temp_df) <- c("expHRD")
  results <- predict(model, newdata = temp_df, interval = args[5], level = as.numeric(args[6]))
  df <- data.frame(expHRD, results[,'lwr'], results[,'fit'], results[,'upr'])
  colnames(df) <- c('expHRD', 'LOWER_HRD', 'p_HRD', 'HIGHER_HRD')
  return(df)
}

probability <- function(df){
  out_range <- 0; bins <- c()
  for (x in seq(1, length(rownames(df)))){
    if (df[x,5] > max(df[x,2:4])){ out_range <- out_range+1; bins <- append(bins,'YES') }
    else if (df[x,5] < min(df[x,2:4])){ out_range <- out_range+1; bins <- append(bins,'YES') }
    else { bins <- append(bins,'NO') }
  }
  prob <- round(x=(1-(out_range/length(rownames(df)))), digits=4)
  df <- cbind(df, bins); df$prob <- prob
  colnames(df) <- c('expHRD','CI05_HRD','p_HRD','CI95_HRD','true_HRD',
                    paste0('outlier(n=',out_range,')'), paste0('prob=(',prob,')'))
  return(df)
}

validation_of_model <- cbind(cal_HRD(new_df['expHRD'], model), new_df['HRD'])
base_table <- probability(validation_of_model)
cat("prob base_table:", unique(base_table[,7]), "\n")

# ============================================================
# PASO 6: ssGSEA sobre GSE147493
# ============================================================
param_qu      <- ssgseaParam(data, gene_set, normalize = FALSE)
ssGSEA.qu     <- gsva(param_qu, verbose = FALSE)
ssGSEA.qu[3,] <- ssGSEA.qu[1,] - ssGSEA.qu[2,]

result_table <- cal_HRD(ssGSEA.qu[3,], model)

cat("\n=== Resultados GSE147493 ===\n")
cat("expHRD min:", min(result_table$expHRD), "\n")
cat("expHRD max:", max(result_table$expHRD), "\n")
cat("expHRD media:", mean(result_table$expHRD), "\n")
cat("p_HRD min:", min(result_table$p_HRD), "\n")
cat("p_HRD max:", max(result_table$p_HRD), "\n")
cat("HRD-high (p_HRD >= 42):", sum(result_table$p_HRD >= 42), "de", nrow(result_table), "\n")

# ============================================================
# PASO 7: Plot
# ============================================================
temp_result <- data.frame(result_table$expHRD)
colnames(temp_result) <- c('expHRD')
interval <- predict(model, newdata = temp_result, interval = args[5], level = as.numeric(args[6]))
rownames(interval) <- rownames(result_table)
interval <- cbind(interval, temp_result)

p <- ggplot(new_df, aes(x = expHRD, y = HRD)) +
  stat_smooth(method = lm, formula = y~x, color = 'gray') +
  theme_bw() +
  stat_cor(label.x = 0) +
  geom_point(data = result_table, aes(x = expHRD, y = p_HRD), color = 'red') +
  geom_line(data = interval, aes(x = expHRD, y = lwr), col = 'blue', linetype = "dashed") +
  geom_line(data = interval, aes(x = expHRD, y = upr), col = 'blue', linetype = "dashed") +
  ggtitle("GSE147493 — calibracion TCGA-OV") +
  ylim(-20, 120)

ggsave(
  "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/BRCAness/expHRD/output/GSE147493/expHRD_plot_GSE147493_calib_OV.png",
  plot = p, device = "png", units = "px", width = 1500, height = 1500
)




#GRAFICO CON ESCALA COMO EN CALIBRACION PRAD
p2 <- ggplot(new_df, aes(x = expHRD, y = HRD)) +
  theme_bw() +
  stat_cor(label.x = -10) +
  geom_point(data = result_table, aes(x = expHRD, y = p_HRD), color = 'red') +
  geom_line(data = interval, aes(x = expHRD, y = lwr), col = 'blue', linetype = "dashed") +
  geom_line(data = interval, aes(x = expHRD, y = upr), col = 'blue', linetype = "dashed") +
  geom_abline(intercept = coef(model)[1], slope = coef(model)[2], color = 'gray', linewidth = 1) +
  ggtitle("GSE147493 — calibracion TCGA-OV (escala PRAD)") +
  xlim(-35, 50) +
  ylim(-25, 50)

ggsave(
  "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/BRCAness/expHRD/output/GSE147493/expHRD_plot_GSE147493_calib_OV_escala_PRAD.png",
  plot = p2, device = "png", units = "px", width = 1500, height = 1500
)




# ============================================================
# PASO 8: Guardar resultados
# ============================================================
write.csv(
  result_table,
  "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/BRCAness/expHRD/output/GSE147493/result_table_GSE147493_calib_OV.csv",
  row.names = TRUE
)
cat("Guardado result_table_GSE147493.csv\n")
View(result_table)
