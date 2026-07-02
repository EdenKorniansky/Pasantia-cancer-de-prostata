#############################
# Overview
# R packages for ssGSEA
# ssGSEA is one of GSVA options
#############################

#############################
# Required packages
# GSVA: For ssGSEA running and gene set determination
# ggplot2: For graph visualization
#############################

#############################
# Required data
# Gene set: including 356 genes which represent HRD
# Input Data: DESEQ2 normalized RNAseq data, CSV format
#############################

#############################
# Parmeters 
# Data: RNAseq Data frame
# gene_set: Gene set for GSVA
# ssGSEA.es (may be changed): result data frame of ssGSEA
#############################

#if (!require("BiocManager", quietly = TRUE))
#install.packages("BiocManager")

#BiocManager::install("GSVA")

library('GSVA') # sever must be installed GSVA
library(ggplot2) # graph plotting
library('ggpubr')

########running time
args = c('0','./../data/TCGA_TNBC_DEG_test.ENSG.drop.csv', './../output/OUT_TABLE.csv', './../output/OUT_plot_DEG.png', 'confidence', 0.95)

# args[1] = option 1: DESEQ2 int
# args[2] = input data
# args[3] = output table
# args[4] = plot save
# args[5] = "confidence" or "prediction" interval
# args[6] = percentage = 0.95 or etc.


######################################
# input data read : input -> RNA seq
read_RNA <- function(option){
  if (option == "0"){ # deseq2
    data <- read.csv('C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/BRCAness/expHRD/data/TCGA_OV_DEG_test.ENSG.drop.csv', header = TRUE, sep =',', row.names = 1, check.names = FALSE)
  }
  return(data)
}

# background RNA data (TCGA-OV, n=58) -> para construir el modelo de regresion
bacK_data <- read_RNA(args[1])

# tus datos de prostata (GSE229904, n=140)
data <- read.csv(
  "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/BRCAness/expHRD/data/GSE229904/Input_expHRD.csv",
  header = TRUE,
  sep = ",",
  row.names = 1,
  check.names = FALSE
)

###########################
# conversion a matriz
data      <- as.matrix(data)
back_data <- as.matrix(bacK_data)

# multiplicacion x5 sobre data
data_x5 <- data * 5

# comparar distribuciones
hist(data,      breaks = 50, main = "data original")
summary(data)
hist(data_x5,   breaks = 50, main = "data x5")
summary(data_x5)
hist(back_data, breaks = 50, main = "back_data TCGA-OV")
summary(back_data)


#########################
# import gene sets : 356 genes
gene_set_before <- readLines('C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/BRCAness/expHRD/data/FINAL_98_GENE_ENSG_ID_repo.csv')

##################
# make gene set
gene_set  <- list()
bigname  <- c()
for (m in 1:length(gene_set_before)){
  names  <- c()
  temp <- c()
  j=1
  for (i in unlist(strsplit(gene_set_before[m],','))){
    if (i ==''){
      break
    }
    if (j==1){
      names <- append(names, i)
      j <- j+1
      next
    }
    temp <- append(temp,i)
  }
  bigname <- append(bigname, names)
  gene_set  <- append(gene_set,list(names= temp ))
}
names(gene_set)  <- bigname
#############################


##############################################
# ssGSEA sobre back_data (TCGA-OV)
# Se usa para construir el modelo de regresion
##############################################
param  <- ssgseaParam(back_data, gene_set, normalize = FALSE)
ssGSEA <- gsva(param, verbose = FALSE)

dim(ssGSEA)
rownames(ssGSEA)

print(ssGSEA)

ssGSEA[3,] <- ssGSEA[1,] - ssGSEA[2,]  # expHRD = positivo - negativo

##################
# import HRD score from TCGA OV test sets (n=58)
hrd_score <- read.csv('C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/BRCAness/expHRD/data/OV_HRD.csv', row.names = 1, check.names = F)

new_df <- cbind(hrd_score$HRD, ssGSEA[3,])
colnames(new_df) <- c('HRD', 'expHRD')
new_df <- as.data.frame(new_df)

#######################
# regression : HRD score ~ expHRD
model <- lm(HRD ~ expHRD, data=new_df)
#confint(model)

#                 2.5 %      97.5 %
#(Intercept) 5.59884283 23.39095372
#expHRD      0.03126888  0.04918377

##################
# HRD prediction function from linear regression model
cal_HRD <- function(expHRD, model){
  temp_df <- data.frame(expHRD)
  colnames(temp_df) <- c("expHRD")
  results <- predict(model, newdata = temp_df, interval = args[5], level=as.numeric(args[6]))
  df <- data.frame(expHRD, results[,'lwr'], results[,'fit'], results[,'upr'])
  colnames(df) <- c('expHRD', 'LOWER_HRD', 'p_HRD','HIGHER_HRD')
  return(df)
}




########################
# validation of our regression models
validation_of_model <- cbind(cal_HRD(new_df['expHRD'], model), new_df['HRD'])

#####################
# probability function
probability <- function(df){
  out_range <- 0
  bins <- c()
  for (x in seq(1,length(rownames(df)))){
    if (df[x,5] > max(df[x,2:4])){
      out_range <- out_range + 1
      bins <- append(bins, 'YES')
    }
    else if (df[x,5] < min(df[x,2:4])){
      out_range <- out_range + 1
      bins <- append(bins, 'YES')
    }
    else{
      bins <- append(bins, 'NO')
    }
  }
  prob <- round(x=(1-(out_range/length(rownames(df)))), digits = 4)
  df <- cbind(df, bins)
  df$prob <- prob
  colnames(df) <- c('expHRD', 'CI05_HRD', 'p_HRD','CI95_HRD',
                    'true_HRD', paste0('outlier(n=',out_range,')'),
                    paste0('prob=(',prob,')'))
  return(df)
}

base_table <- probability(validation_of_model)
# result
# Probability = 1 - (# of outlier/ # total)
# TCGA-OV test set representa 0.6552 probability of regression


1-0.3276


#######################################################
# ======= ANALISIS CON DATA ORIGINAL =================
#######################################################

param_qu      <- ssgseaParam(data, gene_set, normalize = FALSE)
ssGSEA.qu     <- gsva(param_qu, verbose = FALSE)
ssGSEA.qu[3,] <- ssGSEA.qu[1,] - ssGSEA.qu[2,]




# Ver el historial de cambios del paquete para saber cuando cambiaron la sintaxis
news(package = "GSVA")

dim(ssGSEA.qu)
rownames(ssGSEA.qu)
print(ssGSEA.qu)

# result table data original
result_table <- cal_HRD(ssGSEA.qu[3,], model)
temp_result  <- data.frame(result_table$expHRD)
colnames(temp_result) <- c('expHRD')

# interval data original
interval <- predict(model, newdata=temp_result, interval=args[5], level=as.numeric(args[6]))
rownames(interval) <- rownames(result_table)
interval <- cbind(interval, temp_result)

# plot data original
p <- ggplot(new_df, aes(x=expHRD, y=HRD)) +
  stat_smooth(method = lm, formula = y~x, color='gray') +
  theme_bw() +
  stat_cor(label.x=0) +
  geom_point(data=result_table, aes(x=expHRD, y=p_HRD), color='red') +
  geom_line(data=interval, aes(x=expHRD, y=lwr), col='blue', linetype="dashed") +
  geom_line(data=interval, aes(x=expHRD, y=upr), col='blue', linetype="dashed") +
  ggtitle("data original") +
  ylim(-20, 120)

ggsave(
  "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/BRCAness/expHRD/output/GSE229904/expHRD_plot_original_calib_OV.png",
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
  ggtitle("GSE229904 — calibracion TCGA-OV (escala PRAD)") +
  xlim(-35, 50) +
  ylim(-25, 50)


ggsave(
  "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/BRCAness/expHRD/output/GSE229904/expHRD_plot_GSE229904_calib_OV_escala_PRAD.png",
  plot = p2, device = "png", units = "px", width = 1500, height = 1500
)


# guardar result_table data original
write.csv(result_table, args[3])
write.csv(
  result_table,
  "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/BRCAness/expHRD/output/GSE229904/result_table_original_calib_OV.csv",
  row.names = TRUE
)
View(result_table)





#######################################################
# ======= ANALISIS CON DATA_X5 =======================
#######################################################

param_qu_x5      <- ssgseaParam(data_x5, gene_set, normalize = FALSE)
ssGSEA.qu_x5     <- gsva(param_qu_x5, verbose = FALSE)
ssGSEA.qu_x5[3,] <- ssGSEA.qu_x5[1,] - ssGSEA.qu_x5[2,]

dim(ssGSEA.qu_x5)
rownames(ssGSEA.qu_x5)
print(ssGSEA.qu_x5)

# result table data_x5
result_table_x5 <- cal_HRD(ssGSEA.qu_x5[3,], model)
temp_result_x5  <- data.frame(result_table_x5$expHRD)
colnames(temp_result_x5) <- c('expHRD')

# interval data_x5
interval_x5 <- predict(model, newdata=temp_result_x5, interval=args[5], level=as.numeric(args[6]))
rownames(interval_x5) <- rownames(result_table_x5)
interval_x5 <- cbind(interval_x5, temp_result_x5)

# plot data_x5
p_x5 <- ggplot(new_df, aes(x=expHRD, y=HRD)) +
  stat_smooth(method = lm, formula = y~x, color='gray') +
  theme_bw() +
  stat_cor(label.x=0) +
  geom_point(data=result_table_x5, aes(x=expHRD, y=p_HRD), color='red') +
  geom_line(data=interval_x5, aes(x=expHRD, y=lwr), col='blue', linetype="dashed") +
  geom_line(data=interval_x5, aes(x=expHRD, y=upr), col='blue', linetype="dashed") +
  ggtitle("data x5") +
  ylim(-20, 120)

ggsave(
  "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/BRCAness/expHRD/output/GSE229904/expHRD_plot_x5_calib_OV.png",
  plot = p_x5, device = "png", units = "px", width = 1500, height = 1500
)

# guardar result_table data_x5
write.csv(
  result_table_x5,
  "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/BRCAness/expHRD/output/GSE229904/result_table_x5_calib_OV.csv",
  row.names = TRUE
)
View(result_table_x5)


#######################################################
# ======= COMPARACION ORIGINAL vs X5 =================
#######################################################

cat("=== Correlacion p_HRD original vs x5 ===\n")
cat("PCC:", cor(result_table$p_HRD, result_table_x5$p_HRD), "\n")

# grafico de comparacion
plot(result_table$p_HRD, result_table_x5$p_HRD,
     xlab = "p_HRD data original",
     ylab = "p_HRD data x5",
     main = "Impacto multiplicacion x5 sobre p_HRD")
abline(0, 1, col = "red", lty = 2)  # linea identidad

# tabla comparativa
comparacion <- data.frame(
  paciente       = rownames(result_table),
  expHRD_orig    = result_table$expHRD,
  p_HRD_orig     = result_table$p_HRD,
  expHRD_x5      = result_table_x5$expHRD,
  p_HRD_x5       = result_table_x5$p_HRD,
  diferencia_pHRD = result_table_x5$p_HRD - result_table$p_HRD
)

write.csv(
  comparacion,
  "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/BRCAness/expHRD/output/GSE229904/comparacion_original_vs_x5_calib_OV.csv",
  row.names = FALSE
)
View(comparacion)


#PROBLEMA: EN BASE_TABLE LA PROB DA 0.3276 con muchos otuliers. El paper dice que es de 0.6552


# Chequear los expHRD que genera tu version de GSVA sobre back_data
cat("expHRD back_data con tu GSVA 2.0.7:\n")
print(summary(ssGSEA[3,]))

# Si los valores son muy distintos a 428-1612, confirmas que es la version



#Esa versión vieja no usa predict() con intervalo — construye el intervalo manualmente combinando los extremos de los intervalos de confianza de los coeficientes β₀ y β₁. Eso genera un intervalo de ancho diferente a ambos confidence y prediction.
cal_HRD_vieja <- function(expHRD, model){
  low_HRD  <- confint(model)[1] + expHRD * confint(model)[4]
  HRD      <- model$coefficients[1] + expHRD * model$coefficients[2]
  high_HRD <- confint(model)[3] + expHRD * confint(model)[2]
  
  df <- data.frame(expHRD, low_HRD, HRD, high_HRD)
  colnames(df) <- c('expHRD', 'LOWER_HRD', 'p_HRD', 'HIGHER_HRD')
  
  for (x in seq(1, length(rownames(df)))) {
    if (df[x,4] < df[x,2]) {
      temp     <- df[x,2]
      df[x,2]  <- df[x,4]
      df[x,4]  <- temp
    }
  }
  return(df)
}

# Validar con la version vieja
validation_vieja <- cbind(cal_HRD_vieja(new_df['expHRD'], model), new_df['HRD'])
base_table_vieja <- probability(validation_vieja)
cat("prob con cal_HRD vieja:", unique(base_table_vieja[,7]), "\n")





# Ver si los nombres coinciden en orden
rownames_ssGSEA <- colnames(back_data)  # pacientes del RNA-seq
rownames_hrd    <- rownames(hrd_score)  # pacientes del scarHRD

# Comparar
cat("¿Mismo orden?\n")
print(all(rownames_ssGSEA == rownames_hrd))

