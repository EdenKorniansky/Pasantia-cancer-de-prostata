datos <- read.delim("C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/IDdeGenes.gz")
View(datos)

#genes a analizar: NUSAP1   ALB    B4GALNT  ACAT1    JPT1     AZGP1    RACGAP1  MSMB 
nombres <- c("NUSAP1","ALB","B4GALNT","ACAT1","JPT1","AZGP1","RACGAP1","MSMB")
genes <- c(51203,213,2583,38,51155,563,29127,4477)

#aquellos genes de la tabla que se encuentren en el array genes, se guarda el indice del array
indices <- which(datos$GeneID %in% genes)

#uso los indices para crear la tabla nueva
nuevos_datos<-datos[indices,]
View(nuevos_datos)

#cambio los numeros de ID de los genes por sus nombres en la tabla nueva

for (i in 1:length(genes)) {
  nuevos_datos$GeneID[nuevos_datos$GeneID == genes[i]] <- nombres[i]
}

#cambio el nombre de las filas por los nombres de los genes y elimino la columna ID
row.names(nuevos_datos) <- nuevos_datos$GeneID
nuevos_datos = nuevos_datos[-1]
nuevos_datos <- t(nuevos_datos)
View(nuevos_datos)
write.csv(nuevos_datos, "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE89223/nuevos_genes_translocados.csv", row.names = TRUE)
saveRDS(nuevos_datos, "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE89223/nuevos_genes_translocados.rds")


tabla_clinica <- read.csv2("C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE89223/GSE89223_eden.csv")
View(tabla_clinica)
tabla_clinica$psa_level_.ng.ml.<- as.numeric(tabla_clinica$psa_level_.ng.ml.)

#Uno la tabla clinica con los nuevos genes translocados y saco los NA
tabla_unida <- na.omit(merge.data.frame(tabla_clinica,nuevos_datos, by.x = "geo_accession", by.y = "row.names", all = TRUE))
View(tabla_unida)


#creacion de graficos

#RELACION TEJIDO Y EXPRESION DE CADA GEN

library(ggpubr)
for (i in seq_along(nombres)) {
  gen <- nombres[i]  # Nombre del gen actual
  
  # Crear el gráfico0
  p <- ggplot(tabla_unida, aes_string(x = "tissue", y = gen)) +
    geom_boxplot(fill = "pink") +
    labs(
      title = paste("Relación tejido y expresión de", gen),
      x = "Tipo de Tejido",
      y = paste("Expresión de", gen)
    ) +
    theme_minimal() +
    stat_compare_means(method = "t.test", 
                       label = "p.format")
  
  # Guardar el gráfico
  nombre_archivo <- paste0("Boxplot_Tejido_", gen, ".png")
  ggsave(nombre_archivo, plot = p, bg = "white", height = 4, width = 6, units = "in")
}

#RELACION EXTRAPROSTATIC INVASION Y EXPRESION DE CADA GEN

for (i in seq_along(nombres)) {
  gen <- nombres[i]  # Nombre del gen actual
  
  # Crear el gráfico
  p <- ggplot(tabla_unida, aes_string(x = "extraprostatic_invasion", y = gen)) +
    geom_boxplot(aes(fill = extraprostatic_invasion)) +  # Mapeo del color
    scale_fill_manual(values = c("no" = "red", "yes" = "green")) +  # Definir colores
    labs(
      title = paste("Relación invasión extraprostática y expresión de", gen),
      x = "Invasión extraprostática",
      y = paste("Expresión de", gen)
    ) +
    theme_minimal() +
    stat_compare_means(method = "t.test", 
                       label = "p.format")
  
  # Guardar el gráfico
  nombre_archivo <- paste0("Boxplot_ExtraprostaticInv_", gen, ".png")
  ggsave(nombre_archivo, plot = p, bg = "white", height = 4, width = 6, units = "in")
}



# RELACIÓN ENTRE PSA Y EXPRESIÓN DE CADA GEN

for (i in seq_along(nombres)) {
  gen <- nombres[i]
  # Calcular la correlación entre el gen y los niveles de PSA
  correlacion <- cor(tabla_unida$psa_level_.ng.ml., tabla_unida[[gen]], use = "complete.obs")
  
  # Crear el gráfico de dispersión
  p <- ggplot(tabla_unida, aes(x = psa_level_.ng.ml., y = .data[[gen]])) +
    geom_point(color = "blue") +
    labs(
      title = paste("Relación PSA y expresión de", gen),
      x = "Niveles de PSA",
      y = paste("Expresión de", gen)
    ) +
    theme_minimal() +
    annotate("text", x = max(tabla_unida$psa_level_.ng.ml., na.rm = TRUE),
             y = max(tabla_unida[[gen]], na.rm = TRUE),
             label = paste("Correlación:", round(correlacion, 2)),
             hjust = 1, vjust = 1)
  
  # Guardar el gráfico
  nombre_archivo <- paste0("ScatterPlot_PSA_", gen, ".png")
  ggsave(nombre_archivo, plot = p, bg = "white", height = 4, width = 6, units = "in")
}



