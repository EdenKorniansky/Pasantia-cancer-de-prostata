setwd("C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE89223")

tabla <- read.delim("C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE89223/IDdeGenes.gz")
View(tabla)

genes <- c(367, 1397)


#aquellos genes de la tabla que se encuentren en el array genes, se guarda el indice del array
indices <- which(tabla$GeneID %in% genes)

#uso los indices para crear la tabla nueva
nueva_tabla<-tabla[indices,]
View(nueva_tabla)

#cambio los numeros de ID de los genes por sus nombres en la tabla nueva
nueva_tabla[1,1] <- "CRISP2"
nueva_tabla[2,1] <- "AR"
#Como haria si lo quiero hacer en la tabla original?
tabla[tabla$GeneID==1397,2]

#cambio el nombre de las columnas de los extremos por los nombres de los genes
row.names(nueva_tabla) <- nueva_tabla$GeneID
nueva_tabla = nueva_tabla[-1]
t(nueva_tabla)
nueva_tabla_translocada <- t(nueva_tabla)
View(nueva_tabla_translocada)
write.csv(nueva_tabla_translocada, "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE89223/nueva_tabla_translocada.csv", row.names = TRUE)
saveRDS(nueva_tabla_translocada, "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE89223/nueva_tabla_translocada.rds")


#Pongo paciente 1,2,3,4.. a cada fila
#No quiero que la tabla quede guardada de esta manera es solo practica
#filas<-nrow(nueva_tabla_translocada)
#for(i in 1:filas){
#  row.names(nueva_tabla_translocada)[i] <- paste("paciente",i,sep =" ")
#}

#asigno variable a la tabla clinica
tabla_clinica <- read.csv2("C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE89223/GSE89223_eden.csv")
View(tabla_clinica)
tabla_clinica$psa_level_.ng.ml.<- as.numeric(tabla_clinica$psa_level_.ng.ml.)
rownames(tabla_clinica) <- tabla_clinica$geo_accession
saveRDS(tabla_clinica, "C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE89223/GSE89223_Feno_Limpio.RDS")

#unifico la clinica con la molecular usando merge, uso geo_accession como referencia de donde arranca la columna que contiene a los pacientes
tabla_unificada <- merge.data.frame(tabla_clinica,nueva_tabla_translocada, by.x = "geo_accession", by.y = "row.names", all = TRUE)
View(tabla_unificada)

#guardo la tabla unificada en un archivo RDS
saveRDS(tabla_unificada,"C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE89223/tabla_unificada.rds")

#NO
#PREFERIBLE NO USAR R BASE PARA HACER GRAFICOS --> Lo dejo solo para ver
boxplot(tabla_unificada$AR ~ tabla_unificada$tissue,
        main = "Relación tejido y expresión de AR",
        xlab = "Tipo de Tejido",  # Etiqueta general del eje X
        ylab = "Expresión de AR",
        col = "indianred")

boxplot(tabla_unificada$CRISP2 ~ tabla_unificada$tissue,
        main = "Relación tejido y expresión de CRIP2",
        xlab = "Tipo de Tejido",  # Etiqueta general del eje X
        ylab = "Expresión de CRIP2",
        col = "blue")

plot(tabla_unificada$AR ~ tabla_unificada$psa_level_.ng.ml.,
     main = "Asociación entre los niveles de PSA y de AR",
     xlab = "Niveles de PSA",  # Etiqueta general del eje X
     ylab = "Expresión de AR",
     col = "indianred")

plot(tabla_unificada$CRISP2 ~ tabla_unificada$psa_level_.ng.ml.,
     main = "Asociación entre los niveles de PSA y de CRIP2",
     xlab = "Niveles de PSA",  # Etiqueta general del eje X
     ylab = "Expresión de CRIP2",
     col = "blue")




#SI
#usando libreria ggplot en vez de R base

library(ggplot2)

ggplot(tabla_unificada, aes(x = tissue, y = AR)) +
  geom_boxplot(fill = "indianred") +
  labs(title = "Relación tejido y expresión de AR",
       x = "Tipo de Tejido",
       y = "Expresión de AR") +
  theme_minimal()
ggsave("BoxplotTejidoAR.png", bg="white", height = 4, width = 6, units = "in")

ggplot(tabla_unificada, aes(x = tissue, y = CRISP2)) +
  geom_boxplot(fill = "blue") +
  labs(title = "Relación tejido y expresión de CRIP2",
       x = "Tipo de Tejido",
       y = "Expresión de CRIP2") +
  theme_minimal() 

ggsave("BoxplotTejidoCrip2.png", bg="white", height = 4, width = 6, units = "in")






# Calcular las correlaciones de la expresion de AR y CRIP2 en relacion a los niveles de PSA
correlacion_AR <- cor(tabla_unificada$psa_level_.ng.ml., tabla_unificada$AR, use = "complete.obs")
correlacion_CRISP2 <- cor(tabla_unificada$psa_level_.ng.ml., tabla_unificada$CRISP2, use = "complete.obs")

# Gráfico para AR
ggplot(tabla_unificada, aes(x = psa_level_.ng.ml., y = AR)) +
  geom_point(color = "indianred") +
  labs(title = "Relación PSA y expresión de AR",
       x = "Niveles de PSA",
       y = "Expresión de AR") +
  theme_minimal() +
  annotate("text", x = max(tabla_unificada$psa_level_.ng.ml., na.rm = TRUE), 
           y = max(tabla_unificada$AR, na.rm = TRUE), 
           label = paste("Correlación:", round(correlacion_AR, 2)),
           hjust = 1, vjust = 1)




ggsave("DotplotPSAAR.png", bg="white", height = 4, width = 6, units = "in")

# Gráfico para CRISP2
ggplot(tabla_unificada, aes(x = psa_level_.ng.ml., y = CRISP2)) +
  geom_point(color = 'blue') +
  labs(title = "Relación PSA y expresión de CRISP2",
       x = "Niveles de PSA",
       y = "Expresión de CRISP2") +
  theme_minimal() +
  annotate("text", x = max(tabla_unificada$psa_level_.ng.ml., na.rm = TRUE), 
           y = max(tabla_unificada$CRISP2, na.rm = TRUE), 
           label = paste("Correlación:", round(correlacion_CRISP2, 2)),
           hjust = 1, vjust = 1)

ggsave("DotplotPSACrisp2.png", bg="white", height = 4, width = 6, units = "in")





#Que tan significativos son los resultados del boxplot?
#quiero evaluar solo los tejidos que tienen valores, asi que saco los NA de la tabla:

tabla_unificada2 <- na.omit(tabla_unificada)
View(tabla_unificada2)

#otra forma seria:
library(dplyr)
library(ggpubr)
# Filtrar filas sin NA en las columnas AR y CRISP2
tabla_unificada2 <- tabla_unificada %>%
  filter(!is.na(AR), !is.na(CRISP2))
View(tabla_unificada2)

ggplot(tabla_unificada2, aes(x = tissue, y = AR)) +
  geom_boxplot(fill = "indianred") +
  labs(title = "Relación tejido y expresión de AR",
       x = "Tipo de Tejido",
       y = "Expresión de AR") +
  theme_minimal()+
  stat_compare_means()


ggsave("SignificativoAR.png", bg="white", height = 4, width = 6, units = "in")

ggplot(tabla_unificada2, aes(x = tissue, y = CRISP2)) +
  geom_boxplot(fill = "blue") +
  labs(title = "Relación tejido y expresión de CRIP2",
       x = "Tipo de Tejido",
       y = "Expresión de CRIP2") +
  theme_minimal()+
  stat_compare_means()

ggsave("SignificativoCrip2.png", bg="white", height = 4, width = 6, units = "in")


##########################################################################################

#una lista de todas las variables que tengan informacion relevante de info clinica
# primero me guardo las variables
variables <- colnames(tabla_clinica[3:10])
print(variables)

#luego las inserto en una lista
lista_variables <- as.list(variables)
print(lista_variables)


#grafico de barras apilado, que tenga en el eje x, si tienen o no tienen invasion extrasprostatica, y las barras estan apiladas por el grado de gleason) stacked bar chart


#OPCION 1:
#crea una NUEVA columna que suma los dos valores de gleason
tabla_clinica$gleason_score <- paste(tabla_clinica$primary_gleason_score, tabla_clinica$secondary_gleason_score, sep = "+")

# Paso 2: Crear el gráfico de barras apilado
ggplot(tabla_clinica, aes(x = extraprostatic_invasion, fill = gleason_score)) +
  geom_bar() +
  labs(
    title = "Distribución de Gleason Score según Invasión Extraprostatica",
    x = "Invasión Extraprostatica",
    y = "Número de Pacientes",
    fill = "Gleason Score"
  ) +
  theme_minimal()
ggsave("StackedBarGleasonInvasionExtrapros1.png", bg="white", height = 4, width = 6, units = "in")

#OPCION 1 CORREGIDA: CON PORCENTAJES Y GLEASON TOTAL

tabla_clinica$gleason_total <- tabla_clinica$primary_gleason_score + tabla_clinica$secondary_gleason_score


#Hace una nueva tabla que agrupa todos los pacientes que coinciden con estas caracteristicas. Ejemplo: no extraprostatic, 4 gleason, n = 5(cant pacientes) y luego hace el porcentaje en la columna prop.
tabla_prop <- tabla_clinica %>%
  count(extraprostatic_invasion, gleason_total) %>%
  group_by(extraprostatic_invasion) %>%
  mutate(prop = n / sum(n))

#Ya usa la tabla que cree para hacer el plot
#y = prop se usa como referencia del porcentaje de cada gleason
ggplot(tabla_prop, aes(x = extraprostatic_invasion, y = prop, fill = factor(gleason_total))) +
  geom_bar(stat = "identity") +
  labs(
    title = "Distribución Proporcional de Gleason Total según Invasión Extraprostatica",
    x = "Invasión Extraprostatica",
    y = "Porcentaje",
    fill = "Gleason Total"
  ) +
  scale_y_continuous(labels = scales::percent) +
  theme_minimal()
ggsave("StackedBarGleasonInvasionExtrapros1Corregida.png", bg="white", height = 4, width = 6, units = "in")




#OPCION 2:
library(tidyr)

#Transformar los datos al formato largo
#Usamos pivot_longer() para transformar las columnas primary_gleason_score y secondary_gleason_score en una única columna llamada gleason_score, con una columna adicional tipo_gleason que indica si es primario o secundario.
#MUY IMPORTANTE PARA DIVIDIR LAS BARRAS EN 2
data_largo <- tabla_clinica %>%
  pivot_longer(cols = c(primary_gleason_score, secondary_gleason_score),  #Esta función reorganiza la tabla:
    names_to = "tipo_gleason", 
    values_to = "Gleason_score"
  )

#Crear el gráfico de barras apilado
ggplot(data_largo, aes(x = extraprostatic_invasion, fill = tipo_gleason)) +
  geom_bar(position = "stack") + #STAK DETERMINA QUE SE APILA
  labs(
    title = "Distribución de Gleason Score según Invasión Extraprostatica",
    x = "Invasión Extraprostatica",
    y = "Número de Pacientes",
    fill = "Tipo de Gleason"
  ) +
  theme_minimal()
ggsave("StackedBarGleasonInvasionExtrapros2.png", bg="white", height = 4, width = 6, units = "in")


#Para ver si la expresion de los genes es estadisticamente significativa diferente entre los genes, usamos el paquete ggpubr. Probar hacer este mismo grafico, pero que con ggpubr te agregue la significancia estadistica. Menor a 0,5 es significativo.

library(ggpubr)


ggplot(tabla_unificada2, aes(x = tissue, y = CRISP2)) +
  geom_boxplot(fill = "blue") +
  labs(title = "Relación tejido y expresión de CRIP2",
       x = "Tipo de Tejido",
       y = "Expresión de CRIP2") +
  theme_minimal()+
  stat_compare_means(method = "t.test", 
                     label = "p.format")
ggsave("TtestTejidoExpresionCRIP2.png", bg="white", height = 4, width = 6, units = "in")


