datos <- read.csv2("C:/Users/edenk/OneDrive/Escritorio/Pasantía Cáncer de Próstata/GSE89223/GSE89223_eden.csv")
View(datos)
library(tidyverse)
library(dplyr)
library(ggplot2)

datos$psa_level_.ng.ml.<- as.numeric(datos$psa_level_.ng.ml.)

#promedio de edad
prom_edad <- mean(datos$age_at_operation)
round(prom_edad)

#mediana de edad
mediana_edad <- median(datos$age_at_operation)
mediana_edad

#promedio psa
prom_psa <- mean(datos$psa_level_.ng.ml., na.rm= TRUE)
round(prom_psa)

#cantidad de pacientes con bph y pca
table(datos$diagnosis)

#cantidad de pacientes con bph y pca en relacion a la edad
table(datos$diagnosis, datos$age_at_operation)

#cuantos pacientes de cada edad tienen gleason primario/secundario de cada tipo
table(datos$primary_gleason_score, datos$age_at_operation)
table(datos$secondary_gleason_score, datos$age_at_operation)

#cuantos pacientes con bph y pca tienen cada tipo de tejido
table(datos$diagnosis, datos$tissue)
table(datos$diagnosis, datos$tissue, useNA = "always")

table(datos$primary_gleason_score, useNA = "always")

#que cantidad de pacientes con cancer de prostata tiene mas de el promedio de edad?
pacientes_con_cancer_mayores_edad_promedio = datos %>%
  filter(diagnosis == "prostate cancer", age_at_operation >= prom_edad)

cantidad_pacientes_mayores <- nrow(pacientes_con_cancer_mayores_edad_promedio)

cantidad_pacientes_mayores

#niveles de psa a partir del diagnostico
table(datos$diagnosis, datos$psa_level_.ng.ml.)

#que porcentaje tuvo una intervencion prostatica?
cantidad_yes <- sum(datos$extraprostatic_invasion =="yes")
cantidad_no <- sum(datos$extraprostatic_invasion =="no")

cantidad_total <- cantidad_yes + cantidad_no

porcentaje_yes <- (cantidad_yes / cantidad_total) * 100
porcentaje_no <- (cantidad_no / cantidad_total) * 100

print(paste0(round(porcentaje_no), '%'))
print(paste0(round(porcentaje_yes), '%'))

#otra forma usando dyplr()
porcentajes <- datos %>%
  group_by(extraprostatic_invasion) %>% 
  summarise(cantidad = n()) %>%
  mutate(porcentaje = (cantidad / sum(cantidad)) * 100)

print(porcentajes)

#otra forma

porcentajes <- datos %>%
  group_by(extraprostatic_invasion) %>% 
  summarise(porcentaje = (n() / nrow(datos)) * 100)  # Calcula el porcentaje directamente

print(porcentajes)

#los que tienen extra prostatic invasion, tienen mayor PSA? (boxplot)

ggplot(datos, aes(x = extraprostatic_invasion, y = psa_level_.ng.ml., fill = extraprostatic_invasion)) +
  geom_boxplot() +
  labs(x = "Invasión Extraprostática", y = "Nivel de PSA (ng/ml)", title = "Distribución del Nivel de PSA según Invasión Extraprostática") +
  scale_fill_manual(values = c("yes" = "green", "no" = "red")) + # Colores personalizados
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, size = 16)) # Centra el título y ajusta el tamaño

boxplot(datos$psa_level_.ng.ml.~ datos$extraprostatic_invasion,
        col = c("red", "green"), # Colores personalizados
        xlab = "Invasión Extraprostática", 
        ylab = "Nivel de PSA (ng/ml)", 
        main = "Distribución del Nivel de PSA según Invasión Extraprostática")

#hay una asosiacion entre el primary pattern y el PSA? (jitter plot)

datos$primary_gleason_score<-factor(datos$primary_gleason_score) #uso factor para separar por grupos

ggplot(datos, aes(x=primary_gleason_score, y=psa_level_.ng.ml.))+
         geom_jitter(width = 0.1) # si es que tengo puntos superpuestos, este tipo de grafico los corre a un costado para que se visualice todo.

ggplot(datos, aes(x=primary_gleason_score, y=psa_level_.ng.ml.))+
  geom_point() # en este grafico aunque si tengo puntos superpuestos no los puedo diferenciar

plot(jitter(datos$primary_gleason_score), jitter(datos$psa_level_.ng.ml.), #no es del todo correcto, con ggplot es mas sencillo
     xlab = "PSA Level (ng/ml)", ylab = "Primary Gleason Score", 
     main = "Dispersion entre Gleason Score y PSA con jitter", 
     pch = 19, col = "blue")

cor(datos$psa_level_.ng.ml., datos$primary_gleason_score, use = "complete.obs")

#hay una asociacion entre PSA y edad? (punteado, dotplot)

plot(datos$psa_level_.ng.ml., datos$age_at_operation,
     xlab = "Nivel de PSA (ng/ml)", 
     ylab = "Edad en el momento de la operación", 
     main = "Asociación entre niveles de PSA y edad",
     pch = 19, col = "blue")

cor(datos$age_at_operation, datos$psa_level_.ng.ml., use = "complete.obs")
