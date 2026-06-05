# cargar datos ####
# vamos a usar una dataset que estudia la poblacion de pinguinos que se usa de ejemplo para exploracion y visualización de datos
# podes leer mas al respecto aca:
# https://github.com/allisonhorst/palmerpenguins

install.packages("palmerpenguins")
library(palmerpenguins)
datos=penguins

###
# librerias ####
###

#si no tenes instraladas las librerias, tenes que instalarlas antes de cargarlas. la funcion install.packages la tenes que usar solo la primera vez (como cualqueir programa en tu computadora). La funcion library() la tene que usar cada vez que abris R

install.packages("tidyverse")
library(tidyverse)

install.packages("skimr")
library(skimr)

install.packages("gtsummary")
library(gtsummary)


# cheatsheets a mano
# https://www.rstudio.com/wp-content/uploads/2015/02/data-wrangling-cheatsheet.pdf
# https://nyu-cdsc.github.io/learningr/assets/data-transformation.pdf
# https://diegokoz.github.io/intro_ds/fuentes/ggplot2-cheatsheet-2.1-Spanish.pdf

###
# resumen de lo datos ####
###

# distintas estrategias de resumir los datos

# 1
str(datos)

# 2
skim(datos)

# 3
datos %>% 
  group_by(species) %>% 
  summarize(across(where(is.numeric), mean, na.rm = TRUE))

# 4
glimpse(datos)


# hacer resumenes lindos

# Hacer un resumen del dataset usando tbl_summary
summary_table <- datos %>%
  tbl_summary(
    by = species, # Agrupar el resumen por la variable 'species'
    missing = "no" # No incluir los datos faltantes en el resumen
  )

# Mostrar el resumen
summary_table

# intenta hacer una tabla resumen pero con la isla en las columnas
## COMPLETAR ##



# manipular los datos ####
datos %>% 
  filter(sex=="male") 

datos %>% 
  select(island, bill_length_mm) 

datos %>% 
  arrange(desc(bill_length_mm))

datos %>% 
  rename(isla=island) # nuevo nombre = viejo.nombre

# exite algun truco para quedarte solo con las columnas que tienen informacion de los largos en milimetros? (vale googler o preguntarle a chatGPT)
## completar ##

# crear un nuevo dataset que tenga solo las observaciones de 2008, que no contenga a los de la isla Dream, y que este ornado por la masa
## completar ##


# crear nuevas columnas
datos %>% mutate()




# intro a los graficos con GGPLOT ####

ggplot(datos, aes(x=island, y=bill_length_mm)) +
  geom_violin()

ggplot(datos, aes(x=species, y=bill_length_mm, color=sex)) +
  geom_jitter()




# graficar un boxplot de masa por sexo del pinguino 




# graficar la correlacion entre bill_length y bill_depth 



# cual es la distribucion de especies segun la isla??


# graficos mas completos ####

# asociación entre el largo de la aleta y la masa  del pinguino

grafico1 <- ggplot(data = datos, 
                   aes(x = flipper_length_mm,
                       y = body_mass_g)) +
  geom_point(aes(color = species, 
                 shape = species),
             size = 3,
             alpha = 0.8) +
  scale_color_manual(values = c("darkorange","purple","cyan4")) +
  labs(title = "Gráfico 1",
       subtitle = "Flipper length and body mass for Adelie, Chinstrap and Gentoo Penguins",
       x = "Flipper length (mm)",
       y = "Body mass (g)",
       color = "Penguin species",
       shape = "Penguin species") +
  theme(legend.position = c(0.2, 0.7),
        plot.title.position = "plot",
        plot.caption = element_text(hjust = 0, face= "italic"),
        plot.caption.position = "plot")

grafico1

ggsave( plot = grafico1, filename = "grafico.aletas.png", device = "png", path = "figuras")




