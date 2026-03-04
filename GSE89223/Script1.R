datos <- read.csv2("C:/Users/edenk/OneDrive/Escritorio/Pasantía Cáncer de Próstata/GSE89223/GSE89223_eden.csv")
View(datos)

mean(datos$age_at_operation) #promedio de edad

as.numeric(datos$psa_level_.ng.ml.) # convierto el string a int
datos$psa_level_.ng.ml.= as.numeric(datos$psa_level_.ng.ml.) 
datos$psa_level_.ng.ml.

#corroboro que aquellos que son numericos esten int y no string
datos$age_at_operation
datos$primary_gleason_score
datos$secondary_gleason_score 

#Sumo primary y secondary --> total
datos$gleason_total <- datos$primary_gleason_score + datos$secondary_gleason_score 

# Ver los primeros datos para verificar
head(datos, 2) # EL 2 INDICA CUANTAS FILAS QUIERO VER

#Cantidad de pacientes con cada grado de gleason
table(datos$gleason_total)

#Cuales son los diagnosticos que hay?
unique(datos$diagnosis)

#Armar una nueva tabla solamente con los que tienen diagnotico "prostate cancer"
prostate_cancer_patients <- datos[datos$diagnosis == "prostate cancer", ]

View(prostate_cancer_patients)

# Guardar la nueva tabla como un archivo CSV/ruta/donde
write.csv2(prostate_cancer_patients, "ProstateCancerPatients.csv", row.names = FALSE)


#nombre de las filas
rownames(datos)
# pongo el nombre de las filas en la columna title
rownames(datos) <- datos$title
View(datos)

#Cuales son los nombres de las columnas
colnames(datos)
#nombre de la columna 3
colnames(datos)[3]
colnames(datos[3])


datos[3,4]
datos[3,] # toda la fila 3
datos[,4] # toda la columna 4

#Quiero que la tercer columna se llame tissue type
colnames(datos)[3] <- "tissue_type"
datos["tissue",1] <- "tissue_type"
colnames(datos)

#existe una correlacion entre la edad de la operacion y los niveles de PSA?
plot(datos$age_at_operation, datos$psa_level_.ng.ml., 
     main = "Correlación",       # Título del gráfico
     xlab = "Edad de la operación",                  # Etiqueta del eje X
     ylab = "Niveles de PSA",                  # Etiqueta del eje Y
     pch = 19,                        # Tipo de puntos (19 es círculo sólido)
     col = "blue")                    # Color de los puntos
barplot(datos$age_at_operation, datos$psa_level_.ng.ml., 
        main = "Correlación",       # Título del gráfico
        xlab = "Edad de la operación",                  # Etiqueta del eje X
        ylab = "Niveles de PSA",                  # Etiqueta del eje Y
        pch = 19,                        # Tipo de puntos (19 es círculo sólido)
        col = "blue")
#cuál paciente CP2, me informaron que cargaron mal los datos, en realidad sus niveles de PSA con 11.5, reemplaza el dato incorrecto por el dato correcto
datos["CP2", "psa_level_.ng.ml."] <- 11.5


#comparar los niveles de psa entre los pacientes que tienen y no tienen extraprostatic extension
yes_extrapros <- datos[datos$extraprostatic_invasion == "yes","psa_level_.ng.ml."] # creo un vector de todos los psa que dieron si en extraprostatic extension
no_extrapros <- datos[datos$extraprostatic_invasion == "no","psa_level_.ng.ml."]

boxplot(no_extrapros, yes_extrapros,
        main = "comparacion",       # Título del gráfico
        xlab = c("No", "Si"),                  # Etiqueta del eje X
        ylab = "Niveles de PSA",                  # Etiqueta del eje Y
        col = "indianred")                    # Color de los puntos)


