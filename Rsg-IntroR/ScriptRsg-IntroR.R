datos <- read.csv2("C:/Users/edenk/OneDrive/Escritorio/Pasantía Cáncer de Próstata/GSE89223/GSE89223_eden.csv")
View(datos)
class(datos)
length(datos)
ncol(datos)
nrow(datos)
head(datos,2)
tail(datos)
levels(datos)# ??


#correccion de datos que me piden
#supongamos que la edad del paciente CP2 en realidad es 57
datos[datos$title == "CP2",6] # aca corroboro que la edad esta mal puesta y es 55
datos[datos$title == "CP2","age_at_operation"]

datos[datos$title == "CP2",6] <- 57 # modificacion hecha
datos[datos$title == "CP2",6]

datos$title
dim(datos)


table(datos$age_at_operation) #tabla a parte que muestra la edad
datos.age <- table(datos$age_at_operation) # la asigno a una variable
View(datos.age) #creo una tabla
datos.age # o la veo por consola

prop.table(datos.age) # saca porcentaje de cada edad
round(prop.table(datos.age), digits = 2) # redondea a 2 digitos

#aquellos que tengan edad mayor al promedio = TRUE, sino FALSE
datos$age_at_operation> mean(datos$age_at_operation) 

datos.age.average = mean(datos$age_at_operation) #IMP! Si asigno una variable uso =
#Creo una nueva columna del promedio de edad, si se cumple el if fila = mayor, sino(else) fila = menor
datos$age_average <- ifelse(datos$age_at_operation >= datos.age.average, 'mayor','menor')


#Si me quiero quedar con los pacientes mayor a 75
datos[datos$age_at_operation >=60,]
tabla.pacientes.mas.60 <- datos[datos$age_at_operation >=60,]  #lo guardo en una tabla nueva



boxplot(datos$tissue ~ datos$psa_level_.ng.ml.) # Me tira error, boxplots are typically used when the independent variable is categorical.
datos$psa_level_.ng.ml.= as.numeric(datos$psa_level_.ng.ml.)  # lo hago int porque en la tabla estaba como string
summary(datos$psa_level_.ng.ml.)
datos$psa_category

plot(table(datos$psa_category))
boxplot(table(datos$psa_category)) #volver a ver este y abajo
boxplot(table(datos$psa_category), datos$age_at_operation) 
barplot(table(datos$psa_category))

#####################################################################################
# Categorizing PSA levels into bins
datos$psa_category <- cut(datos$psa_level_.ng.ml., 
                          breaks = c(-Inf, 4, 10, Inf),  # Adjust the breakpoints based on your data
                          labels = c("Low", "Intermediate", "High"))

# Creating the boxplot with PSA categories
boxplot(datos$tissue ~ datos$psa_category, 
        main = "Tissue vs PSA Levels", 
        xlab = "PSA Level Categories", 
        ylab = "Tissue",
        col = "lightblue")

####################################################################################

frec_edad <- table(datos$age_at_operation)
barplot(frec_edad,main = "Distribución de Edad de los Pacientes",
        xlab = "Edad",
        ylab = "Frecuencia",
        col = "lightblue")


#Hay correlacion entre la edad y el nivel de psa?

plot(datos$age_at_operation, datos$psa_category)
cor(datos$age_at_operation, as.numeric(datos$psa_category))#indice de correlacion MUY BAJO.
