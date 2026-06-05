View(datos)
class(datos)
length(datos)
ncol(datos)
nrow(datos)
head(datos,2)
tail(datos)
levels(datos)

#si quiero corregir un ID particular

datos[datos$ID == 'TCGA-J4-A67Q-01',4] <- 55

for(i in 32:39){
  boxplot(datos[,i] ~ datos$tipo_muestra, main=colnames(datos)[i])
}

table(datos$terapia_radiacion)

datos$edad_diagnostico > mean(datos$edad_diagnostico)
datos$edad.categorica<- ifelse(datos$edad_diagnostico >= mean(datos$edad_diagnostico),'mayor', 'menor')

tabla.pacientes.mayor.75 <- datos[datos$edad_diagnostico>=75,]
View(tabla.pacientes.mayor.75)

#cambios en la expresion genica
boxplot(datos$MX1_expresion ~ datos$tipo_muestra)


#hay relaciones entre la expresion de 2 genes?
plot(datos$MX1_expresion ~ datos$MARCH10_expresion)
cor(datos$MX1_expresion, datos$MARCH10_expresion) 

t.test(datos$YWHAZ_expresion ~ datos$tipo_muestra)
