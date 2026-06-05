setwd("C:/Users/edenk/OneDrive/Escritorio/Pasantía Cáncer de Próstata/Rsg-IntroR")
# cargar los datos, copia acá abajo el codigo que aparece en la consola cuando cargas los datos asi queda el registro



# dimensiones de la tabla?
dim(datos)

# que hace dim()
# 2 formas de pedir ayuda
?dim
help("dim")

# nombres de las columnas?
colnames(datos)

# corregir el error
# para entender como funciona el subsetting
datos[datos$ID=="TCGA-J4-A67Q-01",] 
datos[datos$ID=="TCGA-J4-A67Q-01",3]
datos[datos$ID=="TCGA-J4-A67Q-01",4]
datos[datos$ID=="TCGA-J4-A67Q-01","edad_diagnostico"]

# cambio el valor
datos[datos$ID=="TCGA-J4-A67Q-01","edad_diagnostico"]=80



# cuantas columnas hay? proba usar la funcion ncol()
## COMPLETAR ##
ncol(datos)

# cuantas muestras de cada tipo tengo?
datos$tipo_muestra #no me sirve mucho esta vision
table(datos$tipo_muestra)

# cuantos pacientes hicieron tratamiento neoadjuvante
terapia.molecular=table(datos$terapia_molecular)
prop.table(terapia.molecular)
round(prop.table(terapia.molecular), digits = 2)

# intenta repetir lo mismo para terapia de radiación
## COMPLETAR ##
terapia.radiacion=table(datos$terapia_radiacion)
prop.table(terapia.radiacion)
round(prop.table(terapia.radiacion), digits = 2)

# nueva categoria
mediana.edad=median(datos$edad_diagnostico)
# cuales son mayores que la mediana?
datos$edad_diagnostico>=mediana.edad
datos$edad.categoria=ifelse(datos$edad_diagnostico>=mediana.edad, "alta", "baja")

datos$edad.categoria

#vamos a convertirlo en factor
datos$edad.categoria=factor(datos$edad.categoria,levels = c("baja", "alta"))
datos$edad.categoria=factor(datos$edad.categoria)

table(datos$edad.categoria)

# edad de los pacientes?
datos$edad_diagnostico # mucho no sirve
table(datos$edad_diagnostico) # ayuda un poco pero no tanto
summary(datos$edad_diagnostico)
hist(datos$edad_diagnostico)
boxplot(datos$edad_diagnostico)

# y si solo quisiera ver el maximo? proba ver el maximo con la funcion max()
## COMPLETAR ##
max(datos$edad_diagnostico)


# intentá hacer lo mismo con el peso inicial de los pacientes
mean(datos$peso_inicial, na.rm = T)


# nueva tabla
nueva.tabla=datos[datos$edad_diagnostico>75,]

write.table(x = nueva.tabla, file = "tabla.mayores.75.txt", quote = F, sep = "\t", row.names = F, col.names = T)

#intenta hacer una nueva tabla, solo con las muestras que son de tejido normal
## COMPLETAR ##
nueva.tabla2 = datos[datos$muestra == "tejido normal",]

write.table(x = nueva.tabla2, file = "tabla.muestra.tejido.normal", quote = F, sep = "\t", row.names = F, col.names = T)



# expresion MX1
datos$MX1_expresion
summary(datos$MX1_expresion)

# promedio de expresion de los tumores
promedio.tumor=mean(datos$MX1_expresion[53:549]) 
# se te ocurre una fomra mejor de hacer esto?? te doy una ayuda, proba hacer datos$tipo_muestra=="tumor"
## COMPLETAR ##

con.tumor <- datos$tipo_muestra =="tumor"
mean(con.tumor)
sum(con.tumor)

promedio.gen.con.tumor= mean(datos$MX1_expresion[con.tumor])
promedio.gen.con.tumor

promedio.normal=mean(datos$MX1_expresion[1:52])

promedio.tumor
promedio.normal

boxplot(MX1_expresion ~ tipo_muestra, data = datos)

t.test(MX1_expresion ~ tipo_muestra, data = datos)
help("t.test")


# como podes cambiarle los colores a este grafico? proba google
## COMPLETAR ##

boxplot(MX1_expresion ~ tipo_muestra, data = datos, col = c("pink","red"))

# como podes cambiar los nombres de los ejes en este grafico. Intenta darle el codigo a char GPT, y decile que queres el mismo grafico, pero cambiar el nombre de los ejes. 
## COMPLETAR ##
boxplot(MX1_expresion ~ tipo_muestra, data = datos, col = c("pink", "red"),
        xlab = "Tipo de Muestra", ylab = "Expresión de MX1")

# dirias que las mutaciones en AR alteran la exresion de AR?
## COMPLETAR ##
datos$AR_alteraciones <- as.numeric(datos$AR_alteraciones)
datos$AR_expresion
cor(datos$AR_alteraciones, datos$AR_expresion)

# correlaciones
cor(datos$edad_diagnostico, datos$AR_expresion)
plot(datos$edad_diagnostico, datos$AR_expresion)


# hay correlacion entre la expresion de APOE e YWHAZ?
## COMPLETAR ##
cor(datos$APOE_expresion, datos$YWHAZ_expresion)
plot(datos$APOE_expresion, datos$YWHAZ_expresion)


# probando un loop
columnas.interes=c(32:39)
columnas.interes


for(i in 32:39){
  boxplot(datos[,i]~ datos$tipo_muestra)
}

# un poco mas avanzado
for(i in 32:39){
  boxplot(datos[,i]~ datos$tipo_muestra, main=colnames(datos)[i]) # que esta pasando aca?
}


# y si quisiera hacer los graficos de correlacion de todos los gs vs la edad? hace un loop para eso
## COMPLETAR ##
for(i in 32:39){
  boxplot(datos[,i]~ datos$edad_diagnostico, main=colnames(datos)[i]) # que esta pasando aca?
}


# informacion adicional!!!
# tablas cruzadas
table(datos$tipo_muestra,
      datos$metodo_diagnostico)
tabla=table(datos$tipo_muestra,
            datos$metodo_diagnostico)


prop.table(tabla) # que meustra esta tabla?

addmargins(tabla) # que meustra esta tabla?




