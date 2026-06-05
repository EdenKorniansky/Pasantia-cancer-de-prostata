###Parte1: Manejo de datos----
## Cargar un paquete 
library(ggplot2)
## Para instalar un paquete si no lo tenemos
install.packages("tidyverse")
library(tidyverse) #Despues hay que cargarlo!

## Manejo básico de datos

#Crear una variable
frase<-'"Hola Mundo!"'

#Pregunta1: ¿Qué tipo de variable es "frase"?
class(frase)

#Pregunta 2: Antes de correr estas líneas intente determinar qué tipo de 
#varible resultará
class(2==1) #FALSE, lógico 
class(FALSE) #lógico
class("FALSE") #cadena

#No todo es lo que parece!
#FALSE es un booleano, "FALSE" es un string
#2 es un entero (el VALOR 2), pero "2" es un string (el CARACTER 2)

#Imprimir una variable por consola
print("Hola Mundo!")
print(frase)

#Asignacion de variables y reutilizacion
numero_par<-2
perro<-"Hachiko"
raza<-"Siberiano"

#paste permite concatenar objetos en un texto
paste(perro,"es un",raza)
paste(perro,"es un",raza,"con",numero_par,"orejas")

## Creación de vectores y tablas
numeros_pares<-c(2,4,6,8,12)
numeros_pares*2

#Para acceder a los números usamos [ ]

#Pregunta3: ¿Qué número dará la siguiente línea? ¿De qué clase es el output?
numeros_pares[2] #4
class(numeros_pares[2]) #numérico

#Creamos un vector combinado
numeros_y_dias<-c(1,"Martes",5,8,"Jueves")

#Pregunta4: ¿Qué tamaño tiene el vector?
length(numeros_y_dias) #5

#Pregunta5: ¿Qué resultado darán las siguientes líneas? 
#¿De qué clases serán los output? ¿Por qué?
numeros_y_dias[2] #Martes
class(numeros_y_dias[2]) #character
numeros_y_dias[4] #"8"
class(numeros_y_dias[4]) #character
#Cuando queremos combinar enteros y strings en un vector, R automaticamente 
#pasa todo a string

#En realidad, el 1 está mal anotado, querían poner "Lunes", ¿cómo haríamos?
numeros_y_dias[1]
numeros_y_dias[1]<-"Lunes"
numeros_y_dias[1]

#Para los dataframe debemos especificar cada nombres de columna con sus datos 
#correspondientes
df1<-data.frame(x=c(1,2),y=c(3,4))
df2<-data.frame(x=c(1,"Martes"),y=c(5,8))

#Pregunta6: ¿Qué clases de datos guarda cada columna de cada dataframe?
class(df1[,1])
class(df1[,2])
#Ambas columnas son numéricas
class(df2$x)
class(df2$y)
#La columna 2 (con nombre y) es numérica pero la 1 (x) es texto ya que combina 
#una cadena y un número

##Creemos una nueva matriz
juegos_olimpicos<-data.frame(row.names=c("D1","D2","D3","D4","D5"),
                             Disciplina=c("Futbol","Rugby","Pesas","Natación","Garrocha"),
                             Deportistas=c(500,200,120,80,50),
                             Medallas=c(3,3,15,18,9)
                             )

#Con head y tail podemos ver el principio y el final de la matri<
head(juegos_olimpicos,n = 2)
tail(juegos_olimpicos,n = 2)

#Pregunta7: ¿Qué tamaño tiene la matriz? --> Responda de 2 maneras distintas
dim(juegos_olimpicos)
ncol(juegos_olimpicos)
nrow(juegos_olimpicos)

#Pregunta8: ¿Qué variables presenta la tabla? ¿Qué "entries" presenta la tabla?
colnames(juegos_olimpicos)
rownames(juegos_olimpicos)

#Pregunta9: De repente, una selección de fútbol se baja de los JJOO, 
#elimine 22 jugadores
juegos_olimpicos[1,2]<-500-22
juegos_olimpicos[juegos_olimpicos$Disciplina=="Futbol","Deportistas"]<-500-22
juegos_olimpicos[1,2]<-juegos_olimpicos[1,2]-22

#Pregunta10: Llegaron datos de nuevas disciplinas! Judo con 27 deportistas 
#y 9 medallas, y Tenis con 40 deportistas y 3 medallas
nuevas_disciplinas<-data.frame(row.names=c("D6","D7"),
                               Disciplina=c("Judo","Tenis"),
                               Deportistas=c(27,40),
                               Medallas=c(9,3)
                               )
juegos_olimpicos<-rbind(juegos_olimpicos,nuevas_disciplinas)
juegos_olimpicos

#Pregunta11: Y pasados 2 días de competencia, el Rugby termina y 
#hay que eliminarlo de la tabla
which(juegos_olimpicos$Disciplina=="Rugby")

juegos_olimpicos[-c(2),]
juegos_olimpicos[-which(juegos_olimpicos$Disciplina=="Rugby"),]

juegos_olimpicos[!juegos_olimpicos$Disciplina=="Rugby",]

#Pregunta12: ¿Cuántas medallas da cada discipñina? Utilice un ciclo
for(dis in juegos_olimpicos$Disciplina){
  medallas<-juegos_olimpicos[juegos_olimpicos$Disciplina==dis,"Medallas"]
  print(paste("La disciplina",dis,"da",medallas,"medallas."))
}
#Pregunta13: ¿Cuántos deportistas hay en total?
cant_deportistas_total<-0
for(dis in juegos_olimpicos$Disciplina){
  cant_dep<-juegos_olimpicos[juegos_olimpicos$Disciplina==dis,"Deportistas"]
  cant_deportistas_total<-cant_deportistas_total+cant_dep
}
print(paste("Hay",cant_deportistas_total,"en total."))

print(paste("Hay",sum(juegos_olimpicos$Deportistas),"en total."))

#Pregunta14: ¿Qué disciplinas tienen más de 100 deportistas y cuáles no?
for(dis in juegos_olimpicos$Disciplina){
  if(juegos_olimpicos[juegos_olimpicos$Disciplina==dis,"Deportistas"]>100){
    print(paste("La disciplina",dis,"tiene más de 100 deportistas."))   
  } else {
    print(paste("La disciplina",dis,"no tiene más de 100 deportistas."))
  }
}

#Pregunta15: Sumar esta info a la tabla
juegos_olimpicos$Mas_de_cien<-ifelse(juegos_olimpicos$Deportistas>100,"Mas de 100","Menos de 100")
juegos_olimpicos

#Pregunta16: Agregar una columna que tenga el ratio de medallas por deportista
juegos_olimpicos$Ratio_medalla_deportista<-juegos_olimpicos$Medallas/juegos_olimpicos$Deportistas
juegos_olimpicos

#Guardemos la tabla que armamos
write.csv(x = juegos_olimpicos,file = "juegos_olimpicos.csv")
writexl::write_xlsx(x = juegos_olimpicos,path = "juegos_olimpicos.xlsx")

## BONUS TRACK
#Probar las funciones y estrategias de arriba en la tabla "mtcars"
mtcars #mtcars es un dataset de juguete "toy dataset" que viene pre-instalado

###Parte2: Análisis Exploratorio y Visualización de Datos----
juegos_olimpicos

## Exploremos los estadísticos de la tabla
#Podemos utilizar mean(), median(), y sd() para estudiar la media, la mediana y el
#desvío estándar de una variable de manera individual. 
mean()
median()
sd()

#Pregunta1: ¿Cuántos deportistas hay en promedio?
mean(juegos_olimpicos$Deportistas)

#Prgunta2: ¿Cuántas medallas dan en promedio las disciplinas que tienen más
#de 100 deportistas? ¿Y las de menos de 100?
mean(juegos_olimpicos[juegos_olimpicos$Mas_de_cien=="Mas de 100","Medallas"])
mean(juegos_olimpicos[juegos_olimpicos$Mas_de_cien=="Mas de 100",]$Medallas )

mean(juegos_olimpicos[juegos_olimpicos$Mas_de_cien=="Menos de 100","Medallas"])
mean(juegos_olimpicos[juegos_olimpicos$Mas_de_cien=="Menos de 100",]$Medallas )

#Summary hace un análisis estadístico descriptivo rápidamente de todas las variables de 
#una tabla. Si la variable es numérica muestra mínimo, máximo, mediana, 1er y 3er 
#cuartiles, media y NAs; si la variable es categórica, muestra la cantidad de
#observaciones para cada nivel.
summary(juegos_olimpicos$Deportistas)

#Se pueden ver las frecuencias absolutas de variables categoricas usando table()
table(juegos_olimpicos$Mas_de_cien)

#Se pueden ver las frecuencias relativas de variables catgoricas usando prop.table()
#relativazadas por fila (1) o por columnas (2)
prop.table(x = table(juegos_olimpicos$Mas_de_cien))

#Pregunta3: ¿Hay diferencias entre la media de medallas entre disciplinas 
#de mas o menos de 100 deportistas?
medallas_mas_de_cien<-juegos_olimpicos[which(juegos_olimpicos$Mas_de_cien=="Mas de 100"),"Medallas"]
medallas_menos_de_cien<-juegos_olimpicos[which(juegos_olimpicos$Mas_de_cien=="Menos de 100"),"Medallas"]
t.test(x = medallas_mas_de_cien,y=medallas_menos_de_cien) #No

#Correlaciones
cor(x = juegos_olimpicos$Deportistas,juegos_olimpicos$Medallas) #Calculo correlación

## Algunos gráficos básicos

#Histogramas

#Pregunta4: ¿Qué expresan estos gráficos?
hist(juegos_olimpicos$Deportistas) #Frecuencias disciplinas con X cantidad de deportistas  
hist(juegos_olimpicos$Medallas) #Frecuencias disciplinas con X cantidad de medallas  

#Gráficos de barra
barplot(juegos_olimpicos$Medallas,names.arg = juegos_olimpicos$Disciplina) #Cantidad de medallas por disciplina
barplot(juegos_olimpicos$Deportistas,names.arg = juegos_olimpicos$Disciplina) #Cantidad de deportistas por disciplina
barplot(table(juegos_olimpicos$Mas_de_cien)) #Cantidad de disciplinas con más o menos de 100 deportistas

#Gráficos de caja
boxplot(Deportistas ~ Mas_de_cien,juegos_olimpicos) #Distribucion de la cantidad de deportistas por disciplina con mas o menos de 100 deportistas
boxplot(Medallas ~ Mas_de_cien,juegos_olimpicos) #Distribucion de la cantidad de medallas por disciplina con mas o menos de 100 deportistas
boxplot(Ratio_medalla_deportista ~ Mas_de_cien,juegos_olimpicos) #Distribucion deñ ratio Medallas:Deportistas por disciplina con mas o menos de 100 deportistas

#Gráficos de torta
pie(table(juegos_olimpicos$Mas_de_cien))

#Correlaciones
plot(x = juegos_olimpicos$Deportistas,juegos_olimpicos$Medallas) #Dibujo scatterplot
abline(lm(Medallas~Deportistas,data = juegos_olimpicos)) #Calculo el modelo lineal (linear model, lm) y dibujo la línea

#Pregunta5: Intentar modificar los gráficos (colores, ejes, títulos,
#tal vez calcular alguna variable nueva y graficarla?)

###Parte3: Integración----
#Los invitamos a poner en práctica todo lo aprendido explorando
#uno de los datasets de Kaggle!










