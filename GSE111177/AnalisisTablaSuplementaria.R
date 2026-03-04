supplem_table <- read_excel("Data/cancers-357908-suppl.-proof-/SupplementaryTables.Cancers.final.xlsx")
View(supplem_table)

#paso a nombre de columna la primera fila de cada columna. (estaba desfazado)
colnames(supplem_table) <- supplem_table[1,]
supplem_table <- supplem_table[-1,]

saveRDS(supplem_table, file = "Data/GSE111177_tabla_suplementaria_prechat.RDS")
write.csv(supplem_table, "Data/GSE111177_supplem_table_prechat.csv", row.names = FALSE)

#a partir de la cuarta columna (race) se cumple el mismo patron:
#1 fila se explica el significado de cada valor que puede tomar la fila.
#chatgpt me va a cambiar automaticamente cada valor NA que corresponda
#Tambien va a descartar las columnas que tienen redundancia en las filas


#TABLA QUE ME DEVUELVE CHAT CON NAs--> GSE111177_supplem_table_clean_v3_GLOBAL.csv
supplem_table_clean <- read.csv("Data/GSE111177_supplem_table_clean_v3_GLOBAL.csv", 
               na.strings = c("", "NA"))

saveRDS(supplem_table_clean, file = "Data/GSE111177_tabla_suplementaria_postchat.RDS")

head(supplem_table_clean)


#Chat crea una nueva tabla que tenga el mismo formato paciente-muestra que la tabla feno

#TABLA QUE DEVUELVE CHAT EN FORMATO PACIENTE-MUESTRA --> GSE111177_supplem_table_patient_sample.csv --> RENOMBRO --> GSE111177_tabla_suplementaria_paciente_muestra.RDS
supplem_table_patient_sample <- read.csv("C:/Users/edenk/OneDrive/Pasantía Cáncer de Próstata/GSE111177/Data/GSE111177_supplem_table_patient_sample.csv")
View(supplem_table_patient_sample)

saveRDS(supplem_table_clean, file = "Data/GSE111177_tabla_suplementaria_paciente_muestra.RDS")



