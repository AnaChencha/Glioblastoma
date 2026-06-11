#ANÁLISIS BASE DE DATOS GLIOBLASTOMA
#Última actualización: 28/04/2025
#Elaborado por: Ana Elsa Huerta

#CARGAR LIBRERIAS y ARCHIVO ----

library(readxl)
library(tidyverse)
library(usethis)
library(devtools)
library(survival)
library(lubridate)
library(ggsurvfit)
library(gtsummary)
library(tidycmprsk)
library(survminer)
library(ggplot2)


summarystat<- function(x) {
  z1 <- mean(x, na.rm = TRUE)
  z2<- median(x, na.rm = TRUE)
  z3<- sd(x,na.rm = TRUE)
  z4 <- min(x, na.rm = TRUE)
  z5 <- max(x, na.rm = TRUE)
  
  return(c(mean=z1,median=z2,standard_dev=z3, min=z4, max=z5))
}


Glioblastoma <- read_xlsx("M:\\Glioblastoma\\Glioblastoma\\BdD 27.3.25 BUENA.xlsx", sheet = "Hoja3",
                          col_names = TRUE)


str(Glioblastoma)

#He quitado aquellos pacientes que no tienen sexo ni edad
Glioblastoma <- Glioblastoma %>%
  select(-nhc) %>%
  drop_na(sexo) %>% 
  drop_na(edad_dx)
Glioblastoma


##Recodificaciones------

###Sexo------
Glioblastoma$sexo <- recode(Glioblastoma$sexo,
                            "1" = "hombre", "2" = "mujer")

###Edad-----

Glioblastoma <- Glioblastoma  %>% mutate (edad_categoria =
                                            case_when(
                                              edad_dx < 70 ~ "1",
                                              edad_dx >= 70 ~ "2"),
                                          edad_categoria = factor(edad_categoria,
                                                                  labels = c("<70", ">=70"))
)


###ki-67------ 
#Proliferation index: more than 30 is considering as high

Glioblastoma <- Glioblastoma  %>% mutate (cat_ki_67 =
                                            case_when(
                                              ki_67_por <= 30 ~ "1",
                                              ki_67_por >30 ~ "2"),
                                          cat_ki_67 = factor(cat_ki_67,
                                                                  labels = c("<=30", ">30"))
)


###Anticomiciales

Glioblastoma$anticomiciales <- recode(Glioblastoma$anticomiciales,
                                               "0" = "no", "1" = "si")



###Crisis epiléptica al debut ----


Glioblastoma$Crisis_epilep_debut <- recode(Glioblastoma$Crisis_epilep_debut,
                                      "0" = "no", "1" = "si")


###Categorizar esquema tratamiento en 1a lína

Glioblastoma$Tto_esquema <- recode(Glioblastoma$Tto_ESQUEMA_linea1,
                                  "0" = "no tratado", "1" = "sTUPP",
                                  "2" = "PERRY", "3" = "TMZ mono", "4" = "RT-QT secu",
                                  "5" = "RT exclusiva", "6" = "fallecido antes", "7" = "Coombs"
                                  )



###Categorizar síntomas al debut

Glioblastoma$Sint_debut <- recode(Glioblastoma$Sint_debut,
                                           "1" = "hemiparesia", "2" = "hemiparesia+dis",
                                  "3" = "cefalea", "4" = "focalidad neuro", "5" = "afasia",
                                  "6" = "crisis", "7" = "inestabilidad", "8" = "hemianopsia", 
                                  "9" = "Alt comp", "10" = "vertigos", "11" = "desv comisural bucal",
                                  "12" = "diplopia", "13" = "disartria", "14" = "bradipsiquia",
                                  "15" = "det cognitivo", "16" = "disfagia motora", "17" = "alt visual",
                                  "18" = "confusion", 
                                  .default = "no especificado"
                                  )





###Antecedentes Patológicos------

##SNC si o no-----


Glioblastoma <- Glioblastoma  %>% mutate (AP_SNC =
                                            case_when(
                                              AP == 1 ~ "No SNC",
                                              AP == 2 ~ "No SNC",
                                              AP == 3 ~ "No SNC",
                                              AP == 4 ~ "No SNC",
                                              AP == 5 ~ "No SNC",
                                              AP == 6 ~ "No SNC",
                                              AP == 7 ~ "No SNC",
                                              AP == 8 ~ "SNC",
                                              AP == 9 ~ "No SNC", 
                                              AP == 10 ~ "No SNC",
                                              AP == 11 ~ "No SNC", 
                                              AP == 12 ~ "SNC",
                                              AP == 13 ~ "SNC",
                                              AP == 14 ~ "No SNC",
                                              AP == 15 ~ "No SNC",
                                              AP == 16 ~ "No SNC", 
                                              AP == 17 ~ "SNC", 
                                              TRUE ~ "no AP"),
                                          AP_SNC = factor(AP_SNC,
                                                          levels = c("SNC", "No SNC"))
)

Glioblastoma %>% 
  count(AP_SNC)

str(Glioblastoma)

View(Glioblastoma[c("AP", "AP_SNC", "AP_CV")])

##CV si o no-----

Glioblastoma <- Glioblastoma  %>% mutate (AP_CV =
                                            case_when(
                                              AP == 0 ~ "no AP",
                                              AP == 1 ~ "No CV",
                                              AP == 2 ~ "CV",
                                              AP == 3 ~ "No CV",
                                              AP == 4 ~ "No CV",
                                              AP == 5 ~ "No CV",
                                              AP == 6 ~ "CV",
                                              AP == 7 ~ "CV",
                                              AP == 8 ~ "CV",
                                              AP == 9 ~ "CV", 
                                              AP == 10 ~ "No CV",
                                              AP == 11 ~ "CV", 
                                              AP == 12 ~ "No CV",
                                              AP == 13 ~ "CV",
                                              AP == 14 ~ "CV",
                                              AP == 15 ~ "CV",
                                              AP == 16 ~ "CV", 
                                              AP == 17 ~ "CV"),
                                          AP_CV = factor(AP_CV,
                                                          levels = c("CV", "No CV"))
)

Glioblastoma$Tipo_reseccion_tumoral_IQ <- recode(Glioblastoma$Tipo_reseccion_tumoral_IQ,
                                         "1" = "total", "2" = "subtotal", 
                                         "3" = "parcial", "4" = "biopsiado")

Glioblastoma$Tipo_reseccion_tumoral_IQ <- factor(Glioblastoma$Tipo_reseccion_tumoral_IQ, levels = c("total", "subtotal",
                                                                                    "parcial", "biopsiado"))
#Hay un 0 y lo he puesto como "no especificado"
Glioblastoma$Resto_tumoral_RM_postquirurgica <- recode(Glioblastoma$Resto_tumoral_RM_postquirurgica,
                                        "1" = "total", "2" = "subtotal", 
                                        "3" = "parcial", "4" = "biopsiado")

#"5" = "duda", .default= "no espeficado")

Glioblastoma$Resto_tumoral_RM_postquirurgica <- factor(Glioblastoma$Resto_tumoral_RM_postquirurgica, levels = c("total", "subtotal",
                                                                                  "parcial", "biopsiado", "duda", "no especificado")
                                                       )

##Evento trombótico------

Glioblastoma$Evento_TVP_TE_sang_trom <- recode(Glioblastoma$Evento_TVP_TE_sang_trom,
                                               "0" = "no", "1" = "si")

##Molecular-------
##Metilación MGMT (2 que es no realizado)

Glioblastoma$MGMT_molec <- recode(Glioblastoma$MGMT_molec,
                                  "0" = "no metilado", "1" = "hipermetilado", "2" = "no realizado")

Glioblastoma$Metilacion_MGMT_IHQ <- recode(Glioblastoma$Metilacion_MGMT_IHQ,
                                  "0" = "no metilado", "1" = "hipermetilado", "2" = "no realizado")

Glioblastoma$Metilacion_MGMT_Resumen <- recode(Glioblastoma$Metilacion_MGMT_Resumen,
                                               "0" = "no metilado", "1" = "hipermetilado", "2" = "no realizado")


#Mutación IDH -- Ya sea IDH1 o IDH2 o las dos
Glioblastoma$Mut_IDH_Resumen <- recode(Glioblastoma$Mut_IDH_Resumen,
                                       "0" = "no mutado", "1" = "mutado", "2" = "no realizado")

Glioblastoma$Mut_p53 <- recode(Glioblastoma$Mut_p53,
                               "0" = "no mutado", "1" = "mutado", "2" = "no realizado")

#"2" = "no realizado",
#"3" = "pos-parcheado", "4" = "no valorable"

Glioblastoma$Mut_ATRX <- recode(Glioblastoma$Mut_ATRX,
                               "0" = "no mutado", "1" = "mutado", "2" = "no realizado")


#"3" = "pos-parcheado", "4" = "no valorable"

Glioblastoma$Mut_TERT <- recode(Glioblastoma$Mut_TERT,
                                "0" = "no mutado", "1" = "mutado", "2" = "no realizado")


Glioblastoma %>% 
  count(Mut_IDH_Resumen)



Glioblastoma <- Glioblastoma  %>% 
  mutate (ik_categoria = case_when(dx_indice_K >= 80 ~ "1",
                                   dx_indice_K < 80 ~ "2"),
          ik_categoria = factor(ik_categoria, labels = c("80-100", "<80")))

Glioblastoma <- Glioblastoma  %>% 
  mutate (ik_categoria_fin1L = case_when(IKarnofski_final_1L >= 80 ~ "1",
                                         IKarnofski_final_1L < 80 ~ "2"),
          ik_categoria_fin1L = factor(ik_categoria_fin1L, labels = c("80-100", "<80")))

Glioblastoma <- Glioblastoma  %>% 
  mutate (ki67_categoria = case_when(ki_67_por < 30 ~ "1",
                                     ki_67_por >= 30 ~ "2"),
          ki67_categoria = factor(ki67_categoria, labels = c("<30", ">=30")))


Glioblastoma %>% 
  count(ki67_categoria)

#str(Glioblastoma)

##Tabla Resumen ----

Tabla_resumen <- Glioblastoma %>% 
  select(edad_categoria, edad_dx, Tiempo_seguimiento, sexo, AP_SNC, AP_CV, 
         Tipo_reseccion_tumoral_IQ, Resto_tumoral_RM_postquirurgica, Evento_TVP_TE_sang_trom, 
         Metilacion_MGMT_Resumen, ki67_categoria, Mut_IDH_Resumen, Mut_p53, Mut_ATRX, Mut_TERT, ik_categoria,
         ik_categoria_fin1L, ki67_categoria) %>% 
  tbl_summary(by = edad_categoria, type = list(where(is.numeric) ~ "continuous")) %>% 
  add_p()
Tabla_resumen



#ANÁLSIS SUPERVIVENCIA

##Supervivencia global -------

str(Glioblastoma)

Glioblastoma <- Glioblastoma %>%
  drop_na(Tiempo_seguimiento)%>%
  drop_na(exitus) 
  #mutate_at(c("sexo", "edad_categoria"), as.factor)
Glioblastoma

Glioblastoma$exitus <- recode(Glioblastoma$exitus,
                                      "0" = 0, "1" = 1)


Glioblastoma_prueba <- Glioblastoma %>%
  drop_na(Tiempo_seguimiento)%>%
  drop_na(exitus) %>% 
  filter(Tiempo_seguimiento <= 100)
#mutate_at(c("sexo", "edad_categoria"), as.factor)
Glioblastoma_prueba

Glioblastoma %>% 
  
View(Glioblastoma)

str(Glioblastoma$Tiempo_seguimiento)

sexo <- Glioblastoma %>%
  count(sexo) %>%
  mutate(percent= n/sum(n)*100)
sexo

Supervivencia_global <- survfit(Surv(Tiempo_seguimiento, exitus)~1,
                         data=Glioblastoma)
Supervivencia_global

median(Glioblastoma$Tiempo_seguimiento)

ggsurvplot(Supervivencia_global, font.x = c(20, "bold"), font.y = c(20, "bold"),
           ylab = "Overall survival probability", xlab = "Time in months",
           caption = "N= 240; Median OS = 32.1 mo", surv.median.line = "hv",
           legend = "none", risk.table = TRUE)

Glioblastoma %>%  
  count(edad_categoria, exitus)

#Supervivencia edad ----

Supervivencia_edad <- survfit(Surv(Tiempo_seguimiento, exitus)~edad_categoria,
                          data=Glioblastoma)
Supervivencia_edad

summarystat(Glioblastoma$edad_dx)

ggsurvplot(Supervivencia_edad, font.x = c(20, "bold"), font.y = c(20, "bold"),
           ylab = "Overall survival probability", xlab = "Time in months",
           caption = "Median OS = 14 mo (<70) and 8 mo (>=70)", surv.median.line = "hv",
           font.tickslab = c(20), legend = "none", risk.table = TRUE, 
           break.time.by = 25, xlim = c(0,250),  
           pval=TRUE, pval.method = TRUE, pval.coord = c(60,0.50), pval.method.coor = c(60, 0.55))



Modelo1 <- coxph(Surv(OS_meses, exitus)~ edad_categoria + Evento_TVP_TE_sang_trom + AP_SNC, 
                 data = Glioblastoma)
Modelo1
summary(Modelo1)

Modelo2 <- coxph(Surv(OS_meses, exitus)~ edad_categoria + Evento_TVP_TE_sang_trom + AP_CV, 
                 data = Glioblastoma)
Modelo2
summary(Modelo2)



Modelo3 <- coxph(Surv(OS_meses, exitus)~ edad_categoria + Evento_TVP_TE_sang_trom + AP_SNC+ RM_postcir_resto, 
                 data = Glioblastoma)
Modelo3
summary(Modelo3)


Modelo4 <- coxph(Surv(OS_meses, exitus)~ edad_categoria + Evento_TVP_TE_sang_trom + AP_SNC+ Tipo_reseccion_IQ, 
                 data = Glioblastoma)
Modelo4
summary(Modelo4)





Modelo5 <- coxph(Surv(OS_meses, exitus)~ edad_categoria + Evento_TVP_TE_sang_trom + AP_SNC+ cat_ki_67, 
                 data = Glioblastoma)
Modelo5
summary(Modelo5)



Modelo6 <- coxph(Surv(OS_meses, exitus)~ edad_categoria + Evento_TVP_TE_sang_trom + AP_SNC+ anticomiciales, 
                 data = Glioblastoma)
Modelo6
summary(Modelo6)


Modelo7 <- coxph(Surv(OS_meses, exitus)~ edad_categoria + Evento_TVP_TE_sang_trom + AP_SNC+ Crisis_epilep_debut, 
                 data = Glioblastoma)
Modelo7
summary(Modelo7)


#Filtrando pacientes mayores de 18 años 

Glioblastoma2 <- Glioblastoma  %>%
  filter(edad_dx > 18)

Supervivencia_edad2 <- survfit(Surv(OS_meses, exitus)~edad_categoria,
                              data=Glioblastoma2)
Supervivencia_edad2

summarystat(Glioblastoma2$edad_dx)

ggsurvplot(Supervivencia_edad2, font.x = c(20, "bold"), font.y = c(20, "bold"),
           ylab = "Overall survival probability", xlab = "Time in months",
           caption = "Median OS = 35.2 mo (<70) and 20.3 mo (>=70)", surv.median.line = "hv",
           font.tickslab = c(20), legend = "none", risk.table = TRUE, 
           break.time.by = 25, xlim = c(0,550),
           pval=TRUE, pval.method = TRUE,
           pval.coord = c(60,0.50), pval.method.coor = c(60, 0.55))

str(Glioblastoma)

#Supervivencia IK ----- 
##Categorizar ik al diagnóstico -----



Supervivencia_ik <- survfit(Surv(OS_meses, exitus)~ik_categoria,
                            data=Glioblastoma)
Supervivencia_ik

ggsurvplot(Supervivencia_ik, font.x = c(20, "bold"), font.y = c(20, "bold"),
           ylab = "Overall survival probability", xlab = "Time in months",
           caption = "Median OS = 37.3 mo (ik 80-100) and 15.5 mo (ik <80)", surv.median.line = "hv",
           font.tickslab = c(20), legend = "none", risk.table = TRUE, 
           break.time.by = 25, xlim = c(0,550),
           pval=TRUE, pval.method = TRUE,
           pval.coord = c(60,0.50), pval.method.coor = c(60, 0.55))

#Supervivencia sexo ----

Supervivencia_sexo <- survfit(Surv(OS_meses, exitus)~sexo,
                            data=Glioblastoma)
Supervivencia_sexo

ggsurvplot(Supervivencia_sexo, font.x = c(20, "bold"), font.y = c(20, "bold"),
           ylab = "Overall survival probability", xlab = "Time in months",
           caption = "Median OS = 32.5 mo (man) and 31.8 mo (woman)", surv.median.line = "hv",
           font.tickslab = c(20), legend = "none", risk.table = TRUE, 
           break.time.by = 25, xlim = c(0,550),
           pval=TRUE, pval.method = TRUE,
           pval.coord = c(60,0.50), pval.method.coor = c(60, 0.55))

sexo <- Glioblastoma %>%
  count(edad_categoria, sexo) %>%
  group_by(edad_categoria) %>%
  mutate(percent= n/sum(n)*100)
sexo


#Codificar tipo de resección de cirugía y resonancia: 
#códigos Tipo_reseccion_IQ: 1.total; 2.subtotal; 3.parcial; 4.biopsiado
#código RM_postcir_resto: 1.total; 2.subtotal; 3.parcial; 4.biopsiado;5.duda; 99.no datos


Tipo_reseccionIQ <- Glioblastoma %>%
  count(Tipo_reseccion_IQ)
Tipo_reseccionIQ


RM_postcir_resto <- Glioblastoma %>%
  count(RM_postcir_resto)
RM_postcir_resto

#NOTA: hay una categoría que no está presente que es "0", se remplaza por NA porque no lo especificamos

Glioblastoma$Tipo_reseccion_IQ <- recode(Glioblastoma$Tipo_reseccion_IQ,
                            "1" = "total", "2" = "subtotal", 
                            "3" = "parcial", "4" = "biopsiado")

Glioblastoma$RM_postcir_resto <- recode(Glioblastoma$RM_postcir_resto,
                                         "1" = "total", "2" = "subtotal", 
                                         "3" = "parcial", "4" = "biopsiado",
                                         "5" = "duda", "99" = "no datos")



#Tipo reseccion -----

##Evaluar diferencias -----

###Resección cirugía ----

library(rcompanion)

####Con biopsiado
Tabla_tiporeseccion_IQ <- Glioblastoma %>% 
  filter(edad_dx > 0) %>%
  drop_na(edad_dx) %>%
  drop_na(Tipo_reseccion_IQ) %>%
  count(no_paciente, edad_categoria, Tipo_reseccion_IQ) %>%
  mutate(Tipo_reseccion_IQ = factor(Tipo_reseccion_IQ, levels = c("total",
                                                                  "subtotal", 
                                                                  "parcial", 
                                                                  "biopsiado")))
Tabla_tiporeseccion_IQ



Tabla_reseccion1 <- table(Tabla_tiporeseccion_IQ$Tipo_reseccion_IQ,
                          Tabla_tiporeseccion_IQ$edad_categoria, dnn = c("Tipo_reseccion", "Edad_categoria"))
Tabla_reseccion1

fisher.test(x= Tabla_reseccion1, alternative = "two.sided", simulate.p.value = TRUE)

chisq.test(Tabla_reseccion1)

cramerV(Tabla_reseccion1)


####Sin biopsiado

Tabla_tiporeseccion_IQ1 <- Glioblastoma %>% 
  filter(edad_dx > 0 & Tipo_reseccion_IQ != "biopsiado") %>%
  drop_na(edad_dx) %>%
  drop_na(Tipo_reseccion_IQ) %>%
  count(no_paciente, edad_categoria, Tipo_reseccion_IQ) %>%
  mutate(Tipo_reseccion_IQ = factor(Tipo_reseccion_IQ, levels = c("total",
                                                                  "subtotal", 
                                                                  "parcial")))
Tabla_tiporeseccion_IQ1



Tabla_reseccion3 <- table(Tabla_tiporeseccion_IQ1$Tipo_reseccion_IQ,
                          Tabla_tiporeseccion_IQ1$edad_categoria, dnn = c("Tipo_reseccion", "Edad_categoria"))
Tabla_reseccion3

fisher.test(x= Tabla_reseccion3, alternative = "two.sided", simulate.p.value = TRUE)

chisq.test(Tabla_reseccion3)

cramerV(Tabla_reseccion3)



###Resección RM

####Con biopsiado

Tabla_tiporeseccion_RM <- Glioblastoma %>% 
  filter(edad_dx > 0) %>%
  drop_na(edad_dx) %>%
  drop_na(RM_postcir_resto) %>%
  filter( RM_postcir_resto != "duda" & RM_postcir_resto != "no datos") %>%
  count(no_paciente, edad_categoria, RM_postcir_resto) %>%
  mutate(RM_postcir_resto = factor(RM_postcir_resto, levels = c("total",
                                                                  "subtotal", 
                                                                  "parcial", 
                                                                  "biopsiado")))
Tabla_tiporeseccion_RM

RM_postcir_resto <- Tabla_tiporeseccion_RM %>%
  count(RM_postcir_resto)
RM_postcir_resto

str(Glioblastoma)

Tabla_reseccion2 <- table(Tabla_tiporeseccion_RM$RM_postcir_resto,
                          Tabla_tiporeseccion_RM$edad_categoria, dnn = c("Tipo_reseccion", "Edad_categoria"))
Tabla_reseccion2

fisher.test(x= Tabla_reseccion2, alternative = "two.sided", simulate.p.value = TRUE)

chisq.test(Tabla_reseccion2)

cramerV(Tabla_reseccion2)


####Sin biopsiado

Tabla_tiporeseccion_RM1 <- Glioblastoma %>% 
  filter(edad_dx > 0 & RM_postcir_resto != "biopsiado") %>%
  drop_na(edad_dx) %>%
  drop_na(RM_postcir_resto) %>%
  filter( RM_postcir_resto != "duda" & RM_postcir_resto != "no datos") %>%
  count(no_paciente, edad_categoria, RM_postcir_resto) %>%
  mutate(RM_postcir_resto = factor(RM_postcir_resto, levels = c("total",
                                                                "subtotal", 
                                                                "parcial")))
Tabla_tiporeseccion_RM1

RM_postcir_resto1 <- Tabla_tiporeseccion_RM1 %>%
  count(RM_postcir_resto)
RM_postcir_resto1

str(Glioblastoma)

Tabla_reseccion4 <- table(Tabla_tiporeseccion_RM1$RM_postcir_resto,
                          Tabla_tiporeseccion_RM1$edad_categoria, dnn = c("Tipo_reseccion", "Edad_categoria"))
Tabla_reseccion4

fisher.test(x= Tabla_reseccion4, alternative = "two.sided", simulate.p.value = TRUE)

chisq.test(Tabla_reseccion4)

cramerV(Tabla_reseccion4)




###ik y edad -----

Tabla_ik_edad_dx <- Glioblastoma %>%
  filter(edad_dx > 0) %>%
  drop_na(dx_ik)%>%
  count(no_paciente, edad_categoria, ik_categoria) %>%
  mutate(ik_categoria = factor(ik_categoria, levels = c("80-100", "<80")))

Tabla_ik <- table(Tabla_ik_edad_dx$ik_categoria,
                  Tabla_ik_edad_dx$edad_categoria, dnn = c("ik_categoria", "Edad_categoria"))
Tabla_ik

fisher.test(x= Tabla_ik, alternative = "two.sided", simulate.p.value = TRUE)

chisq.test(Tabla_ik)

cramerV(Tabla_ik)

###Edad y AP_SNC

Tabla_edad_AP_SNC <- Glioblastoma %>%
  filter(edad_dx > 0) %>%
  drop_na(AP_SNC)%>%
  count(no_paciente, edad_categoria, AP_SNC) 
Tabla_edad_AP_SNC

Tabla_edad_AP  <- table(Tabla_edad_AP_SNC$AP_SNC,
                        Tabla_edad_AP_SNC$edad_categoria, dnn = c("AP_SNC", "Edad_categoria"))
Tabla_edad_AP 


fisher.test(x= Tabla_edad_AP , alternative = "two.sided", simulate.p.value = TRUE)


cramerV(Tabla_edad_AP)

#Grafico ik -----

Glioblastoma %>% 
  filter(edad_dx > 0) %>%
  drop_na(edad_dx) %>%
  drop_na(dx_ik) %>%
  count(edad_categoria, ik_categoria) %>%
  group_by(edad_categoria) %>%
  mutate(percent = n/sum(n)*100) %>%
  mutate_if(is.numeric, round, 1) %>%
  ggplot(aes(x= edad_categoria, y = percent, fill = ik_categoria))+
  geom_bar(stat = "identity", position = position_stack(), width = 0.6, color = "black")+
  geom_text(aes(label=n),
            position=position_stack(),size=4, col="black",
            vjust=1,hjust=0.5)+
  scale_fill_manual(values = c("#A3BE8CFF", "#EBCB8BFF"))+
  annotate("text", x = 3, y= 78, label = "two-sided Fisher´s test:", size = 4)+
  annotate("text", x = 3, y= 74, label = "p = 0.13", size = 4)+
  annotate("text", x = 3, y= 70, label = "X-squared  = 0.17", size = 4)+
  coord_cartesian(xlim = c(1,2), clip = "off")+
  xlab("Categoría edad") + ylab("Porcentaje de pacientes") + labs(fill="ik diagnóstico")+
  theme(panel.background=element_rect(fill="white"),
        axis.line=element_line(color="black"),
        axis.text.y = element_text(size = 17), axis.text.x = element_text(size = 17, vjust = 0.5),
        axis.title = element_text(size = 20, face = "bold"), 
        legend.text = element_text(size = 16), legend.title = element_text(size = 16, face = "bold"),
        legend.position = "right")




#Graficos reseccion ----

library(paletteer)


Glioblastoma %>% 
  filter(edad_dx > 0) %>%
  drop_na(edad_dx) %>%
  drop_na(Tipo_reseccion_IQ) %>%
  drop_na(RM_postcir_resto) %>%
  mutate(RM_postcir_resto = factor(RM_postcir_resto, levels = c("total", "subtotal", 
                                                                "parcial", "biopsiado",
                                                                "duda", "no datos")),
         Tipo_reseccion_IQ = factor(Tipo_reseccion_IQ, levels = c("total", "subtotal", "parcial",
                                                                  "biopsiado"))) %>%
  ggplot(aes(x = RM_postcir_resto, y = Tipo_reseccion_IQ, fill = Tipo_reseccion_IQ))+
  geom_jitter(size= 3, shape = 21, dodge = 0.8)+
  scale_fill_manual(values = c("#A3BE8CFF", "#EBCB8BFF", "#D08770FF", "#BF616AFF"))+
  xlab("Tipo resección (RM)") + ylab("") + labs(fill="Tipo resección (cirugía)")+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 16), axis.text.y = element_blank(), 
        axis.title = element_text(size = 18, face = "bold"), axis.title.x = element_text(vjust = -0.7),  
        legend.text = element_text(size = 16),
        axis.ticks.y = element_blank(),
        legend.title = element_text(size = 18, face = "bold"), 
        plot.caption = element_text(vjust = 3, size = 10, face = "bold"), aspect.ratio = 1.5, legend.position = "bottom")


#B48EADFF

Glioblastoma %>% 
  filter(edad_dx > 0) %>%
  drop_na(edad_dx) %>%
  drop_na(Tipo_reseccion_IQ) %>%
  drop_na(RM_postcir_resto) %>%
  mutate(RM_postcir_resto = factor(RM_postcir_resto, levels = c("total", "subtotal", 
                                                                "parcial", "biopsiado",
                                                                "duda", "no datos"))) %>%
  ggplot(aes(x = Tipo_reseccion_IQ, y = RM_postcir_resto, fill = RM_postcir_resto))+
  geom_jitter(size= 3, shape = 21, dodge = 1)+
  scale_fill_manual(values = c("#A3BE8CFF", "#EBCB8BFF", "#D08770FF", "#BF616AFF", "#B48EADFF"))+
  xlab("Tipo resección (cirugía)") + ylab("") + labs(fill="Tipo resección (RM)")+
  facet_grid(~edad_categoria)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 16), axis.text.y = element_blank(), 
        axis.title = element_text(size = 18, face = "bold"), axis.title.x = element_text(vjust = -0.7),  
        strip.text = element_text(size = 18, face = "bold"),
        legend.text = element_text(size = 16),
        axis.ticks.y = element_blank(),
        legend.title = element_text(size = 18, face = "bold"), 
        plot.caption = element_text(vjust = 3, size = 10, face = "bold"), aspect.ratio = 1.5, legend.position = "none")


Glioblastoma %>% 
  filter(edad_dx > 0) %>%
  drop_na(edad_dx) %>%
  drop_na(Tipo_reseccion_IQ) %>%
  drop_na(RM_postcir_resto) %>%
  mutate(RM_postcir_resto = factor(RM_postcir_resto, levels = c("total", "subtotal", 
                                                                "parcial", "biopsiado",
                                                                "duda", "no datos")),
         Tipo_reseccion_IQ = factor(Tipo_reseccion_IQ, levels = c("total", "subtotal", "parcial",
                                                                  "biopsiado"))) %>%
  ggplot(aes(x = RM_postcir_resto, y = Tipo_reseccion_IQ, fill = Tipo_reseccion_IQ))+
  geom_jitter(size= 3, shape = 21, dodge = 0.8)+
  scale_fill_manual(values = c("#A3BE8CFF", "#EBCB8BFF", "#D08770FF", "#BF616AFF"))+
  xlab("Tipo resección (RM)") + ylab("") + labs(fill="Tipo resección (cirugía)")+
  facet_grid(~edad_categoria)+
  theme(panel.background=element_blank(),
        axis.line=element_line(color="black"),
        axis.text.x = element_text(size = 16), axis.text.y = element_blank(), 
        axis.title = element_text(size = 18, face = "bold"), axis.title.x = element_text(vjust = -0.7), 
        strip.text = element_text(size = 18, face = "bold"),
        legend.text = element_text(size = 16),
        axis.ticks.y = element_blank(),
        legend.title = element_text(size = 18, face = "bold"), 
        plot.caption = element_text(vjust = 3, size = 10, face = "bold"), aspect.ratio = 1.5, legend.position = "none")




Glioblastoma %>% 
  filter(edad_dx > 0) %>%
  drop_na(edad_dx) %>%
  drop_na(Tipo_reseccion_IQ) %>%
  count(edad_categoria, Tipo_reseccion_IQ) %>%
  group_by(edad_categoria) %>%
  mutate(percent = n/sum(n)*100, 
         Tipo_reseccion_IQ = factor(Tipo_reseccion_IQ, levels = c("total",
                                                                  "subtotal", 
                                                                  "parcial", 
                                                                  "biopsiado"))) %>%
  mutate_if(is.numeric, round, 1) %>%
  ggplot(aes(x= edad_categoria, y = percent, fill = Tipo_reseccion_IQ))+
  geom_bar(stat = "identity", position = position_stack(), width = 0.6, color = "black")+
  geom_text(aes(label=n),
            position=position_stack(),size=4, col="black",
            vjust=1,hjust=0.5)+
  scale_fill_manual(values = c("#A3BE8CFF", "#EBCB8BFF", "#D08770FF", "#BF616AFF"))+
  annotate("text", x = 3, y= 78, label = "two-sided Fisher´s test:", size = 4)+
  annotate("text", x = 3, y= 74, label = "p = 0.034", size = 4)+
  annotate("text", x = 3, y= 70, label = "Cramer's V  = 0.22", size = 4)+
  coord_cartesian(xlim = c(1,2), clip = "off")+
  xlab("Categoría edad") + ylab("Porcentaje de pacientes") + labs(fill="Tipo de resección")+
  theme(panel.background=element_rect(fill="white"),
        axis.line=element_line(color="black"),
        axis.text.y = element_text(size = 17), axis.text.x = element_text(size = 17, vjust = 0.5),
        axis.title = element_text(size = 20, face = "bold"), 
        legend.text = element_text(size = 16), legend.title = element_text(size = 16, face = "bold"),
        legend.position = "right")


Glioblastoma %>% 
  filter(edad_dx > 0 & Tipo_reseccion_IQ != "biopsiado") %>%
  drop_na(edad_dx) %>%
  drop_na(Tipo_reseccion_IQ) %>%
  count(edad_categoria, Tipo_reseccion_IQ) %>%
  group_by(edad_categoria) %>%
  mutate(percent = n/sum(n)*100, 
         Tipo_reseccion_IQ = factor(Tipo_reseccion_IQ, levels = c("total",
                                                                  "subtotal", 
                                                                  "parcial"))) %>%
  mutate_if(is.numeric, round, 1) %>%
  ggplot(aes(x= edad_categoria, y = percent, fill = Tipo_reseccion_IQ))+
  geom_bar(stat = "identity", position = position_stack(), width = 0.6, color = "black")+
  geom_text(aes(label=n),
            position=position_stack(),size=4, col="black",
            vjust=1,hjust=0.5)+
  scale_fill_manual(values = c("#A3BE8CFF", "#EBCB8BFF", "#D08770FF", "#BF616AFF"))+
  annotate("text", x = 3, y= 78, label = "two-sided Fisher´s test:", size = 4)+
  annotate("text", x = 3, y= 74, label = "p = 0.60", size = 4)+
  coord_cartesian(xlim = c(1,2), clip = "off")+
  xlab("Categoría edad") + ylab("Porcentaje de pacientes") + labs(fill="Tipo de resección")+
  theme(panel.background=element_rect(fill="white"),
        axis.line=element_line(color="black"),
        axis.text.y = element_text(size = 17), axis.text.x = element_text(size = 17, vjust = 0.5),
        axis.title = element_text(size = 20, face = "bold"), 
        legend.text = element_text(size = 16), legend.title = element_text(size = 16, face = "bold"),
        legend.position = "right")



Glioblastoma %>% 
  filter(edad_dx > 0) %>%
  drop_na(edad_dx) %>%
  drop_na(RM_postcir_resto) %>%
  filter( RM_postcir_resto != "duda" & RM_postcir_resto != "no datos") %>%
  count(edad_categoria, RM_postcir_resto) %>%
  group_by(edad_categoria) %>%
  mutate(percent = n/sum(n)*100, 
         RM_postcir_resto = factor(RM_postcir_resto, levels = c("total",
                                                                  "subtotal", 
                                                                  "parcial", 
                                                                  "biopsiado"))) %>%
  mutate_if(is.numeric, round, 1) %>%
  ggplot(aes(x= edad_categoria, y = percent, fill = RM_postcir_resto))+
  geom_bar(stat = "identity", position = position_stack(), width = 0.6, color = "black")+
  geom_text(aes(label=n),
            position=position_stack(),size=4, col="black",
            vjust=1,hjust=0.5)+
  scale_fill_manual(values = c("#A3BE8CFF", "#EBCB8BFF", "#D08770FF", "#BF616AFF"))+
  annotate("text", x = 3, y= 78, label = "two-sided Fisher´s test:", size = 4)+
  annotate("text", x = 3, y= 74, label = "p = 0.02", size = 4)+
  annotate("text", x = 3, y= 70, label = "Cramer's V  = 0.23", size = 4)+
  coord_cartesian(xlim = c(1,2), clip = "off")+
  xlab("Categoría edad") + ylab("Porcentaje de pacientes") + labs(fill="Tipo de resección (RM)")+
  theme(panel.background=element_rect(fill="white"),
        axis.line=element_line(color="black"),
        axis.text.y = element_text(size = 17), axis.text.x = element_text(size = 17, vjust = 0.5),
        axis.title = element_text(size = 20, face = "bold"), 
        legend.text = element_text(size = 16), legend.title = element_text(size = 16, face = "bold"),
        legend.position = "right")



Glioblastoma %>% 
  filter(edad_dx > 0 & RM_postcir_resto != "biopsiado") %>%
  drop_na(edad_dx) %>%
  drop_na(RM_postcir_resto) %>%
  filter( RM_postcir_resto != "duda" & RM_postcir_resto != "no datos") %>%
  count(edad_categoria, RM_postcir_resto) %>%
  group_by(edad_categoria) %>%
  mutate(percent = n/sum(n)*100, 
         RM_postcir_resto = factor(RM_postcir_resto, levels = c("total",
                                                                "subtotal", 
                                                                "parcial"))) %>%
  mutate_if(is.numeric, round, 1) %>%
  ggplot(aes(x= edad_categoria, y = percent, fill = RM_postcir_resto))+
  geom_bar(stat = "identity", position = position_stack(), width = 0.6, color = "black")+
  geom_text(aes(label=n),
            position=position_stack(),size=4, col="black",
            vjust=1,hjust=0.5)+
  scale_fill_manual(values = c("#A3BE8CFF", "#EBCB8BFF", "#D08770FF", "#BF616AFF"))+
  annotate("text", x = 3, y= 78, label = "two-sided Fisher´s test:", size = 4)+
  annotate("text", x = 3, y= 74, label = "p = 0.85", size = 4)+
  coord_cartesian(xlim = c(1,2), clip = "off")+
  xlab("Categoría edad") + ylab("Porcentaje de pacientes") + labs(fill="Tipo de resección (RM)")+
  theme(panel.background=element_rect(fill="white"),
        axis.line=element_line(color="black"),
        axis.text.y = element_text(size = 17), axis.text.x = element_text(size = 17, vjust = 0.5),
        axis.title = element_text(size = 20, face = "bold"), 
        legend.text = element_text(size = 16), legend.title = element_text(size = 16, face = "bold"),
        legend.position = "right")



  