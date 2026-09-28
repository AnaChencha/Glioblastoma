#ANÁLISIS BASE DE DATOS GLIOBLASTOMA
#Última actualización: 28/05/2026
#Elaborado por: Ana Elsa Huerta

#CARGAR LIBRERIAS y ARCHIVO ----

str()
colnames()
View(Glioblastoma[c("", "")])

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
library(here)
library(ggpubr)
library(dplyr)




Glioblastoma <- read_xlsx(
  here("Docs", "1.0-BdD_10.7.26_Julio2026.xlsx"), sheet = "BBDD_Blanca", col_names = TRUE)

Glioblastoma <- Glioblastoma %>%
  mutate(
    Fecha_ILP_1aL_1avez = case_when(
      grepl("^[0-9]+$", RM_seg_f_recidiva_PGR) ~
        as.Date(as.numeric(RM_seg_f_recidiva_PGR),
                origin = "1899-12-30"),
      
      grepl("/", RM_seg_f_recidiva_PGR, fixed = TRUE) ~
        dmy(RM_seg_f_recidiva_PGR),
      
      grepl("-", RM_seg_f_recidiva_PGR, fixed = TRUE) ~
        coalesce(
          ymd(RM_seg_f_recidiva_PGR),
          dmy(RM_seg_f_recidiva_PGR)
        ),
      
      TRUE ~ as.Date(NA)
    )
  )
#Corregir columnas de fechas

Glioblastoma <- Glioblastoma %>%
  mutate(
    f_nacimiento = if_else(
      grepl("^[0-9]+$", f_nacimiento),
      as.character(as.Date(as.numeric(f_nacimiento),
                           origin = "1899-12-30")),
      f_nacimiento
    ),
    
    fecha_dx_AP = if_else(
      grepl("^[0-9]+$", fecha_dx_AP),
      as.character(as.Date(as.numeric(fecha_dx_AP),
                           origin = "1899-12-30")),
      fecha_dx_AP
    ),
    
    tto_fech_inicio = if_else(
      grepl("^[0-9]+$", tto_fech_inicio),
      as.character(as.Date(as.numeric(tto_fech_inicio),
                           origin = "1899-12-30")),
      tto_fech_inicio
    ),
    
    RM_seg_f_recidiva_PGR = if_else(
      grepl("^[0-9]+$", RM_seg_f_recidiva_PGR),
      as.character(as.Date(as.numeric(RM_seg_f_recidiva_PGR),
                           origin = "1899-12-30")),
      RM_seg_f_recidiva_PGR
    ),
    
    fecha_exitus = if_else(
      grepl("^[0-9]+$", fecha_exitus),
      as.character(as.Date(as.numeric(fecha_exitus),
                           origin = "1899-12-30")),
      fecha_exitus
    )
  )

Glioblastoma <- Glioblastoma %>%
  mutate(
    f_nacimiento = coalesce(
      dmy(f_nacimiento),
      ymd(f_nacimiento)
    ),
    fecha_dx_AP = coalesce(
      dmy(fecha_dx_AP),
      ymd(fecha_dx_AP)
    ),
    tto_fech_inicio = coalesce(
      dmy(tto_fech_inicio),
      ymd(tto_fech_inicio)
    ),
    Fecha_ILP_1aL_1avez  = coalesce(
      dmy(Fecha_ILP_1aL_1avez ),
      ymd(Fecha_ILP_1aL_1avez )
    ),
    fecha_exitus = coalesce(
      dmy(fecha_exitus),
      ymd(fecha_exitus)
    )
  )

Glioblastoma <- Glioblastoma %>%
  mutate(
    seg_f_ultima_revision = as.Date(seg_f_ultima_revision)
  )



#Calcular edad de diagnostico

Glioblastoma <- Glioblastoma %>%
  mutate(edad_dx = floor(
    time_length(interval(f_nacimiento, fecha_dx_AP),
                "years")))
#2 tienen la fecha de exitus como fecha de nacimiento y fecha de dx y 2 la fecha de diagnostico antes que de nacimiento 



#Calcular OS en dias y meses

Glioblastoma <- Glioblastoma %>%
  mutate(
    fecha_fin_OS = coalesce(
      fecha_exitus,
      seg_f_ultima_revision
    ),
    OS_days = as.numeric(
      fecha_fin_OS - tto_fech_inicio
    ),
    OS_mo = round(
      OS_days / 30.44,
      2
    )
  )



#Calcular ILP

Glioblastoma <- Glioblastoma %>%
  mutate(
    ILP_TMZ_1L_days = as.numeric(
      Fecha_ILP_1aL_1avez - tto_fech_inicio
    ),
    ILP_TMZ_1L_mo = round(
      ILP_TMZ_1L_days / 30.44,
      2
    )
  )


#Recodificaciones------

##Sexo------
Glioblastoma$sexo <- recode(Glioblastoma$sexo,
                            "1" = "hombre", "2" = "mujer")

##Edad-----

Glioblastoma <- Glioblastoma  %>% mutate (edad_categoria =
                                            case_when(
                                              edad_dx <= 70 ~ "1",
                                              edad_dx > 70 ~ "2"),
                                          edad_categoria = factor(edad_categoria,
                                                                  labels = c("<=70", ">70"))
)


Glioblastoma <- Glioblastoma  %>% mutate (edad_categoria_2 =
                                            case_when(
                                              edad_dx < 45 ~ "1",
                                              edad_dx >= 45 ~ "2"),
                                          edad_categoria_2 = factor(edad_categoria_2,
                                                                  labels = c("<45", ">=45"))
)


##HTA y diabetes ----


Glioblastoma$HTA <- recode(Glioblastoma$HTA,
                                           "0" = "no", "1" = "si")
Glioblastoma$DM <- recode(Glioblastoma$DM,
                           "0" = "no", "1" = "si")

##Numero líneas------

Glioblastoma <- Glioblastoma  %>% mutate (num_lineas_categoria =
                                            case_when(
                                              num_total_lineas == 0 ~ "0",
                                              num_total_lineas == 1 ~ "1-2",
                                              num_total_lineas == 2 ~ "1-2",
                                              num_total_lineas > 2 ~ ">2"),
                                          num_lineas_categoria = factor(num_lineas_categoria,
                                                                  levels = c("0", "1-2", ">2"))
)


##Anticomiciales-----

Glioblastoma$anticomiciales <- recode(Glioblastoma$anticomiciales,
                                               "0" = "no", "1" = "si")


##Antiangiogenicos------

Glioblastoma <- Glioblastoma %>% 
  mutate(recibe_antiang = case_when(recibe_antiang == 0 ~ "no",
                                    recibe_antiang == 1 ~"si"),
         respuesta_antiagio = case_when(respuesta_antiagio == 0 ~"no responde",
                                        respuesta_antiagio == 1 ~ "responde", 
                                        respuesta_antiagio == 2 ~ "no recibe",
                                        respuesta_antiagio == 3 ~ "recibe, no evaluada"))

  
##Crisis epiléptica al debut ----


Glioblastoma$Crisis_epilep_debut <- recode(Glioblastoma$Crisis_epilep_debut,
                                      "0" = "no", "1" = "si")


##Tratamiento-----
Glioblastoma$Tto_esquema <- recode(Glioblastoma$tto_esquema_linea1,
                                  "0" = "no tratado", "1" = "STUPP",
                                  "2" = "PERRY", "3" = "TMZ mono", "4" = "RT-QT secu",
                                  "5" = "RT exclusiva", "6" = "fallecido antes", "7" = "Coombs"
                                  )



##Síntomas debut------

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





##Antecedentes Patológicos------

####Añadir definición de los AP

Glioblastoma$AP_def <- recode(Glioblastoma$AP,
                              "1"="oncol",
                              "2" = "CV",
                              "3"= "NF matosis",
                              "4" = "reumaticas",
                              "5" = "neumo",
                              "6" = "cardio",
                              "7"="endocrino",
                              "8"= "CV+hipotiro",
                              "9"="CV+neumo",
                              "10"="neumo+digestivo",
                              "11"="CV+cardio",
                              "12" = "neuro",
                              "13" = "epilepsia+cv",
                              "14"= "art central retina",
                              "15" = "CV+reuma",
                              "16" = "CV+digest",
                              "17" = "cv+neuro",
                              .default = "no especificado"
)

###SNC si o no-----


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
                                                          levels = c("SNC", "No SNC", "no AP"))
)



#En esta siguiente clasificación me he quitado los que no tienen AP y solo centrándonos en los que tienen
Glioblastoma <- Glioblastoma  %>% mutate (AP_SNC_2 =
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
                                              AP == 17 ~ "SNC"),
                                          AP_SNC_2 = factor(AP_SNC_2,
                                                          levels = c("SNC", "No SNC"))
)





###CV si o no-----

Glioblastoma <- Glioblastoma  %>% mutate (AP_CV =
                                            case_when(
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
                                              AP == 17 ~ "CV",
                                              TRUE ~ "no AP"),
                                          AP_CV = factor(AP_CV,
                                                          levels = c("CV", "No CV", "no AP"))
)


#En esta siguiente clasificación me he quitado los que no tienen AP y solo centrándonos en los que tienen

Glioblastoma <- Glioblastoma  %>% mutate (AP_CV_2 =
                                            case_when(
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
                                          AP_CV_2 = factor(AP_CV_2,
                                                         levels = c("CV", "No CV"))
)


##Resección tumoral -----

#En tipo_reseccion_tumoral_IQ hay un 0, que no está clasificado. 
#La 5 duda, en Tipo_reseccion_tumoral_IQ está como "total", no la he tomado en cuenta con la clasificación por RM. 

Glioblastoma <- Glioblastoma %>% 
  mutate(Tipo_reseccion_tumoral_IQ = factor(Tipo_reseccion_tumoral_IQ, 
                                            levels = c("1", "2", "3", "4"),
                                            labels = c ("total", "subtotal", "parcial", "biopsiado")),
         Tipo_reseccion_tumoral_IQ_2 = case_when(Tipo_reseccion_tumoral_IQ == "total" | 
                                                   Tipo_reseccion_tumoral_IQ == "subtotal" |
                                                   Tipo_reseccion_tumoral_IQ == "parcial" ~ "cirugia",
                                                 Tipo_reseccion_tumoral_IQ == "biopsiado" ~ "biopsia"),
         Resto_tumoral_RM_postquirurgica = factor(Resto_tumoral_RM_postquirurgica, 
                                                  levels = c("1", "2", "3", "4"),
                                                  labels = c ("total", "subtotal", "parcial", "biopsiado")),
         Reintervenidos = factor(Reintervenidos,
                                 levels = c("0", "1"), 
                                 labels = c("no", "si"))
)


##Evento trombótico------

Glioblastoma$Evento_TVP_TE_sang_trom <- recode(Glioblastoma$Evento_TVP_TE_sang_trom,
                                               "0" = "no", "1" = "si")

##Molecular-------
#En las mutaciones el "2" es no realizado, al recodificar será NA, para no tener una tercera categoría. 

###Metilación/Mutaciones ----- 

Glioblastoma <- Glioblastoma %>% 
  mutate(MGMT_molec = factor(MGMT_molec, levels = c("0", "1"), labels = c("no metilado", "hipermetilado")),
         Metilacion_MGMT_IHQ = factor(Metilacion_MGMT_IHQ, levels = c("0", "1"), labels = c("no metilado", "hipermetilado")),
         Metilacion_MGMT_Resumen = factor(Metilacion_MGMT_Resumen, levels = c("0", "1"), labels = c("no metilado", "hipermetilado"))
  ) %>% 
  mutate(Mut_IDH_Resumen = factor(Mut_IDH_Resumen, levels = c("0", "1"), labels = c("no mutado", "mutado")),
         Mut_p53 = factor(Mut_p53, levels = c("0", "1"), labels = c("no mutado", "mutado")),
         Mut_ATRX = factor(Mut_ATRX, levels = c("0", "1"), labels = c("no mutado", "mutado")), 
         Mut_TERT = factor(Mut_TERT, levels = c("0", "1"), labels = c("no mutado", "mutado"))
         )#En p53, ATRX el 3 además es pos-parcheado y 4 no valorable, ahora están como NA, a tomar en cuenta. 
  
###ik y ki67-----

Glioblastoma <- Glioblastoma %>%
  mutate(ik_categoria = case_when(dx_indice_K >= 80 ~ "1",
                                   dx_indice_K < 80 ~ "2"),
         ik_categoria = factor(ik_categoria, labels = c("80-100", "<80"))
         ) %>% 
  mutate (ik_categoria_fin1L = case_when(IKarnofski_final_1L >= 80 ~ "1",
                                         IKarnofski_final_1L < 80 ~ "2"),
          ik_categoria_fin1L = factor(ik_categoria_fin1L, labels = c("80-100", "<80"))
          ) %>% 
  mutate (ki67_categoria = case_when(ki_67_por < 30 ~ "1",
                                     ki_67_por >= 30 ~ "2"),
          ki67_categoria = factor(ki67_categoria, labels = c("<30", ">=30"))
          )#Proliferation index: more than 30 is considering as high

##Datos RM--------

#En Afectacion_meningea y Afectacion_epe hay un "9" que se clasificó como NA
#Comprobar que la clasificación que he puesto en multifocalidad sea correcta
Glioblastoma <- Glioblastoma %>% 
  mutate(lateralidad = factor(lateralidad,
                              levels = c("0", "1", "2", "3"), 
                              labels = c("derecha", "izquierda", "central", "bilateral")),
         Afectacion_meningea = factor(Afectacion_meningea,
                                      levels = c("0", "1"),
                                      labels = c("no", "si")),
         Afectacion_epe = factor(Afectacion_epe,
                                 levels = c("0", "1"),
                                 labels = c("no", "si")),
         multifocalidad = factor(multifocalidad,
                                 levels = c("0", "1"),
                                 labels = c("no", "si")),
         efecto_masa_dx = factor(efecto_masa_dx,
                                 levels = c("0", "1", "2"),
                                 labels = c("no/leve", "moderado", "importante")),
         edema = factor(edema, levels = c("0", "1", "2"),
                        labels = c("no/leve", "moderado", "importante"))
)

###Lóbulo----

Glioblastoma <- Glioblastoma %>% 
  mutate(lobulo = factor(lobulo,
                              levels = c("1", "2", "3", "4", 
                                         "5", "6", "7", "8", 
                                         "9", "10", "11", "12", 
                                         "13", "14", "15", "16", 
                                         "17", "18", "19"), 
                              labels = c("frontal", "frontoparietal", "frontotemporal", "parietal",
                                         "parietooccipital", "parieto-temporal", "temporal", "temporo-occipital",
                                         "occipital", "ganglios basales", "cuerpo calloso", "insula",
                                         "temporoparietal", "talamo", "hipocampo", "multiples",
                                         "transcalloso", "atrio ventricular", "tronco")),
         lobulo_group = case_when(lobulo == "frontal" ~ "frontal",
                                  lobulo == "frontoparietal" ~ "frontal",
                                  lobulo == "frontotemporal" ~ "frontal",
                                  lobulo == "parietal" ~ " parietal", 
                                  lobulo == "parietooccipital" ~ " parietal",
                                  lobulo == "parieto-temporal" ~"parietal",
                                  lobulo == "temporal" ~ "temporal",
                                  lobulo == "temporo-occipital" ~ "temporal",
                                  lobulo == "occipital" ~ "occipital",
                                  lobulo == "temporal" ~ "temporal",
                                  lobulo == "ganglios basales" ~ "ganglios basales",
                                  lobulo == "cuerpo calloso" ~ "cuerpo calloso",
                                  lobulo == "insula" ~ "temporal", 
                                  lobulo == "temporoparietal" ~ "temporal",
                                  lobulo == "talamo" ~ "ganglios basales",
                                  lobulo == "hipocampo" ~ "temporal", 
                                  lobulo == "transcalloso" ~ "cuerpo calloso",
                                  lobulo == "atrio ventricular" ~ "temporal", 
                                  lobulo == "tronco" ~ "troco cerebral",
                                  lobulo == "multiples" ~ "multiples")
  )


View(Glioblastoma[c("nhc", "f_nacimiento","Tto_esquema","tto_fech_inicio", 
                    "seg_f_ultima_revision", "fecha_exitus", "fecha_fin_OS", "OS_mo", "OS_days","Fecha_ILP_1aL_1avez", "ILP_TMZ_1L_days", "ILP_TMZ_1L_mo")])
str(Glioblastoma)


####Creo excel con los pacientes que hay que revisar 

#Revisar fallo de copia, de edad de diagnostico antes de fecha de nacimiento o menores de 18 p mayores de 100

revisar_edad_dx <- Glioblastoma %>%
  filter(
    is.na(f_nacimiento) |
      is.na(fecha_dx_AP) |
      is.na(edad_dx) |
      edad_dx < 18 |
      edad_dx > 100 |
      fecha_dx_AP < f_nacimiento
  ) %>%
  select(
    Campo1,
    nhc,
    f_nacimiento,
    fecha_dx_AP,
    edad_dx
  )

#Revisar fallo de copia, exitus antes de fecha del tto o dx, tto sin fecha de inicio 

revisar_fecha_os <- Glioblastoma %>%
  filter(
    fecha_exitus == f_nacimiento |
      (!is.na(fecha_exitus) &
         !is.na(fecha_dx_AP) &
         fecha_exitus < fecha_dx_AP) |
      (!is.na(fecha_exitus) &
         !is.na(tto_fech_inicio) &
         fecha_exitus < tto_fech_inicio) |
      (!is.na(tto_esquema_linea1) &
         is.na(tto_fech_inicio)) |
      is.na(OS_days)
  ) %>%
  select(
    Campo1,
    nhc,
    Tto_esquema,
    fecha_dx_AP,
    tto_fech_inicio,
    seg_f_ultima_revision,
    fecha_exitus,
    fecha_fin_OS,
    OS_days,
    OS_mo
  )



writexl::write_xlsx(list("revisar_edad_dx" = revisar_edad_dx , 
                         "revisar_fecha_os"= revisar_fecha_os
),
"Datasets/revision_pacientes.xlsx")



#Filtro los que tienen menos de 18 y los que no tienen edad

Glioblastoma <- Glioblastoma %>%
  mutate(edad_dx = ifelse(edad_dx < 18, NA, edad_dx))

#He quitado aquellos pacientes que no tienen sexo ni edad
Glioblastoma <- Glioblastoma %>%
  drop_na(sexo) %>% 
  drop_na(edad_dx)
Glioblastoma






###Pseudoprogresion------
#Hay como código también 2 que sería "no realizada" y 99 que supongo es que no hay datos, estos se han quedado como NA

Glioblastoma <- Glioblastoma %>% 
  mutate(Datos_pseudo_PGR = case_when(Datos_pseudo_PGR == 0 ~ "no",
                                      Datos_pseudo_PGR == 1 ~ "si"))


##Supervivencia------

Glioblastoma_DB <- Glioblastoma %>% 
  
  #Para poner NA en OS en casos que no cuadran
  mutate(OS_mo = case_when(
    is.na(tto_fech_inicio) | 
      is.na(tto_fech_inicio) | 
      is.na(fecha_exitus) & is.na(seg_f_ultima_revision) |
      Tto_esquema == "no tratado" |
      Tto_esquema == "fallecido antes" ~ NA,
    TRUE ~ OS_mo),
    OS_days = case_when(
      is.na(tto_fech_inicio) | 
        is.na(tto_fech_inicio) | 
        is.na(fecha_exitus) & is.na(seg_f_ultima_revision) |
        Tto_esquema == "no tratado" |
        Tto_esquema == "fallecido antes" ~ NA,
      TRUE ~ OS_days)
    ) %>% 
  
  #Para poner NA en ILP en casos que no cuadran
  mutate(ILP_TMZ_1L_mo = case_when(
    is.na(tto_fech_inicio) |
      is.na(tto_fech_inicio) |
      is.na(Fecha_ILP_1aL_1avez) |
      Tto_esquema == "no tratado" |
      Tto_esquema == "fallecido antes" ~ NA,
    TRUE ~ ILP_TMZ_1L_mo), 
    ILP_TMZ_1L_days = case_when(
      is.na(tto_fech_inicio) |
        is.na(tto_fech_inicio) |
        is.na(Fecha_ILP_1aL_1avez) |
        Tto_esquema == "no tratado" |
        Tto_esquema == "fallecido antes" ~ NA,
      TRUE ~ ILP_TMZ_1L_days)
    )
  
##Corticoides

#Convertir a numérico corticoides

Glioblastoma_DB <- Glioblastoma_DB %>% 
  mutate(across(c(DX_dosis_MIN, DX_dosis_cortis_MAX), as.numeric))


###Queries-------
#Calculé de nuevo la supervivencia y la PFS, hay cosas que no me cuadran



OS_queries <- Glioblastoma %>% 
  select(Campo1, nhc, exitus, fecha_exitus, seg_f_ultima_revision, Tto_esquema, tto_fech_inicio, OS_days, OS_mo) %>% 
  filter(tto_fech_inicio == "0" | 
           is.na(tto_fech_inicio) | 
           is.na(fecha_exitus) & is.na(seg_f_ultima_revision) |
           Tto_esquema == "no tratado" |
           Tto_esquema == "fallecido antes")


ILP_queries <- Glioblastoma %>%  
  select(Campo1, nhc, Progresion_a1Lcon_TMZ, Tto_esquema, tto_fech_inicio, Fecha_ILP_1aL_1avez, ILP_TMZ_1L_days, ILP_TMZ_1L_mo) %>% 
  filter(tto_fech_inicio == "0" |
           is.na(tto_fech_inicio) |
           is.na(Fecha_ILP_1aL_1avez) |
           Tto_esquema == "no tratado" |
           Tto_esquema == "fallecido antes")
  


writexl::write_xlsx(
  list("Glioblastoma_DB" = Glioblastoma_DB,  
       "OS_queries" = OS_queries,
       "ILP_queries" = ILP_queries),
       here("Datasets", "Glioblastoma_report.xlsx"))

##A partir de aquí empecé a trabajar este archivo en el quarto file para hacer un reporte. Lo de abajo son las pruebas...


Glioblastoma_DB %>%  count(Tipo_reseccion_tumoral_IQ)                    
Glioblastoma_DB %>% count(Resto_tumoral_RM_postquirurgica)

#Tabla Resumen ----

##General------

here()

Tabla_resumen_1 <- Glioblastoma %>% 
  select(edad_dx, Tto_esquema, OS_days, OS_mo, sexo, AP_SNC, AP_SNC_2, AP_CV, AP_CV_2,
         lateralidad, Afectacion_meningea, Afectacion_epe, multifocalidad, efecto_masa_dx, edema, 
         num_lesiones, tamano, lobulo_group, Evento_TVP_TE_sang_trom, Tipo_reseccion_tumoral_IQ, Resto_tumoral_RM_postquirurgica, Metilacion_MGMT_Resumen, Mut_IDH_Resumen, Mut_p53, Mut_ATRX, Mut_TERT, ik_categoria,
         ik_categoria_fin1L, ki67_categoria, Reintervenidos, num_total_lineas, num_lineas_categoria, DX_dosis_MIN, DX_dosis_cortis_MAX, PREtto_cortic_visita1Onco, anticomiciales) %>% 
  tbl_summary(type = list(where(is.numeric) ~ "continuous",
                          all_dichotomous() ~ "categorical"),
              statistic = list(all_continuous() ~ "{mean} ({sd})")) 
Tabla_resumen_1

Tabla_resumen_1b <- Glioblastoma %>% 
  select(edad_dx, Tto_esquema, OS_days, OS_mo, sexo, AP_SNC, AP_SNC_2, AP_CV, AP_CV_2,
         lateralidad, Afectacion_meningea, Afectacion_epe, multifocalidad, efecto_masa_dx, edema, 
         num_lesiones, tamano, lobulo_group, Evento_TVP_TE_sang_trom, Tipo_reseccion_tumoral_IQ, Resto_tumoral_RM_postquirurgica, Metilacion_MGMT_Resumen, Mut_IDH_Resumen, Mut_p53, Mut_ATRX, Mut_TERT, ik_categoria,
         ik_categoria_fin1L, ki67_categoria, Reintervenidos, num_total_lineas, num_lineas_categoria, DX_dosis_MIN, DX_dosis_cortis_MAX, PREtto_cortic_visita1Onco, anticomiciales) %>% 
  tbl_summary(type = list(where(is.numeric) ~ "continuous",
                          all_dichotomous() ~ "categorical")) 
Tabla_resumen_1b

##Cat: 70 años-----

Tabla_resumen_2 <- Glioblastoma %>% 
  select(edad_categoria, edad_dx, OS_days, OS_mo, sexo, AP_SNC, AP_SNC_2, AP_CV, AP_CV_2,
         lateralidad, Afectacion_meningea, Afectacion_epe, multifocalidad, efecto_masa_dx, edema, 
         num_lesiones, tamano, lobulo_group,
         Evento_TVP_TE_sang_trom, Tipo_reseccion_tumoral_IQ, Resto_tumoral_RM_postquirurgica,  
         Metilacion_MGMT_Resumen, Mut_IDH_Resumen, Mut_p53, Mut_ATRX, Mut_TERT, ik_categoria,
         ik_categoria_fin1L, ki67_categoria, Reintervenidos, num_total_lineas, num_lineas_categoria, DX_dosis_MIN, DX_dosis_cortis_MAX, 
         PREtto_cortic_visita1Onco, anticomiciales) %>% 
  tbl_summary(by = edad_categoria, type = list(where(is.numeric) ~ "continuous",
                                               all_dichotomous() ~ "categorical"),
              statistic = list(all_continuous() ~ "{mean} ({sd})")) %>% 
  add_p(all_continuous() ~ "t.test")
Tabla_resumen_2


##Cat: 45 años-----

Tabla_resumen_b <- Glioblastoma %>% 
  select(edad_categoria_2, edad_dx, OS_days, OS_mo, sexo, AP_SNC, AP_SNC_2, AP_CV, AP_CV_2,
         lateralidad, Afectacion_meningea, Afectacion_epe, multifocalidad, efecto_masa_dx, edema, 
         num_lesiones, tamano,
         Evento_TVP_TE_sang_trom, Tipo_reseccion_tumoral_IQ, Resto_tumoral_RM_postquirurgica,  
         Metilacion_MGMT_Resumen, Mut_IDH_Resumen, Mut_p53, Mut_ATRX, Mut_TERT, ik_categoria,
         ik_categoria_fin1L, ki67_categoria, Reintervenidos, num_total_lineas, num_lineas_categoria) %>% 
  tbl_summary(by = edad_categoria_2, type = list(where(is.numeric) ~ "continuous",
                                               all_dichotomous() ~ "categorical")) %>% 
  add_p()
Tabla_resumen_b


##According sex--------

Tabla_resumen_3 <- Glioblastoma %>% 
  select(edad_categoria, edad_dx, OS_days, OS_mo, sexo, AP_SNC, AP_SNC_2, AP_CV, AP_CV_2,
         lateralidad, Afectacion_meningea, Afectacion_epe, multifocalidad, efecto_masa_dx, edema, 
         num_lesiones, tamano, lobulo_group, 
         Evento_TVP_TE_sang_trom, Tipo_reseccion_tumoral_IQ, Resto_tumoral_RM_postquirurgica,  
         Metilacion_MGMT_Resumen, Mut_IDH_Resumen, Mut_p53, Mut_ATRX, Mut_TERT, ik_categoria,
         ik_categoria_fin1L, ki67_categoria, Reintervenidos, num_total_lineas, num_lineas_categoria,
         DX_dosis_MIN, DX_dosis_cortis_MAX, PREtto_cortic_visita1Onco, anticomiciales) %>% 
  tbl_summary(by = sexo, type = list(where(is.numeric) ~ "continuous",
                                     all_dichotomous() ~ "categorical"),
              statistic = list(all_continuous() ~ "{mean} ({sd})")) %>% 
  add_p(all_continuous() ~ "t.test")
Tabla_resumen_3

Tabla_resumen_4 <- Glioblastoma %>% 
  filter(sexo == "mujer") %>% 
  select(edad_categoria, edad_dx, OS_days, OS_mo, sexo, AP_SNC, AP_SNC_2, AP_CV, AP_CV_2,
         lateralidad, Afectacion_meningea, Afectacion_epe, multifocalidad, efecto_masa_dx, edema, 
         num_lesiones, tamano, lobulo_group, 
         Evento_TVP_TE_sang_trom, Tipo_reseccion_tumoral_IQ, Resto_tumoral_RM_postquirurgica,  
         Metilacion_MGMT_Resumen, Mut_IDH_Resumen, Mut_p53, Mut_ATRX, Mut_TERT, ik_categoria,
         ik_categoria_fin1L, ki67_categoria, Reintervenidos, num_total_lineas, num_lineas_categoria,
         DX_dosis_MIN, DX_dosis_cortis_MAX, PREtto_cortic_visita1Onco, anticomiciales) %>% 
  tbl_summary(by = edad_categoria, type = list(where(is.numeric) ~ "continuous",
                                               all_dichotomous() ~ "categorical"),
              statistic = list(all_continuous() ~ "{mean} ({sd})")) %>% 
  add_p(all_continuous() ~ "t.test")
Tabla_resumen_4

Tabla_resumen_5 <- Glioblastoma %>% 
  filter(sexo == "hombre") %>% 
  select(edad_categoria, edad_dx, OS_days, OS_mo, sexo, AP_SNC, AP_SNC_2, AP_CV, AP_CV_2,
         lateralidad, Afectacion_meningea, Afectacion_epe, multifocalidad, efecto_masa_dx, edema, 
         num_lesiones, tamano, lobulo_group, 
         Evento_TVP_TE_sang_trom, Tipo_reseccion_tumoral_IQ, Resto_tumoral_RM_postquirurgica,  
         Metilacion_MGMT_Resumen, Mut_IDH_Resumen, Mut_p53, Mut_ATRX, Mut_TERT, ik_categoria,
         ik_categoria_fin1L, ki67_categoria, Reintervenidos, num_total_lineas, num_lineas_categoria,
         DX_dosis_MIN, DX_dosis_cortis_MAX, PREtto_cortic_visita1Onco, anticomiciales) %>% 
  tbl_summary(by = edad_categoria, type = list(where(is.numeric) ~ "continuous",
                                               all_dichotomous() ~ "categorical"),
              statistic = list(all_continuous() ~ "{mean} ({sd})")) %>% 
  add_p(all_continuous() ~ "t.test")
Tabla_resumen_5

Tabla_resumen_sexo <- Glioblastoma_DB %>% 
  filter(edad_categoria == ">70") %>% 
  select(sexo, edad_dx, Tto_esquema, AP_SNC_2, AP_CV_2,
         lateralidad, Afectacion_meningea, Afectacion_epe, multifocalidad, efecto_masa_dx, edema, 
         num_lesiones, tamano, lobulo_group,
         Evento_TVP_TE_sang_trom, Tipo_reseccion_tumoral_IQ, Tipo_reseccion_tumoral_IQ_2, Resto_tumoral_RM_postquirurgica,  
         Metilacion_MGMT_Resumen, Mut_IDH_Resumen, Mut_p53, Mut_ATRX, Mut_TERT, ik_categoria,
         ik_categoria_fin1L, ki67_categoria, Reintervenidos, num_total_lineas, num_lineas_categoria, DX_dosis_MIN, DX_dosis_cortis_MAX, 
         PREtto_cortic_visita1Onco, anticomiciales, Datos_pseudo_PGR) %>% 
  tbl_summary(by = sexo, type = list(where(is.numeric) ~ "continuous2",
                                     all_dichotomous() ~ "categorical")) %>% 
  add_p(all_continuous() ~ "t.test")
Tabla_resumen_sexo

#Supervivencia-----


##Supervivencia global -------

Glioblastoma_DB <- read_xlsx(
  here("Datasets", "Glioblastoma_report.xlsx"), sheet = "Glioblastoma_DB", col_names = TRUE)

Glioblastoma_surv <- Glioblastoma_DB %>% 
  drop_na(exitus) %>% 
  drop_na(OS_mo) %>% 
  mutate(Tipo_reseccion_tumoral_IQ = 
           factor(
             Tipo_reseccion_tumoral_IQ, levels = c("biopsiado", "parcial", "subtotal", "total")
           ),
         Resto_tumoral_RM_postquirurgica = 
           factor(
             Resto_tumoral_RM_postquirurgica, levels = c("biopsiado", "parcial", "subtotal", "total")
           )
  )

Glioblastoma_surv_joven <- Glioblastoma_surv %>% 
  filter(edad_categoria == "<=70")

Glioblastoma_surv_nojoven <- Glioblastoma_surv %>% 
  filter(edad_categoria == ">70")


Supervivencia_sexo_elderly <- survfit(Surv(OS_mo, exitus)~sexo,
                                      data = Glioblastoma_surv_nojoven)
Supervivencia_sexo_elderly

ggsurvplot(Supervivencia_sexo_elderly, font.x = c(20, "bold"), font.y = c(20, "bold"),
           ylab = "Overall survival probability", xlab = "Time in months", surv.median.line = "hv", 
           risk.table = TRUE, break.time.by = 6, xlim = c(0,96),
           surv.scale = "percent", 
           pval=TRUE, pval.method = TRUE, pval.coord = c(60,0.50), pval.method.coor = c(60, 0.55))

Glioblastoma_surv <- Glioblastoma_DB %>% 
  drop_na(exitus) %>% 
  drop_na(OS_mo) %>% 
  mutate(Tipo_reseccion_tumoral_IQ = 
           factor(
             Tipo_reseccion_tumoral_IQ, levels = c("biopsiado", "parcial", "subtotal", "total")
             ),
         Resto_tumoral_RM_postquirurgica = 
           factor(
             Resto_tumoral_RM_postquirurgica, levels = c("biopsiado", "parcial", "subtotal", "total")
           )
         )

Supervivencia_edad <- survfit(Surv(OS_mo, exitus)~edad_categoria,
                              data = Glioblastoma_surv)

Supervivencia_sexo <- survfit(Surv(OS_mo, exitus) ~ sexo,
  data = Glioblastoma_surv)

Supervivencia_ik <- survfit(Surv(OS_mo, exitus) ~ ik_categoria,
  data = Glioblastoma_surv)

Supervivencia_global <- survfit(Surv(OS_mo, exitus) ~ 1,
  data = Glioblastoma_surv)




ggsurvplot(Supervivencia_edad, font.x = c(20, "bold"), font.y = c(20, "bold"),
           ylab = "Overall survival probability", xlab = "Time in months",
           caption = "N= 206; Median OS: <=70y 14 mo vs >70y 10 mo", surv.median.line = "hv",
           legend = "none", risk.table = TRUE, break.time.by = 6, xlim = c(0,216),
           surv.scale = "percent",
           pval=TRUE, pval.method = TRUE, pval.coord = c(60,0.50), pval.method.coor = c(60, 0.55))



#Supervivencia: tipo reseccion--------

Glioblastoma_surv_joven <- Glioblastoma_surv %>% 
  filter(edad_categoria == "<=70")

Glioblastoma_surv_nojoven <- Glioblastoma_surv %>% 
  filter(edad_categoria == ">70")



Supervivencia_reseccion <- survfit(Surv(OS_mo, exitus)~Tipo_reseccion_tumoral_IQ,
                                   data = Glioblastoma_surv)

ggsurvplot(Supervivencia_reseccion, font.x = c(20, "bold"), font.y = c(20, "bold"),
           ylab = "Overall survival probability", xlab = "Time in months", surv.median.line = "hv", 
           risk.table = FALSE, break.time.by = 6, xlim = c(0,216),
           surv.scale = "percent", legend.labs = c("Biopsiado", "Parcial", "Subtotal", "Total"),
           pval=TRUE, pval.method = TRUE, pval.coord = c(60,0.50), pval.method.coor = c(60, 0.55))


Supervivencia_reseccion_2 <- survfit(Surv(OS_mo, exitus)~Tipo_reseccion_tumoral_IQ,
                                     data = Glioblastoma_surv_joven)

Supervivencia_reseccion_3 <- survfit(Surv(OS_mo, exitus)~Tipo_reseccion_tumoral_IQ,
                                     data = Glioblastoma_surv_nojoven)

ggsurvplot(Supervivencia_reseccion_2, font.x = c(20, "bold"), font.y = c(20, "bold"),
                ylab = "Overall survival probability", xlab = "Time in months", surv.median.line = "hv", 
                risk.table = TRUE, break.time.by = 6, xlim = c(0,216),
                surv.scale = "percent", legend.labs = c("biopsiado", "parcial", "subtotal", "total"),
                pval=TRUE, pval.method = TRUE, pval.coord = c(60,0.50), pval.method.coor = c(60, 0.55),
                title = "OS in the group <= 70 y")

ggsurvplot(Supervivencia_reseccion_3, font.x = c(20, "bold"), font.y = c(20, "bold"),
                ylab = "Overall survival probability", xlab = "Time in months", surv.median.line = "hv", 
                risk.table = TRUE, break.time.by = 6, xlim = c(0,216),
                surv.scale = "percent", legend.labs = c("biopsiado", "parcial", "subtotal", "total"),
                pval=TRUE, pval.method = TRUE, pval.coord = c(60,0.50), pval.method.coor = c(60, 0.55),
                title = "OS in the group > 70 y")






Glioblastoma_surv_recode <- Glioblastoma_surv %>%
  mutate(Tipo_reseccion_tumoral_IQ = case_when(Tipo_reseccion_tumoral_IQ == "total" ~ "total",
                                               Tipo_reseccion_tumoral_IQ == "subtotal" ~ "subtotal/parcial",
                                               Tipo_reseccion_tumoral_IQ == "parcial" ~ "subtotal/parcial",
                                               Tipo_reseccion_tumoral_IQ == "biopsiado" ~ "biopsiado")
         )


Supervivencia_reseccion2 <- survfit(Surv(OS_mo, exitus)~Tipo_reseccion_tumoral_IQ,
                                   data=Glioblastoma_surv_recode)

ggsurvplot(Supervivencia_reseccion2, font.x = c(20, "bold"), font.y = c(20, "bold"),
           ylab = "Overall survival probability", xlab = "Time in months", surv.median.line = "hv", 
           risk.table = TRUE, break.time.by = 10, xlim = c(0,216),
           surv.scale = "percent", legend.labs = c("Biopsiado", "Subtotal/parcial", "Total"),
           pval=TRUE, pval.method = TRUE, pval.coord = c(60,0.50), pval.method.coor = c(60, 0.55))

#PFS-------


Glioblastoma_PFS_excluded <- Glioblastoma %>%
  drop_na(ILP_TMZ_1L_days)%>%
  drop_na(Progresion_a1Lcon_TMZ) %>% 
  filter(ILP_TMZ_1L_days < 0) %>% 
  mutate(Progresion_a1Lcon_TMZ = factor(Progresion_a1Lcon_TMZ, levels = c("0", "1"), 
                                        labels = c("No progresa", "Progresa")))



Tabla_excluded_PFS <- Glioblastoma_PFS_excluded %>% 
  select(edad_dx, Tto_esquema, ILP_TMZ_1L_days, Progresion_a1Lcon_TMZ, sexo) %>% 
  tbl_summary(by = Progresion_a1Lcon_TMZ, type = list(where(is.numeric) ~ "continuous",
                          all_dichotomous() ~ "categorical")) 
Tabla_excluded_PFS


##PFS global--------



Glioblastoma_PFS <- Glioblastoma_DB %>% 
  drop_na(Progresion_a1Lcon_TMZ) %>% 
  drop_na(ILP_TMZ_1L_mo)


PFS_edad <- survfit(Surv(ILP_TMZ_1L_mo, Progresion_a1Lcon_TMZ)~edad_categoria,
                    data = Glioblastoma_PFS)

ggsurvplot(PFS_edad, font.x = c(20, "bold"), font.y = c(20, "bold"),
           ylab = "PFS probability", xlab = "Time in months",
           caption = "N= 198; Median PFS: <70y 1 mo vs >=70y 0 mo", surv.median.line = "hv",
           legend = "none", risk.table = TRUE, break.time.by = 10, xlim = c(0,165),
           surv.scale = "percent",
           pval=TRUE, pval.method = TRUE, pval.coord = c(60,0.50), pval.method.coor = c(60, 0.55))



#GRAFICOS supervivencia-----

setwd("M:/Glioblastoma/Glioblastoma_Blanca") #Fijar directorio
#dir.create("Graficos/") #Para crear una carpeta

pdf("Graficos/KaplanMeier.pdf", width = 16, height = 8, onefile = TRUE)

ggsurvplot(Supervivencia_global, font.x = c(20, "bold"), font.y = c(20, "bold"),
           ylab = "Overall survival probability", xlab = "Time in months",
           caption = "N= 240; Median OS: 13 mo", surv.median.line = "hv",
           legend = "none", break.time.by = 6, xlim = c(0,216),
           surv.scale = "percent",
           pval=TRUE, pval.method = TRUE, pval.coord = c(60,0.50), pval.method.coor = c(60, 0.55))

ggsurvplot(Supervivencia_edad, font.x = c(20, "bold"), font.y = c(20, "bold"),
           ylab = "Overall survival probability", xlab = "Time in months",
           caption = "N= 240; Median OS: <70y 14 mo vs >=70y 8 mo", surv.median.line = "hv",
           legend = "none", risk.table = TRUE, break.time.by = 6, xlim = c(0,216),
           surv.scale = "percent",
           pval=TRUE, pval.method = TRUE, pval.coord = c(60,0.50), pval.method.coor = c(60, 0.55))


ggsurvplot(Supervivencia_ik, font.x = c(16, "bold"), font.y = c(16, "bold"),
           ylab = "Overall survival probability", xlab = "Time in months",
           caption = "Median OS = 14 mo (ik 80-100) and 6 mo (ik <80)", surv.median.line = "hv",
           font.tickslab = c(12), legend = "none", risk.table = TRUE, 
           break.time.by = 6, xlim = c(0,216),
           pval=TRUE, pval.method = TRUE,
           surv.scale = "percent",
           pval.coord = c(60,0.50), pval.method.coor = c(60, 0.55))



ggsurvplot(Supervivencia_sexo, font.x = c(16, "bold"), font.y = c(16, "bold"),
           ylab = "Overall survival probability", xlab = "Time in months",
           caption = "Median OS = 13 mo (man) and 12 mo (woman)", surv.median.line = "hv",
           font.tickslab = c(12), legend = "none", risk.table = TRUE, 
           break.time.by = 6, xlim = c(0,216),
           pval=TRUE, pval.method = TRUE,
           surv.scale = "percent",
           pval.coord = c(60,0.50), pval.method.coor = c(60, 0.55))

dev.off()

#Regresion Cox----

#para generar el modelo fui metiendo cada una de estas variables predictoras que he seleccionado en orden y fui eligiendo aquellas
#que mejoraran el modelo. 

str(Glioblastoma_surv)

##Modelo 1-----

coxph(Surv(OS_mo, exitus)~ AP_CV, data = Glioblastoma_surv) %>% 
  tbl_regression(exp = TRUE)

coxph(Surv(OS_mo, exitus)~num_lesiones, data = Glioblastoma_surv) %>% 
  tbl_regression(exp = TRUE)

Modelo1 <-coxph(Surv(OS_mo, exitus)~ 1 + AP_CV_2 + Afectacion_epe + lateralidad + num_lesiones + tamano + edema +
                  Resto_tumoral_RM_postquirurgica + Metilacion_MGMT_Resumen + ik_categoria, ties = "efron",
                data = as.data.frame(Glioblastoma_surv))

Modelo1 <-coxph(Surv(OS_mo, exitus)~ edad_categoria + AP_CV_2 + Afectacion_epe + lateralidad + num_lesiones + tamano + edema +
                  Resto_tumoral_RM_postquirurgica + Metilacion_MGMT_Resumen + ik_categoria, ties = "efron",
                data = as.data.frame(Glioblastoma_surv))

cox.zph(Modelo1)

summary(Modelo1)

ggsurvplot(survfit(Modelo1),
           ggtheme = theme_minimal(), data = as.data.frame(Glioblastoma_surv))

AIC(Modelo1)
summary(Modelo1)$concordance

Modelo1_strata <- coxph(Surv(OS_mo, exitus)~ edad_categoria + AP_CV_2 + Afectacion_epe + strata(lateralidad) + num_lesiones + tamano + edema +
                   Resto_tumoral_RM_postquirurgica + Metilacion_MGMT_Resumen + ik_categoria, ties = "efron",
                 data = as.data.frame(Glioblastoma_surv))

Modelo1_strata2 <- coxph(Surv(OS_mo, exitus)~ edad_categoria + AP_CV_2 + Afectacion_epe + num_lesiones + tamano + edema +
                          Resto_tumoral_RM_postquirurgica + Metilacion_MGMT_Resumen + strata(ik_categoria) + strata(num_lineas_categoria), ties = "efron",
                        data = as.data.frame(Glioblastoma_surv))

Modelo1_strata3 <- coxph(Surv(OS_mo, exitus)~ edad_categoria + AP_CV_2 + Afectacion_epe + num_lesiones + tamano + edema +
                           Resto_tumoral_RM_postquirurgica + Metilacion_MGMT_Resumen + ik_categoria + num_total_lineas, ties = "efron",
                         data = as.data.frame(Glioblastoma_surv))

cox.zph(Modelo1_strata, transform = "identity")
cox.zph(Modelo1_strata3)

summary(Modelo1_strata2)
#attr(Modelo1$terms, "dataClasses")[-1]

AIC(Modelo1_strata)
summary(Modelo1_strata)$concordance

AIC(Modelo1_strata2)
summary(Modelo1_strata2)$concordance

cox.zph(Modelo1_strata2)
ggforest(Modelo1_strata, data = as.data.frame(Glioblastoma_surv) %>%  mutate("strata(lateralidad)" = "lateralidad"), fontsize = 1.3)

ggforest(Modelo1_strata2, data = as.data.frame(Glioblastoma_surv) %>%  mutate("strata(ik_categoria)" = "ik_categoria", "strata(num_lineas_categoria)" = "num_lineas_categoria"))

ggforest(Modelo1_strata3, data = as.data.frame(Glioblastoma_surv) %>%  mutate("strata(lateralidad)" = "lateralidad"))

ggsurvplot(survfit(Modelo1_strata),
           ggtheme = theme_minimal(), data = as.data.frame(Glioblastoma_surv))



##Modelo 2 --------

Modelo2 <- coxph(Surv(OS_mo, exitus)~ edad_categoria + AP_CV + num_lesiones + lateralidad + 
                          Resto_tumoral_RM_postquirurgica + Metilacion_MGMT_Resumen + ki_67_por + ik_categoria, 
                        ties = "efron", data = as.data.frame(Glioblastoma_surv))

cox.zph(Modelo2, transform = "identity")

summary(Modelo2)

AIC(Modelo2)
summary(Modelo2)$concordance

ggforest(Modelo2, data = as.data.frame(Glioblastoma_surv)) 


Modelo2_strata <- coxph(Surv(OS_mo, exitus)~ edad_categoria + AP_CV + num_lesiones + strata(lateralidad) + 
                   Resto_tumoral_RM_postquirurgica + Metilacion_MGMT_Resumen + ki_67_por + strata(ik_categoria), 
                 ties = "efron", data = as.data.frame(Glioblastoma_surv))

cox.zph(Modelo2_strata, transform = "identity")


summary(Modelo2_strata)

AIC(Modelo2_strata)
summary(Modelo2_strata)$concordance

ggforest(Modelo2_strata, data = as.data.frame(Glioblastoma_surv) %>%  mutate("strata(lateralidad)" = "lateralidad", 
                                                                       "strata(ik_categoria)" = "ik_categoria"))


##Modelo 3------

Modelo3 <- coxph(Surv(OS_mo, exitus)~ edad_categoria + AP_CV + lateralidad + num_lesiones + 
                   Resto_tumoral_RM_postquirurgica + Metilacion_MGMT_Resumen + ik_categoria, 
                 ties = "efron", data = as.data.frame(Glioblastoma_surv))

cox.zph(Modelo3, transform = "identity")

summary(Modelo3)

AIC(Modelo3)
summary(Modelo3)$concordance

ggforest(Modelo3, data = as.data.frame(Glioblastoma_surv)) 


Modelo3_strata <- coxph(Surv(OS_mo, exitus)~ edad_categoria + AP_CV + strata(lateralidad) + num_lesiones + 
                   Resto_tumoral_RM_postquirurgica + Metilacion_MGMT_Resumen + strata(ik_categoria), 
                 ties = "efron", data = as.data.frame(Glioblastoma_surv))

cox.zph(Modelo3_strata, transform = "identity")

summary(Modelo3_strata)

AIC(Modelo3_strata)
summary(Modelo3_strata)$concordance

ggforest(Modelo3_strata, data = as.data.frame(Glioblastoma_surv) %>%  mutate("strata(lateralidad)" = "lateralidad", 
                                                                     "strata(ik_categoria)" = "ik_categoria"))


coxph(Surv(ILP_TMZ_1L_mo, Progresion_a1Lcon_TMZ)~ edad_categoria + Afectacion_meningea, data = Glioblastoma_PFS) %>% 
  tbl_regression(exp = TRUE)

Glioblastoma_PFS %>% 
  count(Progresion_a1Lcon_TMZ, Afectacion_meningea)

Glioblastoma_surv %>% 
  count(exitus, Afectacion_meningea)

Glioblastoma_PFS %>% 
  count(Progresion_a1Lcon_TMZ, lateralidad)

coxph(Surv(ILP_TMZ_1L_mo, Progresion_a1Lcon_TMZ)~ Afectacion_meningea, data = Glioblastoma_PFS) %>% 
  tbl_regression(exp = TRUE)

Modelo4<- coxph(Surv(ILP_TMZ_1L_mo, Progresion_a1Lcon_TMZ)~ edad_categoria + AP_CV_2 + num_lesiones + 
                          Resto_tumoral_RM_postquirurgica + Metilacion_MGMT_Resumen + ik_categoria + num_total_lineas, 
                        ties = "efron", data = as.data.frame(Glioblastoma_PFS))

ggforest(Modelo4, data = as.data.frame(Glioblastoma_PFS), fontsize = 2)

cox.zph(Modelo4)

summary(Modelo4)

AIC(Modelo4)
summary(Modelo4)$concordance

Modelo5<- coxph(Surv(ILP_TMZ_1L_mo, Progresion_a1Lcon_TMZ)~ edad_categoria + AP_SNC_2 + num_lesiones + 
                  Resto_tumoral_RM_postquirurgica + Metilacion_MGMT_Resumen + ik_categoria + num_total_lineas, 
                ties = "efron", data = as.data.frame(Glioblastoma_PFS))

cox.zph(Modelo5)

summary(Modelo5)

AIC(Modelo5)
summary(Modelo5)$concordance

Modelo6<- coxph(Surv(ILP_TMZ_1L_mo, Progresion_a1Lcon_TMZ)~ edad_categoria + lateralidad + num_lesiones + 
                  Resto_tumoral_RM_postquirurgica + Metilacion_MGMT_Resumen + ik_categoria, 
                ties = "efron", data = as.data.frame(Glioblastoma_PFS))

cox.zph(Modelo6)

summary(Modelo6)

AIC(Modelo6)
summary(Modelo6)$concordance

Modelo7<- coxph(Surv(ILP_TMZ_1L_mo, Progresion_a1Lcon_TMZ)~ edad_categoria + AP_SNC_2 + lateralidad + num_lesiones + 
                  Resto_tumoral_RM_postquirurgica + Metilacion_MGMT_Resumen + ik_categoria, 
                ties = "efron", data = as.data.frame(Glioblastoma_PFS))

cox.zph(Modelo7)

summary(Modelo7)

AIC(Modelo7)
summary(Modelo7)$concordance

ggforest(Modelo6, data = as.data.frame(Glioblastoma_PFS))

