
#Crear una función para generar estas variables

summarystat<- function(x) {
  z1 <- mean(x, na.rm = TRUE)
  z2<- median(x, na.rm = TRUE)
  z3<- sd(x,na.rm = TRUE)
  z4 <- min(x, na.rm = TRUE)
  z5 <- max(x, na.rm = TRUE)
  
  return(c(mean=z1,median=z2,standard_dev=z3, min=z4, max=z5))
}