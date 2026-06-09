# Instalar (solo una vez)
install.packages("agricolae")

# Cargar librería
library(agricolae)

# Definir tratamientos
tratamientos <- c("Gallinaza", "Humus", "Compost", "Fibra")

# Número de bloques
bloques <- 5

# Crear diseño DBCA
dbca <- design.rcbd(trt = tratamientos, r = bloques, seed = 123)

# Ver diseño experimental
print(dbca$book)

# -----------------------------
# Preparar datos
# -----------------------------
datos <- dbca$book

# Ver nombres de columnas
names(datos)

# Renombrar columnas para evitar errores
datos$trt <- datos$treatments
datos$bloque <- datos$block

# -----------------------------
# Simular variable (ejemplo: altura)
# -----------------------------
set.seed(123)
datos$altura <- rnorm(nrow(datos), mean = 50, sd = 5)

# Ver datos
head(datos)

# -----------------------------
# ANOVA para DBCA
# -----------------------------
datos$trt <- datos$treatments
datos$bloque <- datos$block
modelo <- aov(altura ~ tratamientos + bloque, data = datos)

# Tabla ANOVA
summary(modelo)

