# Parte de Manhattan sobre conteos log-transformados que aportan los taxones exclusivos
# de cada par. Con la transformación de vegan (decostand "log", base 2: log2(x) + 1 si x > 0,
# 0 si x = 0), un taxón presente en una sola muestra aporta su valor transformado entero, y uno
# compartido sólo |L(x1) - L(x2)|. Para cada par: aporte de los exclusivos / Manhattan log.
# Se resume con la mediana por cohorte y la mediana entre cohortes.
# Lee cache_metricas (v2, para los pares) y los .tsv.
suppressMessages(library(data.table))
# Raiz del proyecto: la carpeta que tiene los datos, data/files_tsv/ (repositorio,
# con este archivo en codes/) o datos_tsv/ (copia local). Caches y salidas se escriben ahi.
RAIZ <- Find(function(d) dir.exists(file.path(d, "data", "files_tsv")) ||
                         dir.exists(file.path(d, "datos_tsv")),
             c(".", "..", "../.."))
if (is.null(RAIZ)) stop("No encuentro data/files_tsv/ ni datos_tsv/ aqui ni en las carpetas de arriba")
DATA_DIR <- if (dir.exists(file.path(RAIZ, "data", "files_tsv"))) {
  file.path(RAIZ, "data", "files_tsv") } else file.path(RAIZ, "datos_tsv")

archivos_tsv <- c(
  infant_singapore_106 = "106_infant_singapore.tsv", rural_af_urban_usa_126 = "126rural_af_urban_usa.tsv",
  cameroon_147 = "147_cameroon.tsv", italian_153 = "153_italian.tsv", lcarb_lfat_161 = "161_lcarb_lfat.tsv",
  healthy_fibers_174 = "174_healthy_fibers.tsv", infant_192 = "192_infant.tsv", obese_23 = "23_obese.tsv",
  citizen_248 = "248_citizen.tsv", asian_346 = "346_asian.tsv", hadza_350 = "350_hadza.tsv",
  healthy_japanese_367 = "367_healthy_japanese.tsv", swedish_471 = "471_swedish.tsv")

# algunos .tsv traen una línea "# Constructed from biom file" antes del encabezado
leer_archivo_seguro <- function(f) {
  primera <- readLines(f, n = 1)
  if (startsWith(trimws(primera), "#")) fread(f, skip = 1) else fread(f)
}
L <- function(x) ifelse(x > 0, log2(x) + 1, 0)

set.seed(42)
res <- rbindlist(lapply(names(archivos_tsv), function(nm) {
  m <- readRDS(file.path(RAIZ, "cache_metricas", paste0(nm, "_30000_v2.rds")))
  m <- m[m$bray > 0, c(".m1", ".m2")]
  m <- m[sample(nrow(m), min(2000, nrow(m))), ]
  tab <- leer_archivo_seguro(file.path(DATA_DIR, archivos_tsv[[nm]]))
  X <- as.matrix(tab[, unique(c(m$.m1, m$.m2)), with = FALSE]); X[is.na(X)] <- 0
  fraccion <- mapply(function(a, b) {
    x1 <- X[, a]; x2 <- X[, b]
    excl <- xor(x1 > 0, x2 > 0)
    dif <- abs(L(x1) - L(x2))
    sum(dif[excl]) / sum(dif)
  }, m$.m1, m$.m2)
  data.table(cohorte = nm, pares = length(fraccion), mediana = median(fraccion),
             p10 = quantile(fraccion, 0.1), p90 = quantile(fraccion, 0.9))
}))
res[, (c("mediana", "p10", "p90")) := lapply(.SD, round, 3), .SDcols = c("mediana", "p10", "p90")]
print(res)
cat(sprintf("\nmediana entre cohortes: %.3f (rango %.3f - %.3f)\n",
            median(res$mediana), min(res$mediana), max(res$mediana)))
