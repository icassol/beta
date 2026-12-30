# Correlaciones parciales (distancia ~ exclusivos | mass y distancia ~ mass | exclusivos)
# y numero de exclusivos b + c contra los ejes y las 8 distancias. Combina por REML (metafor).
# Lee cache_metricas (v2), cache_distancias_suppl (s1) y cache_incidencia (i1).
suppressMessages(library(data.table))
# Raiz del proyecto: la carpeta que tiene los datos, data/files_tsv/ (repositorio,
# con este archivo en codes/) o datos_tsv/ (copia local). Caches y salidas se escriben ahi.
RAIZ <- Find(function(d) dir.exists(file.path(d, "data", "files_tsv")) ||
                         dir.exists(file.path(d, "datos_tsv")),
             c(".", "..", "../.."))
if (is.null(RAIZ)) stop("No encuentro data/files_tsv/ ni datos_tsv/ aqui ni en las carpetas de arriba")
DATA_DIR <- if (dir.exists(file.path(RAIZ, "data", "files_tsv"))) {
  file.path(RAIZ, "data", "files_tsv") } else file.path(RAIZ, "datos_tsv")
distancias <- c("bray_edger","manhattan_log","chao","raup","mountford","cao","manhattan_raw","chisq")
proyectos <- sub("_30000_v2[.]rds$","", basename(list.files(file.path(RAIZ,"cache_metricas"), pattern="_30000_v2[.]rds$")))
set.seed(42)
pc <- function(x, y, z) { rx <- resid(lm(rank(x) ~ rank(z))); ry <- resid(lm(rank(y) ~ rank(z))); cor(rx, ry) }
res <- rbindlist(lapply(proyectos, function(nm) {
  suf <- paste0(nm, "_30000_v1")
  m <- as.data.table(readRDS(file.path(RAIZ,"cache_metricas",paste0(nm,"_30000_v2.rds"))))
  s <- as.data.table(readRDS(file.path(RAIZ,"cache_distancias_suppl",paste0(suf,"_s1.rds"))))
  i <- as.data.table(readRDS(file.path(RAIZ,"cache_incidencia",paste0(suf,"_i1.rds"))))
  m <- m[, setdiff(names(m), distancias), with = FALSE]
  d <- cbind(m, s[, ..distancias], i[, .(n_shared, n_excl_pos, n_excl_neg)])
  ok <- which(d$bray > 0); nm_s <- length(unique(c(d$.m1[ok], d$.m2[ok])))
  d <- d[ok][sample(length(ok), min(2000, length(ok)))]
  d[, bc := n_excl_pos + n_excl_neg]; d[, suma_pa := pi_pos_pa + pi_neg_pa]
  d[, jac := bc / (n_shared + bc)]
  out <- list(
    data.table(fila="bc", col=c("mass","suma_pa","Ntotal", distancias),
               r=sapply(c("mass","suma_pa","Ntotal", distancias), function(v) cor(d$bc, d[[v]], method="spearman"))),
    data.table(fila="parcial_pa|mass", col=distancias, r=sapply(distancias, function(v) pc(d[[v]], d$suma_pa, d$mass))),
    data.table(fila="parcial_mass|pa", col=distancias, r=sapply(distancias, function(v) pc(d[[v]], d$mass, d$suma_pa))),
    data.table(fila="control", col="max|jaccard-suma_pa|", r=max(abs(d$jac - d$suma_pa))))
  r <- rbindlist(out); r[, `:=`(proyecto=nm, n=nm_s)]; r }))
suppressMessages(library(metafor))
reml <- function(r, n) { z <- atanh(pmin(pmax(r,-.9999),.9999)); m <- rma(yi = z, vi = 1/(n-3), method = "REML"); as.numeric(tanh(m$b)) }
pool <- res[fila != "control", .(r = reml(r, n), min = min(r), max = max(r)), by=.(fila,col)]
pool[, (c("r","min","max")) := lapply(.SD, round, 2), .SDcols=c("r","min","max")]
print(pool, nrows=200)
cat("control Jaccard binaria = suma_pa, máx diferencia:", max(res[fila=="control", r]), "\n")
