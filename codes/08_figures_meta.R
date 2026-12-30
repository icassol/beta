# ============================================================
# Figura del meta-analisis del paper, en ingles.
#
# Misma figura que Mis_Archivos/corrplot_resumen.Rmd (mismos pares, mismo
# pooling REML, mismo umbral azul), con dos diferencias:
#   - sólo las filas de los tres ejes del paper (2026-12): mass, Ntotal y la
#     fracción de exclusivos. Se sacaron |A|, |B|, exponente medio,
#     Ntotal·sqrt(mass) y Mountford exacta (versión anterior: 8 filas).
#   - etiquetas en ingles, sin titulo ni subtitulo (van en el pie del paper)
#
# chisq = el del set suplementario (decostand "total" sobre la matriz completa
# de la cohorte), que es el mismo chisq que entra al grafo de las 25 distancias.
# NO es el chisq de 2 filas sobre conteos crudos del cache principal.
#
# No necesita los .tsv: todo sale de los tres caches.
#   Rscript Paper/figuras_corrplot.R
# ============================================================

suppressMessages({
  library(data.table); library(ggplot2); library(metafor)
})

# Raiz del proyecto: la carpeta que tiene los datos, data/files_tsv/ (repositorio,
# con este archivo en codes/) o datos_tsv/ (copia local). Caches y salidas se escriben ahi.
RAIZ <- Find(function(d) dir.exists(file.path(d, "data", "files_tsv")) ||
                         dir.exists(file.path(d, "datos_tsv")),
             c(".", "..", "../.."))
if (is.null(RAIZ)) stop("No encuentro data/files_tsv/ ni datos_tsv/ aqui ni en las carpetas de arriba")
DATA_DIR <- if (dir.exists(file.path(RAIZ, "data", "files_tsv"))) {
  file.path(RAIZ, "data", "files_tsv") } else file.path(RAIZ, "datos_tsv")
SALIDA <- if (dir.exists(file.path(RAIZ, "Paper"))) file.path(RAIZ, "Paper", "figures") else
  file.path(RAIZ, "figures")
dir.create(SALIDA, showWarnings = FALSE, recursive = TRUE)

TOPE_PARES <- 30000; N_PARES_ANALISIS <- 2000; UMBRAL_AZUL <- 0.75
NIVELES_P  <- c(0.05, 0.01, 0.001)
set.seed(42)

distancias <- c("bray_edger", "manhattan_log", "chao", "raup",
                "mountford", "cao", "manhattan_raw", "chisq")
# los tres ejes, en el orden del texto
filas <- c("mass", "Ntotal", "suma_pa")
etiquetas_filas <- c(
  mass    = 'mass',
  Ntotal  = 'N[total]',
  suma_pa = 'pi[pos]^pa + pi[neg]^pa')
BLOQUES <- 3   # un solo bloque: sin líneas divisorias

proyectos <- sub("_30000_v2[.]rds$", "",
                 basename(list.files(file.path(RAIZ, "cache_metricas"),
                                     pattern = "_30000_v2[.]rds$")))

# ---- raiz de la ecuacion de Mountford, escrita con los parametros -----------
mountford_M <- function(A, B, j) mapply(function(A, B, j) {
  if (j == 0) return(0)
  f <- function(M) exp(A * M) + exp(B * M) - 1 - exp((A + B - j) * M)
  tryCatch(uniroot(f, c(1e-10, 50 / max(A, B)), tol = 1e-12)$root, error = function(e) NA_real_)
}, A, B, j)

# ---- datos por cohorte -----------------------------------------------------
datos <- rbindlist(lapply(proyectos, function(nm) {
  suf <- paste0(nm, "_", TOPE_PARES, "_v1")
  m <- as.data.table(readRDS(file.path(RAIZ, "cache_metricas", paste0(nm, "_", TOPE_PARES, "_v2.rds"))))
  s <- as.data.table(readRDS(file.path(RAIZ, "cache_distancias_suppl", paste0(suf, "_s1.rds"))))
  i <- as.data.table(readRDS(file.path(RAIZ, "cache_incidencia",      paste0(suf, "_i1.rds"))))
  stopifnot(identical(m$.m1, s$.m1), identical(m$.m2, s$.m2),
            identical(m$.m1, i$.m1), identical(m$.m2, i$.m2))
  # control: el chisq suplementario tiene que diferir del chisq de 2 filas del cache
  if (isTRUE(all.equal(m$chisq, s$chisq))) stop("los dos chisq son iguales: revisar los caches")

  # OJO: el cache principal trae su propia columna chisq (2 filas, conteos crudos).
  # Se la saca antes de unir, para que el chisq de la figura sea el del set
  # suplementario, que es el mismo que entra al grafo de las 25 distancias.
  m <- m[, setdiff(names(m), distancias), with = FALSE]
  d <- cbind(m, s[, ..distancias], i[, .(n_shared, n_excl_pos, n_excl_neg)])
  ok <- which(d$bray > 0)
  n_muestras <- length(unique(c(d$.m1[ok], d$.m2[ok])))
  d <- d[ok][sample(length(ok), min(N_PARES_ANALISIS, length(ok)))]

  d[, suma_pa := pi_pos_pa + pi_neg_pa]

  R <- cor(as.matrix(d[, ..filas]), as.matrix(d[, ..distancias]),
           method = "spearman", use = "pairwise.complete.obs")
  data.table(parametro = rep(rownames(R), ncol(R)),
             distancia = rep(colnames(R), each = nrow(R)),
             r = as.vector(R), proyecto = nm, n_muestras = n_muestras)
}))

# ---- meta-analisis por celda -----------------------------------------------
ajustar <- function(d) {
  d <- d[is.finite(r)]
  dat <- escalc(measure = "ZCOR", ri = pmin(pmax(d$r, -0.9999), 0.9999), ni = d$n_muestras)
  mod <- rma(yi, vi, data = dat, method = "REML")
  pr  <- predict(mod, transf = transf.ztor)
  ci  <- try(confint(mod)$random["I^2(%)", c("ci.lb", "ci.ub")], silent = TRUE)
  if (inherits(ci, "try-error")) ci <- c(NA_real_, NA_real_)
  data.table(parametro = d$parametro[1], distancia = d$distancia[1], k = mod$k,
             r_pooled = as.numeric(transf.ztor(mod$b)),
             pi_lo = as.numeric(pr$pi.lb), pi_hi = as.numeric(pr$pi.ub),
             I2 = mod$I2, I2_lo = as.numeric(ci[1]), I2_hi = as.numeric(ci[2]),
             p_Q = mod$QEp, p_efecto = mod$pval,
             r_min = min(d$r), r_max = max(d$r))
}
res <- rbindlist(lapply(split(datos, paste(datos$parametro, datos$distancia)), ajustar))
res[, p_Q_bh      := p.adjust(p_Q, "BH")]
res[, p_efecto_bh := p.adjust(p_efecto, "BH")]
fwrite(res, file.path(SALIDA, "fig_meta.csv"))

# ---- figura ----------------------------------------------------------------
nivel_p <- function(p) cut(p, breaks = c(-Inf, sort(NIVELES_P)), right = FALSE,
                           labels = paste0("< ", format(sort(NIVELES_P), scientific = FALSE,
                                                        drop0trailing = TRUE)))
et_alto <- sprintf("|r| ≥ %.2f", UMBRAL_AZUL); et_bajo <- sprintf("|r| < %.2f", UMBRAL_AZUL)
et_efecto <- "Pooled effect differs from 0"; et_het <- "Heterogeneity between cohorts (Q)"

df <- copy(res)
df[, xi := match(distancia, distancias)]
df[, yi := match(parametro, rev(filas))]
df[, tramo := factor(ifelse(abs(round(r_pooled, 2)) >= UMBRAL_AZUL, et_alto, et_bajo),
                     levels = c(et_alto, et_bajo))]
df[, lab_r  := sprintf("%.2f", r_pooled)]
df[, lab_i2 := sprintf("I² %.0f%% [%.0f, %.0f]", I2, I2_lo, I2_hi)]
df[, lab_ip := sprintf("PI [%.2f, %.2f]", pi_lo, pi_hi)]
col_texto <- ifelse(df$tramo == et_alto, "white", "grey10")

marcas <- rbindlist(list(
  df[, .(xi = xi - 0.33, yi = yi + 0.32, test = et_efecto, nivel = nivel_p(p_efecto_bh))],
  df[, .(xi = xi + 0.33, yi = yi + 0.32, test = et_het,    nivel = nivel_p(p_Q_bh))]))[!is.na(nivel)]
marcas[, test := factor(test, levels = c(et_efecto, et_het))]   # el círculo primero en la leyenda
niveles_et <- levels(nivel_p(NA_real_))
tamanos    <- setNames(seq(3.2, 1.4, length.out = length(niveles_et)), niveles_et)

g <- ggplot() +
  geom_tile(data = df, aes(xi, yi, fill = tramo), colour = "grey80", width = 0.96, height = 0.94,
            show.legend = c(fill = TRUE, shape = FALSE, size = FALSE)) +
  geom_text(data = df, aes(xi, yi + 0.14, label = lab_r),
            colour = col_texto, fontface = "bold", size = 3.2) +
  geom_text(data = df, aes(xi, yi - 0.12, label = lab_i2), colour = col_texto, size = 2.1) +
  geom_text(data = df, aes(xi, yi - 0.31, label = lab_ip), colour = col_texto, size = 2.1) +
  geom_point(data = marcas, aes(xi, yi, shape = test, size = nivel),
             fill = "white", colour = "black", stroke = 0.5) +
  scale_fill_manual(values = setNames(c("#2166AC", "#FFF5DC"), c(et_alto, et_bajo)),
                    drop = FALSE, name = "Pooled correlation") +
  scale_shape_manual(values = setNames(c(21, 24), c(et_efecto, et_het)), name = NULL) +
  scale_size_manual(values = tamanos, drop = FALSE, name = "Adjusted p (BH)") +
  scale_x_continuous(breaks = seq_along(distancias), labels = distancias, expand = c(0, 0)) +
  scale_y_continuous(breaks = seq_along(filas),
                     labels = parse(text = rev(etiquetas_filas[filas])), expand = c(0, 0)) +
  coord_cartesian(xlim = c(0.5, length(distancias) + 0.5),
                  ylim = c(0.5, length(filas) + 0.5)) +
  guides(fill  = guide_legend(order = 1, override.aes = list(colour = "grey60")),
         shape = guide_legend(order = 2, override.aes = list(size = 3)),
         size  = guide_legend(order = 3, override.aes = list(shape = 21))) +
  theme_minimal(base_size = 11) +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1),
        axis.text.y = element_text(size = 10, hjust = 1),
        legend.position = "bottom", legend.box = "vertical") +
  labs(x = NULL, y = NULL)

ggsave(file.path(SALIDA, "fig_meta.png"), g, width = 12, height = 5.5, dpi = 300, bg = "white")
ggsave(file.path(SALIDA, "fig_meta.pdf"), g, width = 12, height = 5.5, bg = "white")
cat("escrito: fig_meta\n\n")

# ---- control contra la figura en castellano --------------------------------
cat("--- control (deben coincidir con corrplot_resumen) ---\n")
ctrl_p <- c("mass", "mass", "mass", "mass", "mass", "mass", "mass", "mass",
            "Ntotal", "Ntotal", "Ntotal", "suma_pa", "suma_pa", "suma_pa", "suma_pa")
ctrl_d <- c("bray_edger", "chao", "cao", "raup", "mountford", "chisq", "manhattan_raw", "manhattan_log",
            "manhattan_log", "mountford", "chisq", "raup", "cao", "bray_edger", "chisq")
esperado <- c(0.96, 0.83, 0.68, 0.63, 0.60, 0.55, 0.39, 0.25,
              0.91, 0.52, 0.10, 0.85, 0.80, 0.73, 0.37)
# OJO: res tiene una columna llamada k, así que acá se usa un data.frame plano
# (dentro de un [.data.table, "k" se resolvería a la columna, no al índice del bucle)
tabla <- as.data.frame(res)
for (idx in seq_along(ctrl_p)) {
  v <- tabla[tabla$parametro == ctrl_p[idx] & tabla$distancia == ctrl_d[idx], ]
  cat(sprintf("%-18s x %-14s r = %+.2f  (figura en castellano: %+.2f)%s\n",
              ctrl_p[idx], ctrl_d[idx], v$r_pooled[1], esperado[idx],
              if (abs(v$r_pooled[1] - esperado[idx]) > 0.02) "   <-- NO COINCIDE" else ""))
}
