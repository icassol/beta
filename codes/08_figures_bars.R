# ============================================================
# Figuras de barras del paper, en ingles.
#
# NO recalcula nada: lee las correlaciones por cohorte que ya dejaron
#   outputs_heatmaps/detalle_mat2.csv            (negativos vs positivos)
#   outputs_heatmaps_suppl/detalle_pos.csv       (positivos+neutros vs distancias)
#   outputs_heatmaps_suppl/detalle_neg.csv       (negativos+neutros vs distancias)
# y vuelve a dibujar con los mismos colores, el mismo orden de filas,
# columnas y cohortes, y las etiquetas traducidas.
#
# El r combinado se recalcula igual que en los Rmd: Fisher z ponderado por
# n_pares - 3, con n_pares = min(pares del cache, N_PARES_ANALISIS).
#
#   Rscript Paper/figuras_barras.R
# ============================================================

suppressMessages({
  library(data.table)
  library(ggplot2)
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

N_PARES_ANALISIS <- 2000      # mismo valor que en los Rmd
CONF              <- 0.95
COL_SIG           <- "#A63A2E"
COL_NOSIG         <- "#3B4CC0"

ET_SI <- sprintf("%d%% CI excludes 0", round(CONF * 100))
ET_NO <- sprintf("%d%% CI includes 0", round(CONF * 100))

vars_pos <- c("n_pos", "pi_pos", "scale_pos", "alpha_pos")
vars_neg <- c("n_neg", "pi_neg", "scale_neg", "alpha_neg")
vars_neu <- c("Ntotal", "pi0", "n_0", "mass", "mass_0")
vars_dis <- c("raup", "cao", "chao", "manhattan_raw",
              "chisq", "mountford", "bray_edger", "manhattan_log")

# ---- pares por cohorte, para los pesos -------------------------------------
pares_por_cohorte <- function() {
  arch <- list.files(file.path(RAIZ, "cache_metricas"),
                     pattern = "_30000_v1[.]rds$", full.names = TRUE)
  n <- sapply(arch, function(f) nrow(readRDS(f)))
  names(n) <- sub("_30000_v1[.]rds$", "", basename(arch))
  pmin(n, N_PARES_ANALISIS)
}
N_PARES <- pares_por_cohorte()

# ---- r combinado y desvio, por celda ---------------------------------------
poolear <- function(d) {
  d <- d[!is.na(r)]
  d[, w := N_PARES[proyecto] - 3]
  d[, z := atanh(pmin(pmax(r, -0.999999), 0.999999))]
  d[, .(r_pool = tanh(sum(z * w) / sum(w)), sd_pool = sd(r)),
    by = .(fila, columna)]
}

# ---- dibujo ----------------------------------------------------------------
graficar <- function(csv, filas, columnas, titulo, salida, ancho, alto) {

  d <- fread(file.path(RAIZ, csv))
  d <- d[fila %in% filas & columna %in% columnas]

  # el orden de cohortes es el de aparicion en el CSV, como en los Rmd
  cohortes <- unique(d$proyecto)
  n_proj   <- length(cohortes)

  P <- poolear(copy(d))

  d[, xi := as.numeric(factor(columna, levels = columnas))]
  d[, yi := as.numeric(factor(fila,    levels = rev(filas)))]
  d[, r_abs := ifelse(is.na(r), 0, abs(r))]
  d[, grupo := ifelse(!is.na(sig) & sig, ET_SI, ET_NO)]
  d[, k := as.numeric(factor(proyecto, levels = cohortes))]

  CELL_W <- 0.92; CELL_H <- 0.88
  slot_h <- CELL_H / n_proj; BAR_FR <- 0.70

  d[, x0   := xi - CELL_W / 2]
  d[, x1   := x0 + r_abs * CELL_W]
  d[, ytop := yi + CELL_H / 2 - (k - 1) * slot_h]
  d[, ybot := ytop - slot_h * BAR_FR]

  P[, xi := as.numeric(factor(columna, levels = columnas))]
  P[, yi := as.numeric(factor(fila,    levels = rev(filas)))]
  P[, lab_r  := sprintf("%.2f",  r_pool)]
  P[, lab_sd := sprintf("±%.2f", sd_pool)]

  colores <- setNames(c(COL_SIG, COL_NOSIG), c(ET_SI, ET_NO))

  g <- ggplot() +
    geom_rect(data = P, aes(xmin = xi - 0.5, xmax = xi + 0.5,
                            ymin = yi - 0.5, ymax = yi + 0.5),
              fill = "white", colour = "grey80", linewidth = 0.3) +
    geom_rect(data = d, aes(xmin = x0, xmax = x1, ymin = ybot, ymax = ytop,
                            fill = grupo)) +
    geom_label(data = P, aes(x = xi + 0.25, y = yi + 0.09, label = lab_r),
               fill = "white", alpha = 0.8, label.size = 0, size = 3.1,
               fontface = "bold", label.padding = unit(0.08, "lines")) +
    geom_label(data = P, aes(x = xi + 0.25, y = yi - 0.14, label = lab_sd),
               fill = "white", alpha = 0.8, label.size = 0, size = 2.4,
               colour = "grey35", label.padding = unit(0.06, "lines")) +
    scale_fill_manual(values = colores, name = NULL,
                      limits = names(colores), drop = FALSE, na.translate = FALSE) +
    scale_x_continuous(breaks = seq_along(columnas), labels = columnas, expand = c(0, 0)) +
    scale_y_continuous(breaks = seq_along(filas), labels = rev(filas), expand = c(0, 0)) +
    coord_cartesian(xlim = c(0.5, length(columnas) + 0.5),
                    ylim = c(0.5, length(filas) + 0.5)) +
    theme_minimal(base_size = 11) +
    theme(panel.grid     = element_blank(),
          axis.text.x    = element_text(angle = 45, hjust = 1),
          legend.position = "bottom",
          plot.title     = element_text(face = "bold", size = 12)) +
    # sin subtitulo: lo que decia va en el pie de figura del paper
    labs(title = titulo, x = NULL, y = NULL)

  ggsave(file.path(SALIDA, paste0(salida, ".png")), g,
         width = ancho, height = alto, dpi = 300, bg = "white")
  ggsave(file.path(SALIDA, paste0(salida, ".pdf")), g,
         width = ancho, height = alto, bg = "white")
  cat("escrito:", salida, "\n")
  invisible(P)
}

p2 <- graficar("outputs_heatmaps/detalle_mat2.csv",
               vars_neg, vars_pos,
               "Negative tail vs. positive tail",
               "fig_neg_vs_pos", 8, 6)

p1 <- graficar("outputs_heatmaps_suppl/detalle_pos.csv",
               c(vars_pos, vars_neu), vars_dis,
               "Positive tail, neutral zone and global quantities vs. distances",
               "fig_pos_vs_dist", 10, 8)

p3 <- graficar("outputs_heatmaps_suppl/detalle_neg.csv",
               c(vars_neg, vars_neu), vars_dis,
               "Negative tail, neutral zone and global quantities vs. distances",
               "fig_neg_vs_dist", 10, 8)

# ---- verificacion contra las figuras originales ----------------------------
cat("\n--- control (deben coincidir con las figuras en castellano) ---\n")
ver <- function(P, f, c) {
  v <- P[fila == f & columna == c]
  cat(sprintf("%-12s x %-14s r = %+.2f  sd = %.2f\n", f, c, v$r_pool, v$sd_pool))
}
ver(p2, "pi_neg", "pi_pos")        # esperado -0.95
ver(p2, "alpha_neg", "alpha_pos")  # esperado -0.09
ver(p1, "mass", "bray_edger")      # esperado +0.96
ver(p1, "Ntotal", "manhattan_log") # esperado +0.91
ver(p1, "mass", "chao")            # esperado +0.84
ver(p3, "alpha_neg", "manhattan_log") # esperado -0.31
