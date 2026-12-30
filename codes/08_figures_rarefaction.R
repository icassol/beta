# ============================================================
# Figura de rarefacción del paper (fig4_rarefaction.png), en inglés.
#
# Los 15 parámetros del modelo, sin A ni B (2026-12: la dirección quedó
# fuera del paper). Lee outputs_rarefaccion/rarefaccion_15_por_cohorte.csv,
# que escribe Mis_Archivos/05c_rarefaction_all_parameters.Rmd; no recalcula nada.
#   Rscript Paper/figura_rarefaccion.R
# ============================================================

suppressMessages({ library(data.table); library(ggplot2) })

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

d <- fread(file.path(RAIZ, "outputs_rarefaccion", "rarefaccion_15_por_cohorte.csv"))
d <- d[!parametro %in% c("A", "B")]
stopifnot(uniqueN(d$parametro) == 15)

umbral <- c("n_0", "pi0", "mass_0")
etiquetas <- c(
  Ntotal = "N[total]", mass = "mass", mass_0 = "mass[0]", n_0 = "n[0]", pi0 = "pi[0]",
  n_pos = "n[pos]", n_neg = "n[neg]", pi_pos = "pi[pos]", pi_neg = "pi[neg]",
  scale_pos = "C[pos]", scale_neg = "C[neg]", alpha_pos = "alpha[pos]", alpha_neg = "alpha[neg]",
  pi_pos_pa = "pi[pos]^pa", pi_neg_pa = "pi[neg]^pa")

med <- d[, .(mediana = median(rho)), by = parametro]
# orden: mediana decreciente, el más estable arriba
orden <- med[order(mediana), parametro]
d[,   parametro := factor(parametro, levels = orden)]
med[, parametro := factor(parametro, levels = orden)]
d[, grupo := factor(ifelse(parametro %in% umbral, "Defined through the threshold", "All other parameters"),
                    levels = c("All other parameters", "Defined through the threshold"))]

g <- ggplot(d, aes(rho, parametro, colour = grupo)) +
  geom_vline(xintercept = c(0.9, 1), colour = "grey85") +
  geom_point(alpha = 0.6, size = 2.2, position = position_jitter(height = 0.1, width = 0, seed = 1)) +
  geom_errorbar(data = med, aes(xmin = mediana, xmax = mediana, y = parametro), inherit.aes = FALSE, orientation = "y",
                 width = 0.8, colour = "grey10", linewidth = 0.9) +
  scale_colour_manual(values = c("All other parameters" = "#4F81BD",
                                 "Defined through the threshold" = "#C9418C"), name = NULL) +
  scale_y_discrete(labels = function(x) parse(text = etiquetas[x])) +
  labs(x = expression("Spearman" ~ rho ~ "between original and rarefied values"), y = NULL) +
  theme_classic(base_size = 13) +
  theme(legend.position = "bottom", axis.text.y = element_text(size = 13, colour = "black"))

ggsave(file.path(SALIDA, "fig4_rarefaction.png"), g, width = 8.3, height = 5.6, dpi = 300, bg = "white")
ggsave(file.path(SALIDA, "fig4_rarefaction.pdf"), g, width = 8.3, height = 5.6, bg = "white")

cat("medianas:\n"); print(med[order(-mediana)][, .(parametro, mediana = round(mediana, 3))])
cat("mínimo fuera de la zona central:", round(d[!parametro %in% umbral, min(rho)], 3), "\n")
