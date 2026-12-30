# ============================================================
# Figuras del modelo de dos capas para el paper.
# Genera, en Paper/figures/ :
#   fig_problem.png      - que ve una distancia (|Delta| ordenado + formulas)
#   fig_two_layers.png   - capa de abundancia y capa de presencia/ausencia
#   fig_tailfit.png      - ajuste de ley de potencia en cada cola
#
# Correr parado en la raiz del proyecto:
#   Rscript Paper/figuras_modelo.R
# ============================================================

suppressMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

# ---- parametros ------------------------------------------------------------
# Raiz del proyecto: la carpeta que tiene los datos, data/files_tsv/ (repositorio,
# con este archivo en codes/) o datos_tsv/ (copia local). Caches y salidas se escriben ahi.
RAIZ <- Find(function(d) dir.exists(file.path(d, "data", "files_tsv")) ||
                         dir.exists(file.path(d, "datos_tsv")),
             c(".", "..", "../.."))
if (is.null(RAIZ)) stop("No encuentro data/files_tsv/ ni datos_tsv/ aqui ni en las carpetas de arriba")
DATA_DIR <- if (dir.exists(file.path(RAIZ, "data", "files_tsv"))) {
  file.path(RAIZ, "data", "files_tsv") } else file.path(RAIZ, "datos_tsv")
TSV     <- file.path(DATA_DIR, "350_hadza.tsv")
SALIDA <- if (dir.exists(file.path(RAIZ, "Paper"))) file.path(RAIZ, "Paper", "figures") else
  file.path(RAIZ, "figures")
M1      <- "sample-99"    # muestra 1 (cola positiva)
M2      <- "sample-142"   # muestra 2 (cola negativa)
EPSILON <- 1e-4

COL_POS <- "#2E6FA7"   # azul   = mas abundante / solo en la muestra 1
COL_NEG <- "#C0392B"   # rojo   = mas abundante / solo en la muestra 2
COL_NEU <- "#9E9E9E"   # gris   = sin cambio / compartido
COL_OBS <- "#BDBDBD"   # gris claro = serie observada bajo el ajuste

dir.create(SALIDA, showWarnings = FALSE, recursive = TRUE)

# ---- lectura ---------------------------------------------------------------
# algunos .tsv traen una linea "# Constructed from biom file" antes del header
primera <- readLines(TSV, n = 1)
salto   <- if (substr(primera, 1, 1) == "#") 1 else 0
tab     <- fread(TSV, skip = salto, header = TRUE, showProgress = FALSE)

c1 <- as.numeric(tab[[M1]])
c2 <- as.numeric(tab[[M2]])
p1 <- c1 / sum(c1)
p2 <- c2 / sum(c2)

# se descartan los taxones ausentes en las dos muestras (doble cero)
hay   <- (c1 + c2) > 0
p1    <- p1[hay]; p2 <- p2[hay]
delta <- p1 - p2
Ntot  <- length(delta)

# ---- zonas -----------------------------------------------------------------
zona <- ifelse(delta >  EPSILON, "pos",
        ifelse(delta < -EPSILON, "neg", "neu"))

n_pos <- sum(zona == "pos"); n_neg <- sum(zona == "neg"); n_0 <- sum(zona == "neu")
masa  <- sum(delta[zona == "pos"])
masa0 <- sum(abs(delta[zona == "neu"]))

# capa de presencia / ausencia
pa      <- as.integer(p1 > 0) - as.integer(p2 > 0)
pi_pos_pa <- mean(pa ==  1)
pi_neg_pa <- mean(pa == -1)

# ---- ajuste de ley de potencia por cola ------------------------------------
ajustar <- function(magnitudes) {
  m <- sort(magnitudes, decreasing = TRUE)
  m <- m[m > 0]
  r <- seq_along(m)
  fit <- lm(log(m) ~ log(r))
  list(C = unname(exp(coef(fit)[1])), alpha = unname(-coef(fit)[2]), n = length(m))
}
f_pos <- ajustar(delta[zona == "pos"])
f_neg <- ajustar(abs(delta[zona == "neg"]))

cat("--- verificacion ---\n")
cat(sprintf("Ntotal = %d | n_pos = %d | n_neg = %d | n_0 = %d\n", Ntot, n_pos, n_neg, n_0))
cat(sprintf("pi_pos = %.3f | pi_neg = %.3f | pi_0 = %.3f\n",
            n_pos/Ntot, n_neg/Ntot, n_0/Ntot))
cat(sprintf("mass = %.3f | mass_0 = %.4f\n", masa, masa0))
cat(sprintf("C_pos = %.2f | alpha_pos = %.2f | C_neg = %.2f | alpha_neg = %.2f\n",
            f_pos$C, f_pos$alpha, f_neg$C, f_neg$alpha))
cat(sprintf("pi_pos_pa = %.3f | pi_neg_pa = %.3f | compartidos = %.3f\n",
            pi_pos_pa, pi_neg_pa, 1 - pi_pos_pa - pi_neg_pa))

# ---- tema comun ------------------------------------------------------------
tema <- theme_classic(base_size = 12) +
  theme(axis.text      = element_text(colour = "grey25"),
        axis.title     = element_text(colour = "grey15"),
        axis.line      = element_line(colour = "grey40", linewidth = 0.4),
        axis.ticks     = element_line(colour = "grey40", linewidth = 0.4),
        plot.title     = element_text(face = "bold", size = 12, hjust = 0),
        legend.position = "bottom",
        legend.title    = element_blank(),
        legend.key.height = unit(10, "pt"),
        plot.margin    = margin(6, 10, 6, 6))

guardar <- function(p, nombre, ancho, alto) {
  ggsave(file.path(SALIDA, paste0(nombre, ".png")), p,
         width = ancho, height = alto, dpi = 400, bg = "white")
  ggsave(file.path(SALIDA, paste0(nombre, ".pdf")), p,
         width = ancho, height = alto, bg = "white")
  cat("escrito:", nombre, "\n")
}

# ============================================================
# FIGURA 1 - el problema: lo que ve una distancia
# ============================================================
d_abs <- data.frame(rango = seq_len(Ntot),
                    valor = sort(abs(delta), decreasing = TRUE))

p_curva <- ggplot(d_abs, aes(rango, valor)) +
  geom_col(width = 1, fill = "grey35") +
  scale_x_continuous(expand = expansion(mult = c(0.01, 0.02))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Taxa, ranked", y = expression(group("|", Delta[j], "|"))) +
  tema

formulas <- data.frame(
  y = c(3, 2, 1),
  etiqueta = c(
    "d[Manhattan] == sum(group('|', p[1*j] - p[2*j], '|'), j, )",
    "d[Euclidean] == sqrt(sum((p[1*j] - p[2*j])^2, j, ))",
    "d['Bray-Curtis'] == sum(group('|', p[1*j] - p[2*j], '|'), j, ) / sum(group('(', p[1*j] + p[2*j], ')'), j, )"))

p_form <- ggplot(formulas, aes(0, y, label = etiqueta)) +
  geom_text(parse = TRUE, hjust = 0, size = 4.0, colour = "grey15") +
  scale_x_continuous(limits = c(0, 0.55)) +
  scale_y_continuous(limits = c(0.4, 3.6)) +
  theme_void()

fig_problem <- p_curva + p_form + plot_layout(widths = c(1, 1))
guardar(fig_problem, "fig_problem", 9, 2.9)

# ============================================================
# FIGURA 2 - las dos capas
# ============================================================
orden <- order(delta)
d_ab <- data.frame(rango = seq_len(Ntot),
                   valor = delta[orden],
                   zona  = factor(zona[orden], levels = c("neg", "neu", "pos")))

etiquetas <- c(neg = "More abundant / only in sample 2",
               neu = "Unchanged / shared by both",
               pos = "More abundant / only in sample 1")
colores   <- c(neg = COL_NEG, neu = COL_NEU, pos = COL_POS)

p_ab <- ggplot(d_ab, aes(rango, valor, fill = zona)) +
  geom_col(width = 1) +
  geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.3) +
  scale_fill_manual(values = colores, labels = etiquetas, drop = FALSE) +
  scale_x_continuous(expand = expansion(mult = c(0.01, 0.02))) +
  labs(title = "Abundance layer",
       x = expression("Taxa, ranked by " * Delta[j]),
       y = expression(Delta[j] == p[1*j] - p[2*j])) +
  tema

orden_pa <- order(pa)
d_pa <- data.frame(rango = seq_len(Ntot),
                   valor = pa[orden_pa],
                   zona  = factor(ifelse(pa[orden_pa] ==  1, "pos",
                                  ifelse(pa[orden_pa] == -1, "neg", "neu")),
                                  levels = c("neg", "neu", "pos")))

p_pa <- ggplot(d_pa, aes(rango, valor, fill = zona)) +
  geom_col(width = 1) +
  geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.3) +
  scale_fill_manual(values = colores, labels = etiquetas, drop = FALSE) +
  scale_x_continuous(expand = expansion(mult = c(0.01, 0.02))) +
  scale_y_continuous(breaks = c(-1, 0, 1)) +
  labs(title = "Presence-absence layer",
       x = "Taxa, ranked",
       y = expression(Delta[j]^{pa})) +
  tema

fig_layers <- p_ab + p_pa +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")
guardar(fig_layers, "fig_two_layers", 10, 4)

# ============================================================
# FIGURA 3 - el ajuste de las colas
# ============================================================
ajustado <- numeric(Ntot)
z_ord    <- zona[orden]
idx_neg  <- which(z_ord == "neg")          # a la izquierda, del mas negativo en adelante
idx_pos  <- which(z_ord == "pos")          # a la derecha, el mas positivo al final

r_neg <- seq_along(idx_neg)                                  # rango 1 = mas negativo
ajustado[idx_neg] <- -f_neg$C * r_neg^(-f_neg$alpha)
r_pos <- rev(seq_along(idx_pos))                             # rango 1 = mas positivo
ajustado[idx_pos] <-  f_pos$C * r_pos^(-f_pos$alpha)

d_fit <- data.frame(rango = seq_len(Ntot),
                    observado = delta[orden],
                    ajuste    = ajustado,
                    zona      = factor(z_ord, levels = c("neg", "neu", "pos")))

p_fit <- ggplot(d_fit, aes(rango)) +
  geom_line(aes(y = observado), colour = COL_OBS, linewidth = 1.6) +
  geom_line(data = subset(d_fit, zona == "neg"), aes(y = ajuste),
            colour = COL_NEG, linewidth = 0.9) +
  geom_line(data = subset(d_fit, zona == "pos"), aes(y = ajuste),
            colour = COL_POS, linewidth = 0.9) +
  geom_line(data = subset(d_fit, zona == "neu"), aes(y = ajuste),
            colour = "#2E7D32", linewidth = 1.1, linetype = "22") +
  geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.3) +
  annotate("text", x = Ntot * 0.70, y = max(delta) * 0.78, hjust = 0,
           colour = COL_POS, size = 4.1, parse = TRUE,
           label = sprintf("list(C[pos] == '%.2f', alpha[pos] == '%.2f')", f_pos$C, f_pos$alpha)) +
  annotate("text", x = Ntot * 0.06, y = min(delta) * 0.70, hjust = 0,
           colour = COL_NEG, size = 4.1, parse = TRUE,
           label = sprintf("list(C[neg] == '%.2f', alpha[neg] == '%.2f')", f_neg$C, f_neg$alpha)) +
  scale_x_continuous(expand = expansion(mult = c(0.01, 0.02))) +
  # el ajuste en el rango 1 vale C (0.41 y 0.40), muy por encima de lo observado:
  # se recorta el eje al rango de los datos para que la forma siga siendo legible
  coord_cartesian(ylim = range(delta) * 1.06) +
  labs(x = expression("Taxa, ranked by " * Delta[j]), y = expression(Delta[j])) +
  tema
guardar(p_fit, "fig_tailfit", 10, 3.4)

cat("listo\n")
