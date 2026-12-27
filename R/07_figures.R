
## 07_figures.R -- Las dos figuras del manuscrito.  Requiere ggplot2.
## Ancho de columna de CET: 15.5 cm.  Texto minimo 7 pt a ese ancho.

CET_ANCHO_CM <- 15.5
COL_CET <- c("#1b5e7a", "#2e8b57", "#c47a1e", "#a33b3b")

tema_cet <- function(base = 8) {
  ggplot2::theme_classic(base_size = base) + ggplot2::theme(
    axis.text  = ggplot2::element_text(size = base - 1, colour = "grey20"),
    axis.title = ggplot2::element_text(size = base, colour = "black"),
    plot.title = ggplot2::element_text(size = base, hjust = 0, face = "plain"),
    legend.text = ggplot2::element_text(size = base - 1),
    legend.title = ggplot2::element_blank(),
    legend.key.height = ggplot2::unit(8, "pt"),
    legend.key.width  = ggplot2::unit(14, "pt"),
    legend.position = "bottom",
    legend.margin = ggplot2::margin(t = -5),
    strip.background = ggplot2::element_blank(),
    strip.text = ggplot2::element_text(size = base, hjust = 0),
    plot.margin = ggplot2::margin(2, 6, 2, 2))
}

## Barrido del mapa de regimenes, camara de 16 L.  Se cachea en disco porque
## son 32 integraciones y la figura se redibuja a menudo.
barrido_regimenes <- function(archivo = sal("mapa_regimenes_fino.csv"), dias = 7) {
  if (file.exists(archivo)) return(read.csv(archivo))
  ys <- c(0.0004, 0.001, 0.002, 0.003, 0.004, 0.005, 0.0075, 0.010, 0.0125,
          0.015, 0.0175, 0.020, 0.025, 0.030, 0.040, 0.050)
  m <- do.call(rbind, lapply(ys, function(y) {
    a <- run_pbr(caso_corregido(0.20, h = 0,    y_in = y), days = dias)
    b <- run_pbr(caso_corregido(0.20, h = 2754, y_in = y), days = dias)
    data.frame(y = y, mar = tail(a$n_net,1)*44.01, alt = tail(b$n_net,1)*44.01,
               Da = max(b$Da_pot[b$I_now > 0])) }))
  m$dif_g <- m$alt - m$mar; m$pen <- 100*(1 - m$alt/m$mar)
  write.csv(m, archivo, row.names = FALSE); m
}

## LA FIGURA QUE SE ESTÁ USANDO EN LA VERSIÓN 3
##   (a) factor de altitud                -> la tesis
##   (b) CO2 disuelto a 2754 m            -> transitorio, minimos de Monod
##   (c) penalizacion frente a Da         -> donde la cancelacion deja de bastar
##   (d) distribucion de la diferencia    -> cuanto vale la cifra del titular
## ---------------------------------------------------------------------------
figura_paper <- function(archivo = sal("figura1.png"), dias = 7) {
  library(ggplot2)
  et <- c("4.0 L", "9.0 L", "16.0 L")

  ## (a) factor de altitud 
  hs <- seq(0, 4000, by = 20)
  f <- do.call(rbind, lapply(c(0.80, 1.00, 1.10), function(b)
    data.frame(h = hs, y = phi_exact(hs, b), s = sprintf("%.2f", b))))
  f <- rbind(f, data.frame(h = hs, y = phi_exact(hs, 0), s = "vol."))
  rot <- do.call(rbind, lapply(split(f, f$s), function(d)
    data.frame(h = 4000, y = d$y[nrow(d)],
               lab = if (d$s[1] == "vol.") "constant volumetric" else paste0("\u03b2 = ", d$s[1]),
               s = d$s[1])))
  pa <- ggplot(f, aes(h, y, colour = s)) +
    geom_vline(xintercept = 2754, colour = "grey80", linewidth = .3) +
    geom_line(linewidth = .6) +
    geom_text(data = transform(rot, vj = c(1.5, -0.7, -0.7, -0.7)),
              aes(x = h, y = y, label = lab, colour = s, vjust = vj),
              size = 2.3, hjust = 1, show.legend = FALSE) +
    annotate("text", x = 2754, y = 0.60, label = "2754 m", size = 2.2,
             colour = "grey45", hjust = -0.1) +
    scale_colour_manual(values = setNames(COL_CET[c(2,1,3,4)],
      c("0.80", "1.00", "1.10", "vol."))) +
    coord_cartesian(ylim = c(0.58, 1.09)) +
    labs(x = "Altitude (m)", y = expression(Phi~"(-)"),
         title = "(a) Maximum transfer capacity ratio") +
    tema_cet() + theme(legend.position = "none")

  ## (b) CO2 disuelto 
  dc <- c(0.10, 0.15, 0.20); tr <- NULL
  for (j in 1:3) {
    o <- run_pbr(caso_corregido(dc[j], h = 2754), days = dias)
    tr <- rbind(tr, data.frame(day = o$day, s = et[j], S = 1000*o$S, Cst = 1000*o$Cst))
  }
  tr$s <- factor(tr$s, levels = et)
  fin <- do.call(rbind, lapply(split(tr, tr$s), function(d) d[which.max(d$day), ]))
  osc <- data.frame(xmin = (0:(dias-1)) + 16/24, xmax = (0:(dias-1)) + 1)
  umb <- 1000*0.99*8.37e-3/0.01
  pb <- ggplot(tr, aes(day, S, colour = s)) +
    geom_rect(data = osc, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
              inherit.aes = FALSE, fill = "grey93") +
    geom_hline(yintercept = max(tr$Cst), colour = "grey55", linetype = "22", linewidth = .4) +
    geom_hline(yintercept = umb, colour = "grey55", linewidth = .3) +
    geom_line(linewidth = .5) +
    geom_text(data = transform(fin, yl = c(430, 270, 110)),
              aes(x = 6.9, y = yl, label = s, colour = s),
              size = 2.3, hjust = 1, show.legend = FALSE) +
    scale_colour_manual(values = COL_CET[1:3]) +
    annotate("text", x = dias, y = max(tr$Cst), label = "C* of the feed gas", size = 2.2,
             colour = "grey45", hjust = 1, vjust = -0.4) +
    annotate("text", x = 0.15, y = umb, label = "Monod = 0.99", size = 2.2,
             colour = "grey45", hjust = 0, vjust = -0.4) +
    coord_cartesian(ylim = c(0, 1560)) +
    labs(x = "Time (d)", y = expression("Dissolved CO2 (mmol m"^-3*")"),
         title = "(b) Dissolved CO2 at 2754 m") +
    tema_cet() + theme(legend.position = "none")

  ## (c) penalizacion frente a Da 
  ## Eq(15): la cota 0.941 es el criterio de suficiencia ya evaluado para
  ## alpha = 0.95 con lambda = 0.205 y r = 0.173.  Ningun modulo la calcula:
  ## se obtiene en analisis_v3.R, seccion 6.  En el manuscrito es la Eq(5).
  m <- barrido_regimenes(); mm <- m[m$mar > 0.5, ]
  cam <- data.frame(Da = c(0.205, 0.361, 0.527), pen = c(0.382, 0.364, 0.348), s = et)
  cam$s <- factor(cam$s, levels = et)
  pc <- ggplot(mm, aes(Da, pen)) +
    geom_vline(xintercept = 0.941, colour = "grey80", linewidth = .3) +
    geom_line(colour = "grey35", linewidth = .6) +
    geom_point(colour = "grey35", size = .7) +
    geom_point(data = cam, aes(Da, pen, colour = s), size = 1.8, show.legend = FALSE) +
    annotate("text", x = 0.941, y = 4.3, label = "Eq(5) bound, 95 %", size = 2.2,
             colour = "grey45", hjust = -0.08) +
    annotate("segment", x = 0.30, xend = 0.50, y = 1.35, yend = 0.52,
             colour = "grey55", linewidth = .3,
             arrow = grid::arrow(length = grid::unit(2.6, "pt"), type = "closed")) +
    annotate("text", x = 0.27, y = 1.4, label = "the three chambers", size = 2.2,
             colour = "grey45", hjust = 0.3, vjust = 0) +
    scale_colour_manual(values = COL_CET[1:3]) +
    scale_x_log10(breaks = c(0.2, 0.5, 1, 2, 5), limits = c(0.17, 7.5)) +
    coord_cartesian(ylim = c(0, 4.9)) +
    labs(x = expression("Da"[pot]~"(-)"), y = "Altitude penalty (%)",
         title = "(c) Where altitude costs") +
    tema_cet() + theme(legend.position = "none")

  ## (d) distribucion emparejada de la diferencia 
  d <- read.csv(sal("delta_altitud.csv"))
  d <- d[is.finite(d$rel) & d$F0 > 0.1, ]
  q <- quantile(d$rel, c(.025, .5, .975))
  pd <- ggplot(d, aes(rel)) +
    geom_histogram(binwidth = 0.4, fill = "grey78", colour = "white", linewidth = .2) +
    geom_vline(xintercept = 0, colour = "grey35", linewidth = .35) +
    geom_vline(xintercept = q[2], colour = COL_CET[4], linewidth = .55) +
    geom_vline(xintercept = q[c(1,3)], colour = COL_CET[4], linetype = "22", linewidth = .4) +
    annotate("text", x = q[2], y = Inf, label = "median\n-0.51 %", size = 2.2,
             colour = COL_CET[4], hjust = 1.08, vjust = 1.2) +
    annotate("text", x = q[1], y = Inf, label = "2.5 %", size = 2.2,
             colour = COL_CET[4], hjust = -0.15, vjust = 1.2) +
    annotate("text", x = 2.6, y = Inf, label = "altitude\nhelps: 12.6 %", size = 2.2,
             colour = "grey35", hjust = 1, vjust = 1.2) +
    coord_cartesian(xlim = c(-9, 3)) +
    labs(x = "Difference in net fixation at 2754 m (%)", y = "Samples",
         title = "(d) Paired Monte Carlo, 509 samples") +
    tema_cet() + theme(legend.position = "none")

  png(archivo, width = CET_ANCHO_CM, height = 10.2, units = "cm", res = 400)
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(2, 2)))
  print(pa, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
  print(pb, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 2))
  print(pc, vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 1))
  print(pd, vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 2))
  invisible(dev.off())
  archivo
}

