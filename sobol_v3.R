
## sobol_v3.R -- Sensibilidad de la tercera version.

## Salida analizada: CO2 NETO fijado en 7 d, camara de 16 L, medio BG-11.

for (f in sort(list.files("R", pattern = "\\.R$", full.names = TRUE))) source(f)

ESPEC <- list(
  mu_r  = list(lo = 0.41,    hi = 1.40,  esc = "unif", base = 0.948,
               fuente = "Esteves 2024 (0.41) a por encima de Wane 2024 (0.948)"),
  K_I   = list(lo = 0.166,   hi = 300,   esc = "log",  base = 124.1,
               fuente = "Esteves 2024 (0.166) a por encima de Wane 2024 (124.1)"),
  K_i   = list(lo = 443,     hi = 3500,  esc = "log",  base = 2400,
               fuente = "Esteves 2024 a por encima de Wane 2024 (2400)"),
  I0    = list(lo = 100,     hi = 400,   esc = "unif", base = 250,
               fuente = "ventana de consigna del equipo"),
  k_a   = list(lo = 64.7,    hi = 350,   esc = "unif", base = 283,
               fuente = "Huesemann (64.7), Kuhfuss 2022 (227), Kim 2015 (283)"),
  k_bg  = list(lo = 0.01,    hi = 1.00,  esc = "log",  base = 0.10,
               fuente = "sin valor publicado: dos ordenes alrededor del supuesto"),
  K_S   = list(lo = 8.16e-6, hi = 1.5e-2,esc = "log",  base = 8.37e-3,
               fuente = "Watson 2023 / Flanagan 2026 a por encima de Yuvraj 2017"),
  x_C   = list(lo = 0.45,    hi = 0.60,  esc = "unif", base = 0.54,
               fuente = "contenido de carbono de microalgas, Chisti 2007"),
  K_N   = list(lo = 0.149,   hi = 300,   esc = "log",  base = 149,
               fuente = "ambiguedad COMPLETA de Kuhfuss 2022: Tabla 5 en mg/L, texto y lista de simbolos en g/L"),
  Y_NX  = list(lo = 0.20,    hi = 0.30,  esc = "unif", base = 0.245,
               fuente = "Kuhfuss 2022, 0.245 g/g con dispersion"),
  k_d   = list(lo = 0.0374,  hi = 0.0874,esc = "unif", base = 0.0624,
               fuente = "Kuhfuss 2022 Tabla 6: 0.0026 h-1 con CV 20 %, +-2 CV"),
  f_kla = list(lo = 0.25,    hi = 4.00,  esc = "log",  base = 1.00,
               fuente = "extrapolacion de Akita y Yoshida: factor 4 arriba y abajo")
)

GRUPOS <- list(
  `crecimiento y luz`      = c("mu_r", "K_I", "K_i"),
  `atenuacion optica`      = c("k_a", "k_bg"),
  `nitrogeno`              = c("K_N", "Y_NX"),
  `suministro de carbono`  = c("K_S", "f_kla"),
  `decaimiento`            = c("k_d"),
  `estequiometria`         = c("x_C"),
  `irradiancia de consigna`= c("I0")
)

MU_R <- 0.948 / 86400; TCARD <- c(8, 23.3, 35)
D_SA <- 0.20

base_sa <- function() {
  p <- base_params(h = 2754, D = D_SA)
  p$alk0 <- 2.2; p$alk <- 2.2; p$mu_max <- MU_R
  p$T_min <- TCARD[1]; p$T_opt <- TCARD[2]; p$T_max <- TCARD[3]
  p$geom <- "cyl"; p$light_avg <- "int"; p$t_ph <- 16
  p$n_balance <- TRUE; p$resp_return <- TRUE; p$alk_coupled <- TRUE
  p$k_a <- 283; p$PPE <- 2.9; p$P_blower <- 2.0
  p
}
P0 <- base_sa()
KLA0 <- kla_co2_from_o2(kla_o2_akita(P0$q_gas / P0$area, P0$d_col, P0$T_K),
                        P0$T_K, P0$convention)

## Envoltura idempotente de la alcalinidad (como en 08_revision.R)
if (!exists(".rhs_sa")) { .rhs_sa <- pbr_rhs
  pbr_rhs <- function(t, state, p) {
    if (isTRUE(p$alk_coupled))
      p$alk <- p$alk0 + max(p$N0 - max(state[["N"]], 0), 0) / 62.004
    .rhs_sa(t, state, p) } }

modelo_sa <- function(v) {
  p <- P0
  p$mu_max <- v[["mu_r"]] / 86400
  p$K_I <- v[["K_I"]]; p$K_i <- v[["K_i"]]; p$I0 <- v[["I0"]]
  p$k_a <- v[["k_a"]]; p$k_bg <- v[["k_bg"]]
  p$K_S <- v[["K_S"]]; p$x_C <- v[["x_C"]]
  p$K_N <- v[["K_N"]]; p$Y_NX <- v[["Y_NX"]]
  p$k_d <- v[["k_d"]] / 86400
  p$kla_fixed <- KLA0 * v[["f_kla"]]
  o <- tryCatch(run_pbr(p, days = 7), error = function(e) NULL)
  if (is.null(o)) return(NA_real_)
  tail(o$n_net, 1) * 44.01
}

## Muestreo: uniforme o log-uniforme segun la especificacion
mapea <- function(U) {
  out <- U
  for (j in seq_along(ESPEC)) {
    e <- ESPEC[[j]]
    out[, j] <- if (identical(e$esc, "log"))
      exp(log(e$lo) + U[, j] * (log(e$hi) - log(e$lo)))
    else e$lo + U[, j] * (e$hi - e$lo)
  }
  colnames(out) <- names(ESPEC); out
}

## Estimadores de Jansen sobre las primeras n filas (subconjunto anidado)
jansen <- function(fA, fB, fAB, n) {
  a <- fA[seq_len(n)]; b <- fB[seq_len(n)]; ab <- fAB[seq_len(n)]
  V <- var(c(a, b), na.rm = TRUE)
  dT <- (a - ab)^2; d1 <- (b - ab)^2
  c(S1 = (V - sum(d1, na.rm = TRUE) / (2 * sum(!is.na(d1)))) / V,
    ST = sum(dT, na.rm = TRUE) / (2 * sum(!is.na(dT))) / V)
}
boot_ic <- function(fA, fB, fAB, n, B = 400, seed = 7) {
  set.seed(seed)
  m <- replicate(B, { j <- sample(n, n, TRUE); jansen(fA[j], fB[j], fAB[j], n) })
  q <- function(v) if (all(!is.finite(v))) c(NA, NA) else
         unname(quantile(v[is.finite(v)], c(0.025, 0.975)))
  c(S1_lo = q(m["S1", ])[1], S1_hi = q(m["S1", ])[2],
    ST_lo = q(m["ST", ])[1], ST_hi = q(m["ST", ])[2])
}

correr <- function(N, seed = 11, Ns = NULL, boot = 400) {
  k <- length(ESPEC); nm <- names(ESPEC)
  if (is.null(Ns)) Ns <- N
  set.seed(seed)
  A <- mapea(matrix(runif(N * k), N, k))
  B <- mapea(matrix(runif(N * k), N, k))
  tot <- 2*N + N*k + N*length(GRUPOS)
  cat(sprintf("\n=== SENSIBILIDAD DE SOBOL ===\n  N = %d   subconjuntos anidados: %s\n  %d evaluaciones del modelo, %d nucleos\n  arranque: %s\n\n",
              N, paste(Ns, collapse = ", "), tot, nucleos(), format(Sys.time(), "%H:%M")))
  inicia_avance(tot)
  t0 <- Sys.time()
  fA <- reparte_filas(A, modelo_sa, "base A")
  fB <- reparte_filas(B, modelo_sa, "base B")
  cat(sprintf("  base: %d corridas en %.1f min, %d fallos\n", 2 * N,
              as.numeric(difftime(Sys.time(), t0, units = "mins")),
              sum(is.na(fA)) + sum(is.na(fB))))

  fAB <- matrix(NA_real_, N, k, dimnames = list(NULL, nm))
  for (i in seq_len(k)) {
    AB <- A; AB[, i] <- B[, i]
    fAB[, i] <- reparte_filas(AB, modelo_sa, sprintf("%s (%d/%d)", nm[i], i, k))
    cat(sprintf("  %-6s listo (%d/%d)\n", nm[i], i, k))
  }
  fABg <- matrix(NA_real_, N, length(GRUPOS), dimnames = list(NULL, names(GRUPOS)))
  for (g in seq_along(GRUPOS)) {
    AB <- A; for (cn in GRUPOS[[g]]) AB[, cn] <- B[, cn]
    fABg[, g] <- reparte_filas(AB, modelo_sa, sprintf("grupo %d/%d", g, length(GRUPOS)))
    cat(sprintf("  grupo %-24s listo\n", names(GRUPOS)[g]))
  }

  ind <- do.call(rbind, lapply(Ns, function(n) do.call(rbind, lapply(nm, function(p) {
    j <- jansen(fA, fB, fAB[, p], n); ic <- boot_ic(fA, fB, fAB[, p], n, boot)
    data.frame(N = n, parametro = p, S1 = j[["S1"]], ST = j[["ST"]],
               S1_lo = ic[[1]], S1_hi = ic[[2]], ST_lo = ic[[3]], ST_hi = ic[[4]],
               rango = sprintf("%.3g a %.3g (%s)", ESPEC[[p]]$lo, ESPEC[[p]]$hi,
                               ESPEC[[p]]$esc),
               base_en_rango_pct = 100 * (if (identical(ESPEC[[p]]$esc, "log"))
                 (log(ESPEC[[p]]$base) - log(ESPEC[[p]]$lo)) /
                   (log(ESPEC[[p]]$hi) - log(ESPEC[[p]]$lo)) else
                 (ESPEC[[p]]$base - ESPEC[[p]]$lo) / (ESPEC[[p]]$hi - ESPEC[[p]]$lo)),
               fuente = ESPEC[[p]]$fuente, row.names = NULL) }))))

  gr <- do.call(rbind, lapply(names(GRUPOS), function(g) {
    j <- jansen(fA, fB, fABg[, g], N); ic <- boot_ic(fA, fB, fABg[, g], N, boot)
    data.frame(grupo = g, miembros = paste(GRUPOS[[g]], collapse = ", "),
               S1 = j[["S1"]], ST = j[["ST"]], S1_lo = ic[[1]], S1_hi = ic[[2]],
               ST_lo = ic[[3]], ST_hi = ic[[4]], row.names = NULL) }))
  list(ind = ind, grupos = gr, fA = fA, fB = fB,
       fallos = sum(is.na(fA)) + sum(is.na(fB)) + sum(is.na(fAB)) + sum(is.na(fABg)),
       evals = 2 * N + N * k + N * length(GRUPOS))
}

## -- FAA:  Esta parte está hecha con OpenIA para optimizar los núcleos
## N de la corrida.  Terminal: Rscript sobol_v3.R [N].  Desde RStudio, define
## N_SOBOL antes de source().  En cualquier otro caso 2048: nunca se salta.
.arg <- suppressWarnings(as.integer(commandArgs(trailingOnly = TRUE)[1]))
N_SA <- if (exists("N_SOBOL")) suppressWarnings(as.integer(N_SOBOL)) else
        if (!is.na(.arg)) .arg else 2048L
if (is.na(N_SA) || N_SA < 1L) N_SA <- 2048L
{
  Ns_SA <- sort(unique(c(512L, 1024L, N_SA))); Ns_SA <- Ns_SA[Ns_SA <= N_SA]
  if (!length(Ns_SA)) Ns_SA <- N_SA
  res <- correr(N = N_SA, seed = 11, Ns = Ns_SA, boot = 400)
  suf <- if (N_SA == 2048L) "" else sprintf("_N%d", N_SA)
  write.csv(res$ind,    sal(sprintf("sobol_v3_individuales%s.csv", suf)), row.names = FALSE)
  write.csv(res$grupos, sal(sprintf("sobol_v3_grupos%s.csv", suf)),       row.names = FALSE)
  cat(sprintf("\n%d evaluaciones, %d fallos\n", res$evals, res$fallos))
  cat("\nINDICES INDIVIDUALES (N mayor):\n")
  u <- res$ind[res$ind$N == max(res$ind$N), c("parametro", "S1", "ST")]
  print(round(u[order(-u$ST), -1], 3), row.names = FALSE)
  cat(sprintf("\n  suma S1 = %.3f\n", sum(u$S1, na.rm = TRUE)))
  cat("\nINDICES DE GRUPO:\n")
  print(round(res$grupos[order(-res$grupos$ST), c("S1", "ST")], 3), row.names = FALSE)
  cat(sprintf("  suma S1 sobre grupos = %.3f\n", sum(res$grupos$S1, na.rm = TRUE)))
  cerrar_nucleos()
}
