
## delta_altitud.R -- Incertidumbre de la DIFERENCIA entre altitudes, no del nivel.

## Cada muestra se corre en los dos sitios con los mismos parametros (emparejada), y beta entra explicitamente escalando kLa con la razon de presiones.

for (f in sort(list.files("R", pattern = "\\.R$", full.names = TRUE))) source(f)

set.seed(20261225); N <- 512; DIAS <- 7

lu <- function(n, a, b) exp(runif(n, log(a), log(b)))

S <- data.frame(mu_r = runif(N, 0.41, 1.4), K_I = lu(N, 0.166, 300),
  K_i = lu(N, 443, 3500), I0 = runif(N, 100, 400), k_a = runif(N, 64.7, 350),
  k_bg = lu(N, 0.01, 1), K_S = lu(N, 8.16e-6, 0.015), x_C = runif(N, 0.45, 0.6),
  K_N = lu(N, 0.149, 300), Y_NX = runif(N, 0.2, 0.3), k_d = runif(N, .0374, .0874),
  f_kla = lu(N, 0.25, 4), beta = runif(N, 0.80, 1.20))

rp <- P0_PA / p_atm(2754)

una <- function(i, h) {
  p <- caso_corregido(0.20, h = h)
  p$mu_max <- S$mu_r[i]/86400; p$K_I <- S$K_I[i]; p$K_i <- S$K_i[i]
  p$I0 <- S$I0[i]; p$k_a <- S$k_a[i]; p$k_bg <- S$k_bg[i]; p$K_S <- S$K_S[i]
  p$x_C <- S$x_C[i]; p$K_N <- S$K_N[i]; p$Y_NX <- S$Y_NX[i]; p$k_d <- S$k_d[i]/86400
  q <- caso_corregido(0.20, h = 0)
  k0 <- kla_co2_from_o2(kla_o2_akita(q$q_gas/q$area, q$d_col, q$T_K), q$T_K, q$convention)
  p$kla_fixed <- k0 * S$f_kla[i] * (if (h == 0) 1 else rp^S$beta[i])
  tail(run_pbr(p, days = DIAS)$n_net, 1) * 44.01
}

F0 <- Fh <- rep(NA_real_, N); t0 <- Sys.time()

# SCRIPT ORIGINAL - CUANDO FUNCIONABA CON UN SOLO NÚCLEO EN PARALELO
# for (i in 1:N) {
#   F0[i] <- tryCatch(una(i, 0), error = function(e) NA)
#   Fh[i] <- tryCatch(una(i, 2754), error = function(e) NA)
#   if (i %% 64 == 0) cat(sprintf("  %d/%d  %.1f min\n", i, N,
#       as.numeric(difftime(Sys.time(), t0, units = "mins")))) }

## FAA:  ESTO FUE LO REALIZADO CON IAg PARA OPTIMIZAR LOS NÚCLEOS
cat(sprintf("  %d muestras x 2 altitudes = %d corridas, %d nucleos\n", N, 2*N, nucleos()))
for (ini in seq(1, N, by = 64)) {
  idx <- ini:min(ini + 63L, N)
  F0[idx] <- reparte(idx, function(i) tryCatch(una(i, 0),    error = function(e) NA_real_))
  Fh[idx] <- reparte(idx, function(i) tryCatch(una(i, 2754), error = function(e) NA_real_))
  cat(sprintf("  %d/%d  %.1f min\n", max(idx), N,
              as.numeric(difftime(Sys.time(), t0, units = "mins")))) }


d <- data.frame(S, F0 = F0, Fh = Fh, dF = Fh - F0, rel = 100*(Fh/F0 - 1))
write.csv(d, sal("delta_altitud.csv"), row.names = FALSE)
ok <- is.finite(d$rel) & d$F0 > 0.1

cat(sprintf("\n%d muestras, %d utiles (F0 > 0.1 g)\n", N, sum(ok)))
cat("\nDIFERENCIA ABSOLUTA dF (g):\n"); print(round(quantile(d$dF[ok], c(.025,.25,.5,.75,.975)), 4))
cat("\nDIFERENCIA RELATIVA (%):\n"); print(round(quantile(d$rel[ok], c(.025,.25,.5,.75,.975)), 3))
cat(sprintf("\nmuestras con MAYOR fijacion a 2754 m: %.1f %%\n", 100*mean(d$rel[ok] > 0)))
cat(sprintf("muestras con penalizacion mayor al 1 %%: %.1f %%\n", 100*mean(d$rel[ok] < -1)))
cat(sprintf("muestras con penalizacion mayor al 5 %%: %.1f %%\n", 100*mean(d$rel[ok] < -5)))
cat("\nCORRELACION DE LA DIFERENCIA RELATIVA CON CADA PARAMETRO (Spearman):\n")
cc <- sapply(names(S), function(k) cor(S[[k]][ok], d$rel[ok], method = "spearman"))

print(round(sort(cc), 3))

cerrar_nucleos()
