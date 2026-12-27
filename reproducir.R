#!/usr/bin/env Rscript
## ===========================================================================
## reproducir.R -- Reproduce todos los resultados del manuscrito CET
## "Modelling Altitude-Dependent CO2 Mass Transfer and the Operational Carbon
##  Balance of Microalgal Photobioreactors".  Proyecto DIPI-077, ESPOCH.
##
## Uso:  Rscript reproducir.R           (todo menos la sensibilidad)
##       Rscript reproducir.R figuras   
##
## La sensibilidad va aparte porque tarda ~1 h:  Rscript sobol_revision.R
##
## Requiere: R >= 4.0 y los paquetes deSolve y sensitivity.  Las figuras requieren ggplot2.
## Tiempo de ejecucion sin figuras: < 1 min
## ===========================================================================

for (f in sort(list.files("R", pattern = "\\.R$", full.names = TRUE))) source(f)
hacer_figuras <- "figuras" %in% commandArgs(trailingOnly = TRUE)

ok <- function(etiqueta, obtenido, esperado, tol = 2e-3) {
  rel <- abs(obtenido / esperado - 1)
  cat(sprintf("  %-34s %12.4f  esperado %10.4f   %s\n", etiqueta, obtenido,
              esperado, if (rel < tol) "OK" else sprintf("DIFIERE (%.2f %%)",
                                                         100 * rel)))
  invisible(rel < tol)
}
titulo <- function(x) cat("\n", strrep("=", 74), "\n", x, "\n",
                          strrep("=", 74), "\n", sep = "")

## ---------------------------------------------------------------------------
titulo("1. VERIFICACION: reproduccion del caso enviado a revision (4.0 L)")
## ---------------------------------------------------------------------------
p0 <- caso_publicado(0.10); o0 <- run_pbr(p0, days = 7)
ok("biomasa final (kg m-3)", tail(o0$X, 1),               0.400073)
ok("profundidad optica tau (-)", (283*tail(o0$X,1)+0.1)*0.05, 5.6660)
ok("irradiancia media (umol m-2 s-1)",
   i_average(250, tail(o0$X,1), 0.05, 283, 0.1, "plane"), 43.970)
ok("pH final", tail(o0$pH, 1),                            6.7670)
ok("eta (%)", 100*tail(o0$eta, 1),                        5.4380)
ok("CO2 fijado bruto (g)", tail(o0$n_gross, 1)*44.01,     3.4502)
cat("\n  Desajuste entre fijacion neta y carbono en biomasa, caso publicado:",
    sprintf("%.2f %%\n", carbon_balance(o0, p0)[["desajuste_biomasa_pct"]]))
cat("  (ese 24.6 % es el defecto que corrige devolver el carbono de k_d)\n")

## ---------------------------------------------------------------------------
titulo("2. EFECTO DE CADA CORRECCION, camara de 4.0 L, a 7 d")
## ---------------------------------------------------------------------------
escalera <- list(
 "0 publicado"                     = caso_publicado(0.10),
 "1 + carbono de k_d devuelto"     = {p<-caso_publicado(0.10); p$resp_return<-TRUE; p},
 "2 + fotoperiodo 16 h"            = {p<-caso_publicado(0.10); p$resp_return<-TRUE
                                      p$t_ph<-16; p},
 "3 + geometria cilindrica"        = {p<-caso_publicado(0.10); p$resp_return<-TRUE
                                      p$t_ph<-16; p$geom<-"cyl"; p},
 "4 + tasa integrada en el radio"  = {p<-caso_publicado(0.10); p$resp_return<-TRUE
                                      p$t_ph<-16; p$geom<-"cyl"
                                      p$light_avg<-"int"; p},
 "5 + balance de nitrogeno"        = {p<-caso_publicado(0.10); p$resp_return<-TRUE
                                      p$t_ph<-16; p$geom<-"cyl"
                                      p$light_avg<-"int"; p$n_balance<-TRUE; p},
 "6 + alcalinidad acoplada"        = {p<-caso_publicado(0.10); p$resp_return<-TRUE
                                      p$t_ph<-16; p$geom<-"cyl"
                                      p$light_avg<-"int"; p$n_balance<-TRUE
                                      p$alk_coupled<-TRUE; p},
 "7 + PPE citada"                  = caso_corregido(0.10))
esc <- do.call(rbind, lapply(names(escalera), function(nm) {
  r <- ficha(escalera[[nm]])[, c("X","bruta","neta","E","emit","razon","desaj_bio")]
  cbind(paso = nm, r) }))
print(format(esc, digits = 4), row.names = FALSE)
cat("\n  La energia del paso 0 corresponde a 24 h de luz.  El manuscrito",
    "\n  enviado cobraba 16 h mientras el crecimiento corria a 24 h.\n")
cat("  Los pasos se comparan todos a 7 d, que es el lote del manuscrito.\n")

## ---------------------------------------------------------------------------
titulo("3. MODELO CORREGIDO: las tres camaras a 2754 m, lote de 7 d, BG-11")
## ---------------------------------------------------------------------------
DIAS <- 7     # lote del manuscrito; con K_N = 149 g m-3 el nitrato ya no se agota
R <- do.call(rbind, lapply(c(0.10, 0.15, 0.20),
                           function(D) ficha(caso_corregido(D), days = DIAS)))
print(format(R[, c("D","V_L","kla","X","tau","Da","eta","pH")], digits = 4),
      row.names = FALSE)
cat("\n")
print(format(R[, c("D","bruta","neta","P_led","E","emit","razon","req")],
             digits = 4), row.names = FALSE)
cat("\n  bruta/neta:", sprintf("%.3f ", R$bruta/R$neta), "\n")
cat("  cierre del balance de carbono (%):", sprintf("%.1e ", R$err_C), "\n")
cat("  desajuste neta vs biomasa (%):   ", sprintf("%.1e ", R$desaj_bio), "\n")
write.csv(R, sal("camaras_revision.csv"), row.names = FALSE)

## ---------------------------------------------------------------------------
titulo("4. FACTOR DE ALTITUD: efecto de la presion de vapor")
## ---------------------------------------------------------------------------
cat(sprintf("  %-32s %10s %10s\n", "base", "gas seco", "con vapor"))
for (b in c(0, 0.50, 0.80, 1.00, 1.10, 1.20))
  cat(sprintf("  %-32s %10.4f %10.4f\n",
      if (b == 0) "b = 0.00 (caudal volumetrico)" else sprintf("b = %.2f", b),
      phi_altitude(2754, b, "mass"), phi_exact(2754, b)))
cat(sprintf("\n  correccion por vapor, constante en b: %.5f (%.2f %%)\n",
    phi_exact(2754,1)/phi_altitude(2754,1,"mass"),
    100*(phi_exact(2754,1)/phi_altitude(2754,1,"mass") - 1)))
cat(sprintf("  cancelacion exacta en b* = %.4f (sin vapor seria 1.0000)\n",
    uniroot(function(b) phi_exact(2754, b) - 1, c(0, 3), tol = 1e-12)$root))

## ---------------------------------------------------------------------------
titulo("5. BARRIDO DE ALTITUD: CO2 neto fijado (g)")
## ---------------------------------------------------------------------------
alturas <- c(0, 2500, 2754, 3000, 3500)
B <- sapply(c(0.10,0.15,0.20), function(D)
       sapply(alturas, function(h) ficha(caso_corregido(D, h=h), days=DIAS)$neta))
dimnames(B) <- list(paste0(alturas, " m"), c("4.0 L","9.0 L","16.0 L"))
print(round(B, 4))
cat("\n  cambio respecto al nivel del mar (%)\n")
print(round(100*(sweep(B, 2, B[1,], "/") - 1), 3))
write.csv(B, sal("altitud_revision.csv"))

## ---------------------------------------------------------------------------
titulo("5.bis EL MEDIO DECIDE: f/2 frente a BG-11")
## ---------------------------------------------------------------------------
## K_N = 149 g m-3 de nitrato.  La tabla 5 de Kuhfuss et al. (2022) imprime
## mg L-1, pero el texto da 0.15 g L-1 y la tabla suplementaria de datos un
## valor inicial de 0.14 g L-1 con cotas 0.5S y 1.5S: la unidad es gramos.
N_F2  <- 54.7                      # f/2  : 880 uM NaNO3
N_B11 <- base_params()$N0          # BG-11: 1.5 g/L NaNO3
KN    <- base_params()$K_N
cat(sprintf("  K_N = %.0f g m-3   f_N inicial: f/2 %.4f   BG-11 %.4f\n\n",
            KN, N_F2/(KN+N_F2), N_B11/(KN+N_B11)))
M <- do.call(rbind, lapply(c(0.10, 0.15, 0.20), function(D)
  do.call(rbind, lapply(list(list("f/2", N_F2), list("BG-11", N_B11)), function(m) {
    r <- ficha(caso_corregido(D, N0 = m[[2]]), days = DIAS)
    data.frame(medio = m[[1]], D = D, X = r$X,
               consumido_pct = 100*(m[[2]] - r$N)/m[[2]],
               neta_g = r$neta, razon = r$razon) }))))
print(format(M, digits = 4), row.names = FALSE)
cat(sprintf("\n  Ningun medio agota el nitrato en %d d: la limitacion es de TASA.\n", DIAS))
cat(sprintf("  BG-11 multiplica la fijacion neta por %.1f frente a f/2.\n",
            mean(M$neta_g[M$medio == "BG-11"] / M$neta_g[M$medio == "f/2"])))

## ---------------------------------------------------------------------------
titulo("6. REGIMEN DE LIMITACION POR CARBONO")
## ---------------------------------------------------------------------------
for (a in c(0.90, 0.95, 0.99))
  cat(sprintf("  S_crit para alpha = %.2f : %.4f mol m-3 = %.1f mmol m-3\n",
              a, s_crit(a), 1000*s_crit(a)))
cat("\n  Termino de Monod sobre CO2 disuelto, solo horas de luz:\n")
for (i in 1:3)
  cat(sprintf("    D = %.2f m  minimo fuera del transitorio %.4f  |  >0.99 en %.1f %% de las horas\n",
              R$D[i], R$fC_min[i], R$fC_p99[i]))
N0R <- base_params()$N0
cat(sprintf("\n  nitrato consumido en %d d, BG-11 (%%): %s\n", DIAS,
    paste(sprintf("%.1f", 100*(N0R-R$N)/N0R), collapse = " ")))

## ---------------------------------------------------------------------------
titulo("7. BALANCE OPERATIVO DE CARBONO")
## ---------------------------------------------------------------------------
E_bl <- 2.0 * DIAS * 24 / 1000
cat(sprintf("  emision del soplante solo: %.2f g CO2-eq en el lote\n",
            E_bl * 0.1616 * 1000))
for (i in 1:3)
  cat(sprintf("    D = %.2f m  con la luz GRATIS la razon seria %.1f  |  EF de equilibrio %.3f g/kWh  |  productividad de equilibrio %.3f g L-1 d-1 frente a %.4f lograda\n",
      R$D[i], E_bl*0.1616*1000/R$neta[i], 1000*R$neta[i]/(R$E[i]*1000),
      R$prod_eq[i], R$prod[i]))

if (hacer_figuras) {
  titulo("8. FIGURAS")
  cat("  ", figura_paper(), "\n  ")
}
titulo(sprintf("FIN.  Tablas guardadas en %s", sal("")))
