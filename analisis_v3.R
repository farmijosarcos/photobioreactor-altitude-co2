#!/usr/bin/env Rscript
## ===========================================================================
## analisis_v3.R -- Reproduce los analisis anadidos en la tercera version del
## manuscrito CET, en respuesta a la segunda ronda de revisiones.
##
## Uso:  Rscript analisis_v3.R
## Tiempo: unos dos minutos.  La sensibilidad va aparte: Rscript sobol_v3.R
##
## Cada seccion corresponde a una tabla o a un parrafo del articulo o del
## material suplementario, y se indica cual entre parentesis: primero la
## seccion del manuscrito, despues la del suplementario (numeracion S1-S19).
## ===========================================================================

for (f in sort(list.files("R", pattern = "\\.R$", full.names = TRUE))) source(f)
tit <- function(x) cat("\n", strrep("=", 74), "\n", x, "\n", strrep("=", 74), "\n", sep = "")
Ds <- c(0.10, 0.15, 0.20)
N_F2 <- 54.7                    # nivel de nitrato del f/2, g m-3
EF   <- 0.1616                  # factor de emision de la red, kg CO2-eq kWh-1
DIAS <- 7

## ---------------------------------------------------------------------------
tit("1. ALCALINIDAD INICIAL  (Secciones 2.1 y 4.4; S4)")
## ---------------------------------------------------------------------------
cat("  valor usado por caso_corregido():", caso_corregido(0.10)$alk0, "eq m-3\n\n")
for (a0 in c(2.0, 2.2)) {
  h <- solve_ph(2.0 / 1000, a0 / 1000, 293.15); S <- 2.0 * alpha_co2(h, 293.15)
  cat(sprintf("  A_T0 = %.1f  ->  pH0 = %.3f   S0 = %6.2f mmol m-3   f_C = %.4f\n",
              a0, -log10(h), 1000 * S, S / (8.37e-3 + S)))
}
cat("\n  Fijacion neta a 7 d con cada alcalinidad:\n")
for (D in Ds) {
  n <- sapply(c(2.0, 2.2), function(a0)
    tail(run_pbr(caso_corregido(D, alk0 = a0, alk = a0), days = DIAS)$n_net, 1) * 44.01)
  cat(sprintf("    D = %.2f   2.0: %.4f g   2.2: %.4f g   dif %+.2f %%\n",
              D, n[1], n[2], 100 * (n[1] / n[2] - 1)))
}

## ---------------------------------------------------------------------------
tit("2. CIERRE DE NITROGENO: el pool detritico  (Seccion 2.2; S18)")
## ---------------------------------------------------------------------------
## La captacion sigue al crecimiento BRUTO y la biomasa se acumula al NETO, de
## modo que el nitrogeno asimilado excede al contenido en la biomasa en pie por
## el cociente bruto/neto.  Ese sumidero debe declararse.
for (D in Ds) {
  p <- caso_corregido(D); o <- run_pbr(p, days = DIAS)
  asim <- (p$N0 - tail(o$N, 1)) * p$V_L
  pie  <- (tail(o$X, 1) - p$X0) * p$Y_NX * 1000 * p$V_L
  cat(sprintf("  D = %.2f  asimilado %.4f g   en biomasa %.4f g   detritico %.4f g (%.1f %%)\n",
              D, asim, pie, asim - pie, 100 * (asim - pie) / asim))
}

## ---------------------------------------------------------------------------
tit("3. POTENCIA NEUMATICA Y ETA INTEGRADA  (Secciones 2.3 y 4.3; S11)")
## ---------------------------------------------------------------------------
for (D in Ds) {
  p <- caso_corregido(D); uG <- p$q_gas / p$area; o <- run_pbr(p, days = DIAS)
  ult <- max(which(o$I_now > 0))        # fin del ultimo periodo ILUMINADO
  alim <- tail(o$n_in, 1) * 44.01; sale <- tail(o$n_out, 1) * 44.01
  neta <- tail(o$n_net, 1) * 44.01
  dCID <- (tail(o$DIC, 1) - o$DIC[1]) * p$V_L * 44.01
  cat(sprintf("  D=%.2f  rho g u_G = %5.2f W m-3 | alimentado %.2f g | eta paso simple %.2f %% | eta integrada %.2f %% | neta/alimentado %.2f %% | dCID %+.3f g\n",
              D, 998 * 9.81 * uG, alim, 100 * o$eta[ult],
              100 * (1 - sale / alim), 100 * neta / alim, dCID))
}
cat(sprintf("\n  agitador: 2.0e-4 a 9.8e-4 W m-3  ->  separacion de %.1f a %.1f ordenes\n",
            log10(0.725 / 9.8e-4), log10(2.901 / 2.0e-4)))

## ---------------------------------------------------------------------------
tit("4. SOPLANTE Y LIMITE FISICO DE LA EFICACIA FOTONICA  (Seccion 4.3; S11)")
## ---------------------------------------------------------------------------
## 1 mol de fotones a 660 nm = 181.3 kJ  ->  5.52 umol/J;  a 450 nm  ->  3.76
for (D in Ds) {
  p <- caso_corregido(D); o <- run_pbr(p, days = DIAS)
  nm <- tail(o$n_net, 1); E_ph <- tail(o$E_ph, 1)
  cat(sprintf("  D = %.2f   requerimiento fotonico %.1f mol/mol\n", D, E_ph / nm))
  for (ppe in c(2.9, 3.8, 5.52)) {
    E_led <- E_ph * 1e6 / ppe / 3.6e6
    r_real <- (E_led + 2.0   * DIAS * 24 / 1000) * EF * 1000 / (nm * 44.01)
    r_idl  <- (E_led + 0.0112 * DIAS * 24 / 1000) * EF * 1000 / (nm * 44.01)
    cat(sprintf("      PPE %.2f umol/J   soplante real %6.1f   soplante ideal %6.1f\n",
                ppe, r_real, r_idl))
  }
  cat(sprintf("      potencia auxiliar maxima para el equilibrio: %.1f mW\n",
              1000 * nm * 44.01 / (DIAS * 24 * EF)))
}

## ---------------------------------------------------------------------------
tit("5. POR QUE LA PENALIZACION POR ALTITUD BAJA CON EL DIAMETRO  (Seccion 4.2; S8)")
## ---------------------------------------------------------------------------
## Con kLa congelado la penalizacion SUBE con el diametro, como predicen los dos
## mecanismos que invoca el articulo.  Lo que invierte el orden es la mitad
## cinetica de la Ec(7): a caudal masico constante kLa sube un 44.9 % a 2754 m,
## y esa ganancia vale mas donde mayor es el Damkohler.
for (D in Ds) {
  p0 <- caso_corregido(D, h = 0)
  kb <- kla_co2_from_o2(kla_o2_akita(p0$q_gas / p0$area, p0$d_col, p0$T_K),
                        p0$T_K, p0$convention)
  lib <- sapply(c(0, 2754), function(hh)
    tail(run_pbr(caso_corregido(D, h = hh), days = DIAS)$n_net, 1))
  cong <- sapply(c(0, 2754), function(hh)
    tail(run_pbr(caso_corregido(D, h = hh, kla_fixed = kb), days = DIAS)$n_net, 1))
  bru <- sapply(c(0, 2754), function(hh)
    tail(run_pbr(caso_corregido(D, h = hh), days = DIAS)$n_gross, 1))
  cat(sprintf("  D = %.2f   kLa libre %+.3f %%   kLa congelado %+.3f %%   sobre la bruta %+.3f %%\n",
              D, 100*(lib[2]/lib[1]-1), 100*(cong[2]/cong[1]-1), 100*(bru[2]/bru[1]-1)))
}
cat(sprintf("\n  u_G sube x%.3f y kLa x%.3f a 2754 m con beta = 1.10\n",
            P0_PA/p_atm(2754), (P0_PA/p_atm(2754))^1.10))

## ---------------------------------------------------------------------------
tit("6. MARGEN DE SUFICIENCIA DE CARBONO FRENTE A kLa  (Seccion 4.2; S15)")
## ---------------------------------------------------------------------------
## Aqui kLa se escala sobre su valor a 2754 m, de modo que el multiplicador 1.00
## ES el caso base de la Tabla 2.  Esta seccion mide el margen de la conclusion
## sobre suficiencia de carbono, no el efecto de la altitud: esa cifra se da una
## sola vez, en la seccion 5, y con otra convencion.
kla_inc <- NULL
for (D in Ds) {
  p0 <- caso_corregido(D)
  kb <- kla_co2_from_o2(kla_o2_akita(p0$q_gas/p0$area, p0$d_col, p0$T_K), p0$T_K, p0$convention)
  for (m in c(0.10, 0.25, 0.50, 1, 2, 5)) {
    o  <- run_pbr(caso_corregido(D, kla_fixed = kb*m), days = DIAS)
    luz <- o$I_now > 0
    kla_inc <- rbind(kla_inc, data.frame(D = D, mult = m,
      kla = kb*m, neta = tail(o$n_net,1)*44.01, Da = max(o$Da_pot[luz]),
      monod_min = monod_ventana(o, p0)[["min"]]))
    cat(sprintf("  D=%.2f  kLa x%.2f  neta %.3f g  Da %.3f  Monod min %.3f\n",
        D, m, tail(o$n_net,1)*44.01, max(o$Da_pot[luz]),
        monod_ventana(o, p0)[["min"]]))
  }
}
write.csv(kla_inc, sal("kla_incertidumbre.csv"), row.names = FALSE)

## ---------------------------------------------------------------------------
tit("7. INCERTIDUMBRE DE k_d  (Seccion 4.4; S15)")
## ---------------------------------------------------------------------------
## Kuhfuss et al. (2022), Tabla 6: 0.0026 h-1 con CV del 20 %.  Se barre +-2 CV.
kd_inc <- NULL
for (D in Ds) {
  base <- tail(run_pbr(caso_corregido(D), days = DIAS)$n_net, 1) * 44.01
  for (kd in c(0.0374, 0.0499, 0.0624, 0.0749, 0.0874)) {
    n <- tail(run_pbr(caso_corregido(D, k_d = kd/86400), days = DIAS)$n_net, 1) * 44.01
    kd_inc <- rbind(kd_inc, data.frame(D = D, k_d = kd, neta = n,
                                       base = base, var_pct = 100*(n/base-1)))
    cat(sprintf("  D=%.2f  k_d %.4f d-1  neta %.3f g  (%+.1f %%)\n", D, kd, n, 100*(n/base-1)))
  }
}
write.csv(kd_inc, sal("kd_incertidumbre.csv"), row.names = FALSE)

## ---------------------------------------------------------------------------
tit("8. K_N SOBRE TODA LA AMBIGUEDAD DE SU FUENTE  (Seccion 4.4; S16)")
## ---------------------------------------------------------------------------
## El cociente neto no es robusto porque el denominador tiende a cero.  La
## diferencia absoluta y el cociente bruto si lo son.
cat(sprintf("%8s %7s %7s %9s %9s %9s %9s %9s\n",
            "K_N", "f_N B11", "f_N f/2", "bruta B", "bruta f", "neta B", "neta f", "dif (g)"))
kn_amb <- NULL
for (kn in c(0.149, 1, 10, 20, 70, 149, 210, 300)) {
  ob <- run_pbr(caso_corregido(0.10, K_N = kn), days = DIAS)
  of <- run_pbr(caso_corregido(0.10, K_N = kn, N0 = N_F2), days = DIAS)
  nb <- tail(ob$n_net,1)*44.01; nf <- tail(of$n_net,1)*44.01
  kn_amb <- rbind(kn_amb, data.frame(K_N = kn,
    fN_BG11 = 1094/(kn+1094), fN_f2 = N_F2/(kn+N_F2),
    bruta_BG11 = tail(ob$n_gross,1)*44.01, bruta_f2 = tail(of$n_gross,1)*44.01,
    neta_BG11 = nb, neta_f2 = nf, dif_g = nb - nf,
    cociente_neto = nb/nf, cociente_bruto = tail(ob$n_gross,1)/tail(of$n_gross,1)))
  cat(sprintf("%8.3f %7.4f %7.4f %9.3f %9.3f %9.3f %9.3f %9.3f\n", kn,
              1094/(kn+1094), N_F2/(kn+N_F2),
              tail(ob$n_gross,1)*44.01, tail(of$n_gross,1)*44.01, nb, nf, nb - nf))
}
write.csv(kn_amb, sal("kn_ambiguedad.csv"), row.names = FALSE)

## ---------------------------------------------------------------------------
tit("9. MAPA DE REGIMENES: altitud x fraccion de CO2, 16 L  (Figura 1c; S10)")
## ---------------------------------------------------------------------------
for (y in c(0.0004, 0.005, 0.01, 0.02, 0.05)) {
  n0 <- tail(run_pbr(caso_corregido(0.20, h = 0, y_in = y), days = DIAS)$n_net, 1) * 44.01
  o0 <- run_pbr(caso_corregido(0.20, h = 0, y_in = y), days = DIAS)
  cat(sprintf("  y = %.4f   neta a nivel del mar %8.4f g   Da %7.3f\n",
              y, n0, max(o0$Da_pot[o0$I_now > 0])))
  for (hh in c(2754, 4000)) {
    n <- tail(run_pbr(caso_corregido(0.20, h = hh, y_in = y), days = DIAS)$n_net, 1) * 44.01
    cat(sprintf("      a %4d m: %8.4f g  (%+.2f %%)%s\n", hh, n, 100*(n/n0 - 1),
                if (n0 < 0) "   [sin sentido: el cultivo es fuente neta]" else ""))
  }
}

## ---------------------------------------------------------------------------
tit("10. ROBUSTEZ BAJO CONJUNTOS DE PARAMETROS PUBLICADOS  (Seccion 4.2; S17)")
## ---------------------------------------------------------------------------
## El termino luminico de Kuhfuss no es el de Aiba sin normalizar que se usa
## aqui, de modo que el traslado no es exacto.  Lo que la tabla muestra es que
## el REGIMEN, y no los numeros, es lo que hay que reportar.
esc <- list(`Esteves 2024`        = list(mu = 0.41,  KI = 0.166, ka = 283),
            `Wane 2024 (base)`    = list(mu = 0.948, KI = 124.1, ka = 283),
            `Wane con k_a Kuhfuss`= list(mu = 0.948, KI = 124.1, ka = 227),
            `Kuhfuss 2022 T6`     = list(mu = 3.12,  KI = 96,    ka = 227),
            `Kuhfuss 2022 T5`     = list(mu = 3.24,  KI = 96,    ka = 227))
robus <- NULL
for (nm in names(esc)) {
  e <- esc[[nm]]
  p <- caso_corregido(0.20, mu_max = e$mu/86400, K_I = e$KI, k_a = e$ka)
  o <- run_pbr(p, days = DIAS); luz <- o$I_now > 0
  n0 <- tail(run_pbr(caso_corregido(0.20, h = 0, mu_max = e$mu/86400, K_I = e$KI,
                                    k_a = e$ka), days = DIAS)$n_net, 1)
  E <- tail(o$E_ph,1)*1e6/2.9/3.6e6 + 2.0*DIAS*24/1000
  robus <- rbind(robus, data.frame(conjunto = nm, mu_max = e$mu, K_I = e$KI, k_a = e$ka,
    Da = max(o$Da_pot[luz]), monod_min = monod_ventana(o, p)[["min"]],
    neta = tail(o$n_net,1)*44.01, emision_fijacion = E*EF*1000/(tail(o$n_net,1)*44.01),
    altitud_pct = 100*(tail(o$n_net,1)/n0 - 1)))
  cat(sprintf("  %-22s Da %6.3f  Monod min %.3f  neta %7.3f g  emision/fijacion %6.1f  altitud %+.2f %%\n",
      nm, max(o$Da_pot[luz]), monod_ventana(o, p)[["min"]],
      tail(o$n_net,1)*44.01, E*EF*1000/(tail(o$n_net,1)*44.01),
      100*(tail(o$n_net,1)/n0 - 1)))
}
write.csv(robus, sal("robustez_parametros.csv"), row.names = FALSE)

## ---------------------------------------------------------------------------
tit("11. PRUEBA PREDICTIVA DE LA EC(15)  (Seccion 2.3; S9)")
## ---------------------------------------------------------------------------
## Compara la prediccion de la Ec(15) con el minimo realizado del termino de
## Monod, fuera del transitorio de llenado (3/kLa).  Las cotas son la Ec(15) ya
## evaluada con lambda = 0.205 y r = 0.173: 0.941 para alpha = 0.95 y 0.384 para
## alpha = 0.99.  Un caso cuyo transitorio excede el lote no es puntuable.
COTA95 <- 0.941; COTA99 <- 0.384
caso_ec15 <- function(et, p) {
  o   <- run_pbr(p, days = DIAS)
  luz <- o$I_now > 0
  Da  <- max(o$Da_pot[luz])
  w   <- ventana_util(o)
  fC  <- o$S / (p$K_S + o$S)
  fmin <- if (any(w)) min(fC[w]) else NA_real_
  data.frame(caso = et, Da = Da, fmin = fmin,
             t95 = if (any(w)) mean(fC[w] > 0.95) else NA_real_,
             t99 = if (any(w)) mean(fC[w] > 0.99) else NA_real_,
             neta = tail(o$n_net, 1) * 44.01,
             pred95 = Da <= COTA95, real95 = if (any(w)) fmin >= 0.95 else NA,
             pred99 = Da <= COTA99, real99 = if (any(w)) fmin >= 0.99 else NA)
}
ec15 <- NULL
for (D in Ds) {
  p0 <- caso_corregido(D)
  kb <- kla_co2_from_o2(kla_o2_akita(p0$q_gas/p0$area, p0$d_col, p0$T_K), p0$T_K, p0$convention)
  for (m in c(0.10, 0.25, 0.50, 1, 2, 5))
    ec15 <- rbind(ec15, caso_ec15(sprintf("D%.2f kLa x%.2f", D, m),
                                  caso_corregido(D, kla_fixed = kb*m)))
}
for (y in c(0.0010, 0.0020, 0.0050, 0.0075, 0.0100, 0.0125, 0.0150, 0.0200, 0.0300, 0.0500))
  ec15 <- rbind(ec15, caso_ec15(sprintf("D0.20 y=%.4f", y), caso_corregido(0.20, y_in = y)))
write.csv(ec15, sal("prueba_ec15.csv"), row.names = FALSE)
for (i in seq_len(nrow(ec15)))
  cat(sprintf("  %-18s Da %7.3f  Monod min %s  pred95 %-5s real95 %-5s  pred99 %-5s real99 %s\n",
      ec15$caso[i], ec15$Da[i],
      if (is.na(ec15$fmin[i])) "    NA" else sprintf("%6.4f", ec15$fmin[i]),
      ec15$pred95[i], ec15$real95[i], ec15$pred99[i], ec15$real99[i]))
pu <- ec15[!is.na(ec15$real95), ]
cat(sprintf("\n  %d casos puntuables de %d\n", nrow(pu), nrow(ec15)))
for (a in c("95", "99")) {
  pr <- pu[[paste0("pred", a)]]; re <- pu[[paste0("real", a)]]
  cat(sprintf("  alpha = 0.%s -> correctos %d/%d, falsos positivos %d, conservadores %d\n",
              a, sum(pr == re), nrow(pu), sum(pr & !re), sum(!pr & re)))
}

tit("FIN")
