
## 04_model.R -- Modelo acoplado gas-liquido-biomasa

## Eq(12a) Fraccion molar de salida - Fase gaseosa cuasi-estacionaria y bien mezclada 
y_outlet <- function(S, kla, p) {
  Ng   <- p$q_gas * p_atm(p$h) / (R_GAS * p$T_K)
  Hdry <- h_cp(p$T_K) * (p_atm(p$h) - p_water(p$T_K))
  (Ng * p$y_in + kla * p$V_L * S) / (Ng + kla * p$V_L * Hdry)
}

## Eq(11), Eq(12), Eq(13) y Eq(14) Sistema de ecuaciones diferenciales. 
## Acumulación de biomana

pbr_rhs <- function(t, state, p) {
  X   <- max(state[["X"]],   0)
  DIC <- max(state[["DIC"]], 0)
  N   <- max(state[["N"]],   0)

  hplus <- solve_ph(DIC / 1000, p$alk / 1000, p$T_K)
  if (is.na(hplus)) hplus <- 10^(-7)
  S <- DIC * alpha_co2(hplus, p$T_K)

  kla <- if (!is.null(p$kla_fixed)) p$kla_fixed else
    kla_co2_from_o2(kla_o2_akita(p$q_gas / p$area, p$d_col, p$T_K),
                    p$T_K, p$convention)

  y_out <- y_outlet(S, kla, p)
  Cst   <- h_cp(p$T_K) * (p_atm(p$h) - p_water(p$T_K)) * y_out
  J     <- kla * (Cst - S) * p$V_L

  mu_pot <- mu_potential(X, N, p$I_now, p)
  mu     <- mu_pot * f_carbon(S, p$K_S)
  yC     <- co2_per_biomass(p$x_C)

  # CARBONO.  La captación bruta sigue a mu; la biomasa que decae por k_d devuelve su carbono al CID por respiración y mineralización, de modo que
  # la fijacion NETA es la que acumula la biomasa.  Sin este retorno el carbono de la fracción que decae desaparece del sistema.
  q_gross <- yC * max(mu, 0) * X
  q_resp  <- if (isTRUE(p$resp_return)) yC * p$k_d * X else 0
  q_net   <- q_gross - q_resp

  Ng <- p$q_gas * p_atm(p$h) / (R_GAS * p$T_K)

  # NITRÓGENO: la captacion sigue al crecimiento bruto y no se devuelve.
  # La asimetria con el carbono es fisica, no numerica: la respiracion libera CO2 al instante, de modo que el carbono si vuelve al CID, pero
  # no excreta nitrato, y la biomasa que decae no se mineraliza a nitrato
  
  # Cuidado: Ligarlo al crecimiento neto haria que el cultivo devolviese nitrato cada noche, c
  dN <- if (isTRUE(p$n_balance)) -p$Y_NX * max(mu, 0) * X * 1000 else 0

  list(c(X       = (mu - p$k_d) * X,   ## Eq (11)
         DIC     = J / p$V_L - q_net,  ## Eq (12)
         N       = dN,                 ## Eq (13)
         n_in    = Ng * p$y_in,
         n_out   = Ng * y_out,
         n_gross = q_gross * p$V_L,
         n_net   = q_net   * p$V_L,
         E_ph    = p$A_T * p$I_now * 1e-6),      # mol de fotones entregados
       S = S, pH = -log10(hplus), y_out = y_out, kla = kla,
       eta = 1 - y_out / p$y_in, mu = mu * 86400, mu_pot = mu_pot * 86400,
       J = J, Cst = Cst, I_now = p$I_now,
       Da_pot = yC * mu_pot * X / (kla * Cst))  ## Eq (14)
}

## Integracion por tramos de fotoperiodo.  
# La conmutacion de la luz es una discontinuidad: se reinicia el integrador en cada una en vez.
run_pbr <- function(p, days = 7, dt_h = 0.25) {   # Para 7 días
  on  <- p$t_ph / 24
  brk <- if (on >= 1) seq(0, days, by = 1) else
         sort(unique(c(seq(0, days, by = 1), (0:(days - 1)) + on)))
  brk <- brk[brk <= days]
  y <- c(X = p$X0, DIC = p$DIC0, N = p$N0,
         n_in = 0, n_out = 0, n_gross = 0, n_net = 0, E_ph = 0)
  res <- NULL
  for (k in seq_len(length(brk) - 1)) {
    t0 <- brk[k]; t1 <- brk[k + 1]
    pk <- p
    pk$I_now <- if (on >= 1 || ((t0 + t1) / 2) %% 1 < on) p$I0 else 0
    tt <- seq(t0 * 86400, t1 * 86400, by = dt_h * 3600)
    if (tail(tt, 1) < t1 * 86400) tt <- c(tt, t1 * 86400)
    o <- as.data.frame(deSolve::lsoda(y, tt, pbr_rhs, pk,      ## lsoda avisa de una integración truncada con un WARNING, 
                                      rtol = 1e-8, atol = 1e-12,
                                      maxsteps = 50000))
    if (abs(o$time[nrow(o)] - t1 * 86400) > 1e-6)
      stop(sprintf("integracion truncada en t = %.0f s de %.0f",
                   o$time[nrow(o)], t1 * 86400))
    y   <- unlist(o[nrow(o), names(y)])
    res <- rbind(res, if (k == 1) o else o[-1, ])
  }
  res$day <- res$time / 86400
  res
}

## Verificación 1: cierre del balance de carbono en fase gaseosa y liquida
carbon_balance <- function(out, p) {
  n_in  <- tail(out$n_in, 1);  n_out <- tail(out$n_out, 1)
  n_net <- tail(out$n_net, 1); n_gro <- tail(out$n_gross, 1)
  dDIC  <- (tail(out$DIC, 1) - out$DIC[1]) * p$V_L
  resid <- n_in - n_out - n_net - dDIC
## Verificación 2: la fijacion neta debe igualar el carbono acumulado en la biomasa. (cuando kd falla)
  c_bio <- (tail(out$X, 1) - out$X[1]) * p$V_L * co2_per_biomass(p$x_C)
  c(entra_mol = n_in, sale_mol = n_out, bruta_mol = n_gro, neta_mol = n_net,
    delta_CID_mol = dDIC, residuo_mol = resid,
    error_rel_pct = 100 * resid / max(n_in, 1e-12),
    C_biomasa_mol = c_bio, desajuste_biomasa_pct = 100 * (n_net - c_bio) /
      max(abs(c_bio), 1e-12))
}
