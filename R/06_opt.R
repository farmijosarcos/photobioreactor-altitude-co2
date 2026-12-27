
## 06_opt.R -- Compensacion optima de la penalizacion por altitud 
## NO SE UTILIZA EN EL ARTÍCULO - PERO SI PARA LA COMPROBACIÓN
## Por defecto EF_grid = 0.1616, PPE = 2.9

## Optimización por Pareto, se podía hacer por (NLP, SLSQP) o (MILP)

# Potencia del soplante (compresion isoterma) y de la iluminacion LED
power_blower <- function(q_gas, dP = 15000, eta = 0.45) q_gas * dP / eta
power_light  <- function(I0, area, efficacy = 0.35) I0 * area / (efficacy * 1e3)

## Variante de Eq (16) Balance operativo con venteo --> Ahora está en 08_revision.R

# CO2 neto capturado en el horizonte, mol: fijado - emisiones de la red
# - CO2 comprado que se ventea (solo si la fuente es CO2 embotellado)
net_capture <- function(z, p, days = 12, EF_grid = 0.12, source = "flue") {
  p$y_in  <- z[1]
  p$m_dot <- z[2]
  p$I0    <- z[3]
  p$q_gas <- p$m_dot * R_GAS * p$T_K / (M_AIR * p_atm(p$h))
  out <- run_pbr(p, days = days)  #devuelve n_net y N-gross
  E_kWh <- (power_blower(p$q_gas) + power_light(p$I0, p$area)) *
           days * 86400 / 3.6e6
  n_fix <- tail(out$n_fix, 1)
  n_vent <- if (source == "bottled")
    tail(out$n_in, 1) - tail(out$n_fix, 1) else 0
  n_fix - EF_grid * E_kWh * 1000 / M_CO2 / 1000 - n_vent
}

## max J  s.a.  pH en rango, CO2 disuelto por debajo de inhibicion, J > 0
optimise_compensation <- function(p, days = 12, pH_lim = c(6.5, 8.5),
                                  S_inh = 20, EF_grid = 0.12,
                                  source = "flue") {
  obj <- function(z) -net_capture(z, p, days, EF_grid, source)
  gcon <- function(z) {
    pp <- p; pp$y_in <- z[1]; pp$m_dot <- z[2]; pp$I0 <- z[3]
    pp$q_gas <- pp$m_dot * R_GAS * pp$T_K / (M_AIR * p_atm(pp$h))
    o <- run_pbr(pp, days = days)
    c(min(o$pH) * -1 + pH_lim[1],      # pH >= pH_min
      max(o$pH) - pH_lim[2],           # pH <= pH_max
      max(o$S) - S_inh)                # S <= S_inh
  }
  nloptr::nloptr(
    x0 = c(p$y_in, p$m_dot, p$I0),
    eval_f = obj, eval_g_ineq = gcon,
    lb = c(4e-4, 2e-7, 20), ub = c(0.15, 2e-5, 400),
    opts = list(algorithm = "NLOPT_LN_COBYLA", xtol_rel = 1e-6, maxeval = 300))
}

## Frontera de Pareto captura-energia por epsilon-constraint
pareto_front <- function(p, eps_grid, days = 12) {
  do.call(rbind, lapply(eps_grid, function(e) {
    obj <- function(z) -net_capture(z, p, days)
    gcon <- function(z) {
      pp <- p; pp$y_in <- z[1]; pp$m_dot <- z[2]; pp$I0 <- z[3]
      pp$q_gas <- pp$m_dot * R_GAS * pp$T_K / (M_AIR * p_atm(pp$h))
      E <- (power_blower(pp$q_gas) + power_light(pp$I0, pp$area)) *
           days * 86400 / 3.6e6
      E - e
    }
    r <- nloptr::nloptr(c(p$y_in, p$m_dot, p$I0), obj, eval_g_ineq = gcon,
           lb = c(4e-4, 2e-7, 20), ub = c(0.15, 2e-5, 400),
           opts = list(algorithm = "NLOPT_LN_COBYLA", xtol_rel = 1e-5,
                       maxeval = 200))
    data.frame(E_max_kWh = e, net_mol = -r$objective,
               y_in = r$solution[1], m_dot = r$solution[2], I0 = r$solution[3])
  }))
}

