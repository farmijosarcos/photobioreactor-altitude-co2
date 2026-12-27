
## 02_hydro.R -- Hidrodinámica y transferencia de masa bajo presión reducida

## Eq(5) en párrafo: correlacion de columna de burbujas para el kLa de O2, Akita y Yoshida (1974), doi 10.1021/i260049a016)
kla_o2_akita <- function(u_G, d_col, T_K, rho_L = 998, mu_L = 1.0e-3,
                         sigma = 0.0728, g = 9.81) {
  D  <- d_aq(T_K, "O2")
  Sc <- mu_L / (rho_L * D)
  Bo <- g * d_col^2 * rho_L / sigma
  Ga <- g * d_col^3 * rho_L^2 / mu_L^2
  e  <- eps_gas(u_G, d_col, rho_L, mu_L, sigma, g)
  0.6 * (D / d_col^2) * Sc^0.5 * Bo^0.62 * Ga^0.31 * e^1.1
}

# Forma potencial simple usada para el escalamiento analitico por altitud
kla_power <- function(u_G, C_corr, n) C_corr * u_G^n

## Eq(5) Conversión del coeficiente de O2 a CO2 
# "penetration": kLa_CO2 = sqrt(D_CO2/D_O2) kLa_O2  (teoria de penetracion) <-- Usar
# "forero":      kLa_CO2 = sqrt(D_O2/D_CO2) kLa_O2  (según CET2293039) <-- Errata 
kla_co2_from_o2 <- function(kla_o2, T_K, convention = "penetration") {
  r <- d_aq(T_K, "CO2") / d_aq(T_K, "O2")
  switch(convention,
         penetration = sqrt(r) * kla_o2,
         forero      = sqrt(1 / r) * kla_o2,
         stop("convencion desconocida"))  # FAA: Forcé una selección hasta comprobar
}

## Eq(6) Velocidad superficial de gas a partir de un flujo másico
u_gas_from_mass <- function(m_dot, h, T_K, area, M_G = M_AIR) {
  m_dot * R_GAS * T_K / (M_G * p_atm(h) * area)
}
u_gas_from_volume <- function(q_vol, area) q_vol / area

# Retencion de gas, correlacion de Akita y Yoshida (1974)
eps_gas <- function(u_G, d_col, rho_L = 998, mu_L = 1.0e-3,
                    sigma = 0.0728, g = 9.81) {
  Bo <- g * d_col^2 * rho_L / sigma
  Ga <- g * d_col^3 * rho_L^2 / mu_L^2
  Fr <- u_G / sqrt(g * d_col)
  pmin(0.2 * Bo^(1/8) * Ga^(1/12) * Fr, 0.4)
}

# Aproximación de gas seco del factor de altitud sin presión de vapor  
##          basis = "volumetric": u_G fijo, kLa invariante.
##          basis = "mass": u_G ~ 1/P, kLa ~ P^-n, Phi = (P/P0)^(1-n)
phi_altitude <- function(h, n = 0.7, basis = "mass") {
  r <- p_atm(h) / P0_PA
  switch(basis,
         mass       = r^(1 - n),
         volumetric = r,
         stop("basis debe ser mass o volumetric"))
}

## ---------------------------------------------------------------------------
## FAA: Hay varias alternativas no usadas 
##  Rollbusch et al.(2015), doi 10.1016/j.ces.2014.11.061
##  Besagni et al. (2018), doi 10.3390/chemengineering2020013) Beta = 1.
##  Akita y Yoshida (1974), doi 10.1021/i260049a016 n = 1.10##
##  Schumpe, recogido por Besagni et al.
##    kla_o2_schumpe <- function(u_G, mu_eff = 1.0e-3, K = 0.063) K * u_G^0.82 * mu_eff^(-0.39)
##    kla_o2_beta <- function(u_G, alpha = 0.467, beta = 0.82) alpha * u_G^beta
##  Chisti (1989) 
##    kla_o2_chisti <- function(u_G, eps) 0.349 * u_G^0.837 * (1 + eps)^(-1)
## ---------------------------------------------------------------------------

# Biomasa a la que la demanda iguala a la oferta 
critical_biomass <- function(kla, y, h, T_K, mu, x_C = 0.50) {
  kla * c_star(y, h, T_K) / ((x_C / M_C) * mu)
}
