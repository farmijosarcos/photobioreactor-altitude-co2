
## 01_thermo.R -- Propiedades fisicoquímicas del sistema gas-liquido
## Unidades SI: Pa, K, m, s, mol, m^3, kg.

P0_PA <- 101325              # presión estándar a nivel del mar, Pa
R_GAS <- 8.314462618         # constante universal de los gases, J mol-1 K-1
M_AIR <- 0.0289647           # masa molar del aire seco, kg mol-1
M_CO2 <- 0.0440095           # kg mol-1
M_C   <- 0.0120107           # kg mol-1
T_REF <- 298.15              # temperatura de referencia de Henry, K

## Eq(1) Atmósfera Estándar Internacional (ISO 2533:1975), Pa
p_atm <- function(h) P0_PA * (1 - 2.25577e-5 * h)^5.25588

# Presión de vapor de saturación del agua, Buck (1981), Pa
p_water <- function(T_K) {
  t <- T_K - 273.15
  611.21 * exp((18.678 - t / 234.5) * (t / (257.14 + t)))
}

## Eq(2) Presión parcial de CO2 en base seca, en gas aspersado saturado de agua
p_partial <- function(y, h, T_K) (p_atm(h) - p_water(T_K)) * y

## Eq(3) Solubilidad de Henry H_cp, Sander (2023), mol m-3 Pa-1
HCP_REF <- c(CO2 = 3.3e-4, O2 = 1.2e-5)
HCP_B   <- c(CO2 = 2400,   O2 = 1500)      # -d ln(H)/d(1/T), K

h_cp <- function(T_K, gas = "CO2") {
  unname(HCP_REF[[gas]] * exp(HCP_B[[gas]] * (1 / T_K - 1 / T_REF)))
}

# Aplicación de Eq(3) Concentración de equilibrio en fase liquida, mol m-3
c_star <- function(y, h, T_K, gas = "CO2") h_cp(T_K, gas) * p_partial(y, h, T_K)

# Difusividad molecular en agua, m2 s-1 (Versteeg y van Swaaij, 1988)
d_aq <- function(T_K, gas = "CO2") {
  switch(gas,
         CO2 = 2.35e-6 * exp(-2119 / T_K),
         O2  = 4.20e-6 * exp(-2177 / T_K),
         stop("gas debe ser CO2 u O2"))
}

# Constantes de disociación del ácido carbónico en agua dulce Plummer y Busenberg (1982)
pk1 <- function(T_K) 356.3094 + 0.06091964 * T_K - 21834.37 / T_K -
                     126.8339 * log10(T_K) + 1684915 / T_K^2
pk2 <- function(T_K) 107.8871 + 0.03252849 * T_K - 5151.79 / T_K -
                     38.92561 * log10(T_K) + 563713.9 / T_K^2
pkw <- function(T_K) 4471 / T_K + 0.017053 * T_K - 6.0846   # Harned y Owen (1958)

k1 <- function(T_K) 10^(-pk1(T_K))
k2 <- function(T_K) 10^(-pk2(T_K))
kw <- function(T_K) 10^(-pkw(T_K))

## Eq(4) Fracción del carbono inorgánico disuelto presente como CO2 acuoso
alpha_co2 <- function(hplus, T_K) {
  K1 <- k1(T_K); K2 <- k2(T_K)
  hplus^2 / (hplus^2 + K1 * hplus + K1 * K2)
}
## Eq(4) Balance de cargas
solve_ph <- function(dic_molL, alk_eqL, T_K) {  # Cuidado: Se resuelve en escala de pH, no de [H+].
  K1 <- k1(T_K); K2 <- k2(T_K); Kw <- kw(T_K)
  g <- function(ph) { h <- 10^(-ph)             # [H+] en mol L-1 a partir de CID (mol L-1) y alcalinidad (eq L-1)
    dic_molL * (K1 * h + 2 * K1 * K2) / (h^2 + K1 * h + K1 * K2) +
      Kw / h - h - alk_eqL }
  tryCatch(10^(-uniroot(g, c(1, 12), tol = 1e-12)$root),
           error = function(e) NA_real_)
}

