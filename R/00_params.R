
## 00_params.R -- Conjunto de parámetros del caso de estudio DIPI-077.

## Directorio de Salida
SALIDA <- "Resultados"
dir.create(SALIDA, showWarnings = FALSE, recursive = TRUE)
sal <- function(...) file.path(SALIDA, ...)

## CLAVES DE PROCEDENCIA
##   [lit]  valor publicado, con cita
##   [ope]  condición de operación fijada por el equipo del prototipo
##   [geo]  geometría medida del prototipo
##   [ing]  hipótesis de ingeniería (no medida, no citada)

base_params <- function(h = 2754, T_C = 20, y_in = 0.05, D = 0.10,
                        basis = "mass") {
  T_K  <- T_C + 273.15
  area <- pi * D^2 / 4
  p <- list(
    ## --- condiciones de operación y geometría ----------------------------
    h      = h,          # [ope] m s.n.m., Riobamba
    T_K    = T_K,        # [ope] K, termostatizado
    y_in   = y_in,       # [ope] mol/mol CO2 en el gas de entrada
    m_dot  = 2.0e-6,     # [ope] kg/s de gas aspersado
    basis  = basis,
    d_col  = D,          # [geo] m, diámetro interno
    H_L    = 0.509,      # [geo] m, altura de líquido
    area   = area,       # m2, sección transversal
    V_L    = area * 0.509,
    A_T    = pi * D * 0.509,   # [geo] m2, area lateral iluminada
    R_col  = D / 2,
    ## --- estado inicial ---------------------------------------------------
    X0     = 0.05,       # [ope] kg/m3 de biomasa seca
    DIC0   = 2.0,        # [ope] mol/m3 de carbono inorgánico total
    alk    = 2.0,        # [ing] eq/m3 de alcalinidad no carbonatada, constante
    N0     = 1094,       # [ope] g/m3 de nitrato.  BG-11: 1.5 g/L NaNO3.
                         #  f/2 (75 mg/L NaNO3) daria 54.71 g/m3: ver Tabla 2.
    ## --- iluminacion -------------------------------------------------------
    I0     = 250,        # [ope] umol m-2 s-1 en la pared
    t_ph   = 16,         # [ope] h/d de fotoperiodo
    ## --- cinetica de crecimiento ------------------------------------------
    ##  mu_max, K_I, K_i, temperaturas cardinales: Wane et al. (2024), doi 10.3390/app142210580
    mu_max = 0.6516 / 86400,   # [lit] s-1  (0.6516 d-1)
    K_I    = 124.1,            # [lit] umol m-2 s-1
    K_i    = 2399.6,           # [lit] umol m-2 s-1  (óptimo en 545.7)
    T_min  = 5, T_opt = 26, T_max = 40,   # [lit] degC
    ##  k_d, k_a, K_N, Y_NX: Kuhfuss et al. (2022), doi 10.1007/s00449-021-02627-2
    k_d    = 0.0026 / 3600,    # [lit] s-1  (0.0026 1/h)
    k_a    = 227,              # [lit] m2/kg, coeficiente másico de absorción
    K_N    = 149,              # [lit] g/m3 de nitrato = 0.149 g/L.  
                               #       La Tabla 5  de Kuhfuss et al. dice mg/L, pero es una errata <-- OJO
    Y_NX   = 0.245,            # [lit] kg nitrato / kg biomasa
    ##  K_S: Yuvraj y Padmanabhan (2017), doi 10.1007/s13205-017-0778-6
    K_S    = 8.37e-3,          # [lit] mol/m3 de CO2 acuoso
    ##  x_C: Chisti (2007), doi 10.1016/j.biotechadv.2007.02.001
    x_C    = 0.54,             # [lit] kg C / kg biomasa
    k_bg   = 0.10,             # [ing] m-1, extinción del medio sin células
    ## --- transferencia de materia ------------------------------------------
    convention = "penetration", kla_fixed = NULL,
    ## --- energía ------------------------------------------------------------
    PPE    = 2.1,              # [lit] umol/J, eficacia fotonica del LED
    EF     = 0.1616,           # [lit] kg CO2-eq/kWh, ARCONEL Ecuador 2024
    eta_bl = 0.35              # [ing] rendimiento isotérmico del soplador
  )
 
## Eq(6) Caudal volumétrico a flujo másico constante 
  p$q_gas <- if (basis == "mass")
    p$m_dot * R_GAS * T_K / (M_AIR * p_atm(h)) else 1.0e-6
  p$L <- D   # espesor óptico de la aproximación plana (modelo original)
  p
}
