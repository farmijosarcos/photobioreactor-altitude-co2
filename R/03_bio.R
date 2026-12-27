
## 03_bio.R -- Cierre cinético 
## TODOS SON CITAS - PARA NUEVO ARTÍCULO SERÁ POR MEDICIÓN

## Nodos de Gauss-Legendre en [0,1] por Golub-Welsch
.gl_cache <- new.env(parent = emptyenv())
gauss_legendre01 <- function(n = 48) {
  key <- as.character(n)
  if (!is.null(.gl_cache[[key]])) return(.gl_cache[[key]])
  i <- seq_len(n - 1); b <- i / sqrt(4 * i^2 - 1)
  J <- matrix(0, n, n); J[cbind(i, i + 1)] <- b; J[cbind(i + 1, i)] <- b
  e <- eigen(J, symmetric = TRUE)
  x <- rev(e$values); w <- rev(2 * e$vectors[1, ]^2)
  out <- list(x = (x + 1) / 2, w = w / 2)
  .gl_cache[[key]] <- out
  out
}

## Irradiancia media en el volumen. (Parte de la Eq8)
##   geom = "plane": Lambert-Beer unidimensional sobre un espesor Lref -> placa plana
##   geom = "cyl"  : media ponderada por volumen en un cilindro de radio
##                   Lref con iluminacion periferica y atenuacion radial,
##                   Ibar = 2 I0 (tau - 1 + e^-tau)/tau^2
i_average <- function(I0, X, Lref, k_a, k_bg = 0, geom = "cyl") {
  tau <- (k_a * X + k_bg) * Lref
  if (geom == "plane")
    ifelse(tau < 1e-9, I0, I0 * (1 - exp(-tau)) / tau)
  else
    ifelse(tau < 1e-9, I0, 2 * I0 * (tau - 1 + exp(-tau)) / tau^2)
}

## Inhibicion por luz, Aiba (1982).  Maximo en sqrt(K_I K_i), es el integrando de la Eq9
f_light <- function(Ibar, K_I, K_i) Ibar / (K_I + Ibar + Ibar^2 / K_i)

## Eq(9) Media volumetrica de f_light sobre el radio, en lugar de f_light(Ibar).
## Cuidado: f_light es no lineal, por eso la media
f_light_mean <- function(I0, X, R, k_a, k_bg, K_I, K_i, n = 12) {
  kappa <- k_a * X + k_bg
  if (kappa * R < 1e-9) return(f_light(I0, K_I, K_i))
  gl <- gauss_legendre01(n)
  r  <- gl$x * R                      
  w  <- gl$w * 2 * gl$x               
  ## Eq(8) Campo radial: I(r) = I0 exp[-tau (1 - r/R)],  tau = (k_a X + k_0) R
  sum(w * f_light(I0 * exp(-kappa * (R - r)), K_I, K_i))
}


## Eq (10a) Modelo de temperaturas cardinales con inflexion, Rosso et al. (1993)
f_temp <- function(T_C, T_min, T_opt, T_max) {
  num <- (T_C - T_max) * (T_C - T_min)^2
  den <- (T_opt - T_min) * ((T_opt - T_min) * (T_C - T_opt) -
          (T_opt - T_max) * (T_opt + T_min - 2 * T_C))
  out <- num / den
  ifelse(T_C <= T_min | T_C >= T_max | den == 0, 0, pmax(0, pmin(1, out)))
}

## Factor lumínico efectivo según la opcion de promediado
light_factor <- function(X, I_now, p) {
  if (I_now <= 0) return(0)
  if (identical(p$light_avg, "mean")) {
    Lref <- if (identical(p$geom, "plane")) p$L else p$R_col
    f_light(i_average(I_now, X, Lref, p$k_a, p$k_bg, p$geom), p$K_I, p$K_i)
  } else {
    f_light_mean(I_now, X, p$R_col, p$k_a, p$k_bg, p$K_I, p$K_i)
  }
}

## Eq(10) Velocidad especifica de crecimiento.
# Limitacion por carbono (Monod sobre CO2 acuoso) --> Se supone no limitación
f_carbon <- function(S, K_S) S / (K_S + S)

# Limitacion por nitrogeno (Monod sobre nitrato)
f_nitrogen <- function(N, K_N) N / (K_N + N)

## mu
mu_potential <- function(X, N, I_now, p) {  # Esta es la Eq(10) sin el carbono
  p$mu_max * light_factor(X, I_now, p) *
    f_temp(p$T_K - 273.15, p$T_min, p$T_opt, p$T_max) *
    (if (isTRUE(p$n_balance)) f_nitrogen(N, p$K_N) else 1)
}
mu_specific <- function(X, S, N, I_now, p)  # Esta el al Eq(10) completa
  mu_potential(X, N, I_now, p) * f_carbon(S, p$K_S)

#### CO2 fijado por unidad de biomasa formada, mol CO2 kg-1 biomasa
co2_per_biomass <- function(x_C) x_C / M_C
