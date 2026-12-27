
## 08_revision.R -- Configuraciones del caso de estudio y utilidades de reporte.
## Se carga despues de 04_model.R porque envuelve pbr_rhs.

## Eq(7) Factor de altitud EXACTO, conservando la presion de vapor del agua.
##       ES LA EQ(1) DEL ARTÍCULO Y LA PRINCIPAL 
##      Phi(h) = [P0/P(h)]^b * [P(h) - pw(T)] / [P0 - pw(T)]

phi_exact <- function(h, b, T_K = 293.15) {
  P <- p_atm(h); pw <- p_water(T_K)
  (P0_PA / P)^b * (P - pw) / (P0_PA - pw)
}

## Alcalinidad acoplada a la asimilacion de nitrato: 1 eq por mol consumido.
##
## El guardian comprueba un atributo de la PROPIA funcion, no la existencia
## de .pbr_rhs_base.  Si se vuelve a cargar R/ en una sesion viva, 04_model.R
## redefine pbr_rhs sin envoltura y sin el atributo, de modo que aqui se
## vuelve a envolver.  Con una comprobacion por exists() no se volveria a
## envolver -- .pbr_rhs_base seguiria existiendo -- y el acoplamiento quedaria
## apagado sin aviso, con eta un 10 % mas baja.
if (!isTRUE(attr(pbr_rhs, "envoltura_alk"))) {
  .pbr_rhs_base <- pbr_rhs
  pbr_rhs <- function(t, state, p) {
    if (isTRUE(p$alk_coupled))
      p$alk <- p$alk0 + max(p$N0 - max(state[["N"]], 0), 0) / 62.004
    .pbr_rhs_base(t, state, p)
  }
  attr(pbr_rhs, "envoltura_alk") <- TRUE
}

## Dos configuraciones. caso_publicado() reproduce la version v1 
##                      caso_corregido() es el modelo en la versión v3
##                      La unica diferencia entre ambas son los siete interruptores del final.

.base_caso <- function(D, h) {
  p <- base_params(h = h, D = D)
  p$alk0   <- 2.2;  p$alk <- 2.2
  p$mu_max <- 0.948 / 86400     # Wane 2024, forma de Aiba SIN normalizar
  p$T_min  <- 8; p$T_opt <- 23.3; p$T_max <- 35
  p$K_I    <- 124.1; p$K_i <- 2400
  p$k_a    <- 283;  p$k_bg <- 0.10   # Kim et al. 2015, primario, cilindrico
  p$x_C    <- 0.54; p$K_S  <- 8.37e-3
  p$L      <- p$R_col                # trayectoria optica = radio
  p
}

caso_publicado <- function(D = 0.10, h = 2754) {
  p <- .base_caso(D, h)
  p$geom <- "plane"; p$light_avg <- "mean"; p$t_ph <- 24
  p$n_balance <- FALSE; p$resp_return <- FALSE; p$alk_coupled <- FALSE
  p$PPE <- 1.50; p$P_blower <- 4.00
  p
}

caso_corregido <- function(D = 0.10, h = 2754, ...) {
  p <- .base_caso(D, h)
  p$geom <- "cyl"          # media ponderada por volumen en cilindro
  p$light_avg <- "int"     # tasa integrada sobre el radio, no f(media)
  p$t_ph <- 16             # fotoperiodo en las EDO
  p$n_balance  <- TRUE     # balance de nitrato del medio f/2
  p$resp_return <- TRUE    # el carbono de k_d vuelve al CID
  p$alk_coupled <- TRUE    # alcalinidad acoplada al nitrato
  p$PPE <- 2.9             # Kusuma et al. 2020, mejor luminaria lograda
  p$P_blower <- 2.0        # consumo real del dispositivo
  mods <- list(...); for (nm in names(mods)) p[[nm]] <- mods[[nm]]
  p
}

## ---------------------------------------------------------------------------
## Ventana de lectura de las cifras de suficiencia de carbono.  Descarta el
## transitorio de llenado del CID, cuya duracion es 3 constantes de tiempo de
## 1/kLa y por tanto depende de la camara y del kLa que se este ensayando: a
## 2754 m vale 0.26 d en la camara de 4 L y 1.05 d en la de 16 L.  Una ventana
## fija serviria solo para una de ellas.  Es la misma ventana con que se prueba
## la Eq(15) (analisis_v3.R, seccion 11), de modo que todas las cifras de
## suficiencia se leen con un unico criterio.  Devuelve FALSE en todo el vector
## si el transitorio no cabe en el lote, caso en que la corrida no es puntuable.
## ---------------------------------------------------------------------------
ventana_util <- function(o) {
  luz <- o$I_now > 0
  luz & o$day > 3 / tail(o$kla, 1) / 86400
}

## Minimo y percentil del termino de Monod sobre esa ventana.  NA si esta vacia.
monod_ventana <- function(o, p) {
  w  <- ventana_util(o)
  if (!any(w)) return(c(min = NA_real_, p99 = NA_real_))
  fC <- o$S / (p$K_S + o$S)
  c(min = min(fC[w]), p99 = 100 * mean(fC[w] > 0.99))
}

## Ficha de resultados de una corrida.
ficha <- function(p, days = 7) {
  o   <- run_pbr(p, days = days)
  luz <- o$I_now > 0
  ult <- max(which(luz))
  fC  <- o$S / (p$K_S + o$S)
  mon <- monod_ventana(o, p)              # fuera del transitorio de llenado
  E_led <- tail(o$E_ph, 1) * 1e6 / p$PPE / 3.6e6
  ## Eq(16) Balance Operativo
  E_bl  <- p$P_blower * days * 24 / 1000
  E     <- E_led + E_bl
  neta  <- tail(o$n_net, 1)   * 44.01     # g de CO2
  bruta <- tail(o$n_gross, 1) * 44.01
  cb    <- carbon_balance(o, p)
  data.frame(
    D = p$d_col, V_L = p$V_L * 1000, kla = tail(o$kla, 1),
    uG = p$q_gas / p$area, X = tail(o$X, 1), N = tail(o$N, 1),
    tau = (p$k_a * tail(o$X, 1) + p$k_bg) *
          (if (identical(p$geom, "plane")) p$L else p$R_col),
    Da = max(o$Da_pot[luz]), eta = 100 * o$eta[ult], pH = tail(o$pH, 1),
    fC_min = mon[["min"]], fC_p99 = mon[["p99"]],
    bruta = bruta, neta = neta, P_led = p$A_T * p$I0 / p$PPE,
    E_led = E_led, E = E, emit = E * p$EF * 1000,
    razon = E * p$EF * 1000 / neta,
    req = tail(o$E_ph, 1) / (neta / 44.01),
    prod = (tail(o$X, 1) - p$X0) / days,
    prod_eq = E * p$EF * 1000 / 1.98 / (p$V_L * 1000) / days,
    err_C = cb[["error_rel_pct"]], desaj_bio = cb[["desajuste_biomasa_pct"]])
}

## Eq (14) Concentracion disuelta necesaria para asegurar una fraccion alpha del crecimiento potencial
s_crit <- function(alpha, K_S = 8.37e-3) alpha * K_S / (1 - alpha)
