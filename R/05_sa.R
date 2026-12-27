
## 05_sa.R -- Sensibilidad basada en varianza, estimadores de Jansen (1999)
## S_Ti = (1/2N) sum[f(A) - f(A_B^i)]^2 / V
## S_i  = {V - (1/2N) sum[f(B) - f(A_B^i)]^2} / V

## Se usa el paquete sensitivity


## Matrices base A y B, muestreo uniforme en los rangos dados.
.matrices_ab <- function(lower, upper, N, seed) {
  nm <- names(lower)
  if (is.null(nm)) nm <- paste0("p", seq_along(lower))
  set.seed(seed)
  X1 <- as.data.frame(mapply(function(a, b) runif(N, a, b), lower, upper))
  X2 <- as.data.frame(mapply(function(a, b) runif(N, a, b), lower, upper))
  names(X1) <- names(X2) <- nm
  list(X1 = X1, X2 = X2, nm = nm)
}

## Jansen: el mismo estimador que usa sobol_v3.R.  Coste N (k + 2).
sa_pkg <- function(model, lower, upper, N = 256, nboot = 200, seed = 11) {
  m <- .matrices_ab(lower, upper, N, seed)
  s <- sensitivity::soboljansen(model = NULL, X1 = m$X1, X2 = m$X2, nboot = nboot)
  sensitivity::tell(s, apply(s$X, 1, model))
  s                                   # s$S primer orden, s$T totales, con IC
}

## Saltelli, para contrastar estimadores: ST suele diferir en la cola.
sa_saltelli <- function(model, lower, upper, N = 256, nboot = 200, seed = 11) {
  m <- .matrices_ab(lower, upper, N, seed)
  s <- sensitivity::sobolSalt(model = NULL, X1 = m$X1, X2 = m$X2,
                              scheme = "A", nboot = nboot)
  sensitivity::tell(s, apply(s$X, 1, model))
  s
}

## Morris, barato, para cribar antes de gastar N (k + 2) corridas.
sa_morris <- function(model, lower, upper, r = 50, seed = 11) {
  nm <- names(lower)
  if (is.null(nm)) nm <- paste0("p", seq_along(lower))
  set.seed(seed)
  s <- sensitivity::morris(model = NULL, factors = nm, r = r,
                           design = list(type = "oat", levels = 8, grid.jump = 4),
                           binf = lower, bsup = upper)
  sensitivity::tell(s, apply(s$X, 1, model))
  s
}

## Numero de corridas del diseno de Jansen, para presupuestar antes de lanzarlo.
sobol_cost <- function(N, k) N * (k + 2)
