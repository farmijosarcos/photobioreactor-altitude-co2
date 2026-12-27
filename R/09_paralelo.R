
## 09_paralelo.R -- Reparto de corridas independientes entre nucleos, con aviso
## de avance.
##
## Por que es seguro: en el diseno de Jansen y en el Monte Carlo emparejado todo
## el sorteo de parametros ocurre antes de la primera llamada al modelo, y
## run_pbr() es determinista: integra con lsoda y no usa numeros aleatorios.
## Repartir las corridas da resultados identicos bit a bit.
##
## CS_NUCLEOS fija el numero de procesos; por defecto, los fisicos menos uno.
## CS_NUCLEOS=1 fuerza la via secuencial.

nucleos <- function() {
  n <- suppressWarnings(as.integer(Sys.getenv("CS_NUCLEOS")))
  if (!is.na(n) && n >= 1L) return(n)
  n <- parallel::detectCores(logical = FALSE)
  if (is.na(n)) n <- parallel::detectCores()
  if (is.na(n)) return(1L)
  max(1L, n - 1L)
}

.par <- new.env(parent = emptyenv())

## Cluster PSOCK reutilizado entre llamadas (solo Windows).  Cada proceso
## arranca limpio: hay que situarlo en el directorio y cargar modulos y deSolve.
.cluster <- function(nc) {
  if (!is.null(.par$cl) && length(.par$cl) == nc) return(.par$cl)
  if (!is.null(.par$cl)) try(parallel::stopCluster(.par$cl), silent = TRUE)
  cl <- parallel::makePSOCKcluster(nc)
  parallel::clusterCall(cl, function(d) setwd(d), getwd())
  parallel::clusterEvalQ(cl, {
    for (.f in sort(list.files("R", pattern = "\\.R$", full.names = TRUE))) source(.f)
    suppressPackageStartupMessages(library(deSolve))
  })
  .par$cl <- cl
  cl
}

cerrar_nucleos <- function() {
  if (!is.null(.par$cl)) { try(parallel::stopCluster(.par$cl), silent = TRUE); .par$cl <- NULL }
  invisible(NULL)
}

## Aplica f a cada elemento de x y devuelve un vector numerico.
reparte <- function(x, f, nc = nucleos()) {
  if (nc <= 1L) return(vapply(x, f, numeric(1)))
  r <- if (.Platform$OS.type == "unix") {
    parallel::mclapply(x, f, mc.cores = nc, mc.preschedule = TRUE)
  } else {
    cl <- .cluster(nc)
    parallel::clusterExport(cl, ls(.GlobalEnv, all.names = TRUE), envir = .GlobalEnv)
    parallel::parLapply(cl, x, f)
  }
  vapply(r, function(z) if (is.numeric(z) && length(z) == 1L) z else NA_real_, numeric(1))
}

## Aviso de avance.  inicia_avance() fija el total de corridas de todo el trabajo

.avance <- new.env(parent = emptyenv())

inicia_avance <- function(total) {
  .avance$total <- as.numeric(total)
  .avance$hechas <- 0
  .avance$t0 <- Sys.time()
  invisible(NULL)
}

.informa <- function(etiqueta) {
  mins <- as.numeric(difftime(Sys.time(), .avance$t0, units = "mins"))
  frac <- .avance$hechas / .avance$total
  cat(sprintf("  [%3.0f %%] %-22s %6.0f/%.0f  %6.1f min  faltan ~%.0f min\n",
              100 * frac, etiqueta, .avance$hechas, .avance$total, mins,
              if (frac > 0) mins * (1 / frac - 1) else 0))
  flush(stdout())
}

## Reparte las FILAS de una matriz, pasando cada fila con nombres.  Con etiqueta
## y un avance iniciado, trocea en bloques e informa al terminar cada uno.
reparte_filas <- function(X, f, etiqueta = NULL, nc = nucleos(), bloque = 256L) {
  nm <- colnames(X); n <- nrow(X)
  g <- function(i) f(setNames(X[i, ], nm))
  if (is.null(etiqueta) || is.null(.avance$total)) return(reparte(seq_len(n), g, nc))
  bloque <- max(bloque, nc)
  out <- numeric(n)
  for (ini in seq(1L, n, by = bloque)) {
    idx <- ini:min(ini + bloque - 1L, n)
    out[idx] <- reparte(idx, g, nc)
    .avance$hechas <- .avance$hechas + length(idx)
    .informa(etiqueta)
  }
  out
}
