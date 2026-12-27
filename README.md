# Modelo de fotobiorreactor a gran altitud — código de reproducción

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25698071.svg)](https://doi.org/10.5281/zenodo.25698071)

Código del artículo *Modelling Altitude-Dependent CO2 Mass Transfer and the
Operational Carbon Balance of Microalgal Photobioreactors*.
Proyecto DIPI-077, ESPOCH, Riobamba.
Autores: Freddy M. Armijos-Arcos, Rubén F. Jerves-Cobo, Cristian A. Salazar

Todo el código es R. Ningún parámetro se mide en este trabajo: todos se citan,
y cada uno lleva su procedencia en `R/00_params.R`.

---

## Requisitos

| | |
|---|---|
| R | 4.0 o superior (probado en 4.5.3) |
| Obligatorio | `deSolve` |
| Opcional | `sensitivity`, solo si se usa `R/05_sa.R`; ningun driver lo necesita |
| Solo para figuras | `ggplot2` |

```r
install.packages(c("deSolve", "ggplot2", "sensitivity"))
```

## Cómo correrlo

Desde el directorio que contiene la carpeta `R/`:

```bash
Rscript reproducir.R            # todo menos la sensibilidad, < 1 min
Rscript reproducir.R figuras    
Rscript analisis_v3.R           # análisis añadidos en la última versión V3, ~2 min
Rscript delta_altitud.R         # diferencia entre altitudes, ~12 min
Rscript sobol_v3.R              # sensibilidad definitiva, N = 2048
Rscript sobol_v3.R 4            # ensayo barato antes de comprometer horas
```

`sobol_v3.R` y `delta_altitud.R` reparten sus corridas entre los núcleos
físicos menos uno, e imprimen el avance: porcentaje, corridas hechas, minutos
transcurridos y minutos que faltan. `CS_NUCLEOS=n` fija otro número y
`CS_NUCLEOS=1` las ejecuta en serie; los dos caminos dan ficheros idénticos
byte a byte, porque todo el sorteo de parámetros ocurre antes de la primera
integración y `run_pbr()` no usa números aleatorios. En Windows la variable se
pone con `set CS_NUCLEOS=8` en `cmd` o `$env:CS_NUCLEOS=8` en PowerShell, en la
misma ventana y antes de lanzar.

Todas las salidas (CSV y PNG) van a la subcarpeta `Resultados/`, que se crea
sola al cargar los módulos. Si quieres partir de los CSV de referencia, cópialos
allí antes de la primera corrida: `barrido_regimenes()` reutiliza
`mapa_regimenes_fino.csv` si lo encuentra, y `figura_paper()` necesita
`delta_altitud.csv` para su panel (d).

O dentro de una sesión de R:

```r
for (f in sort(list.files("R", pattern = "\\.R$", full.names = TRUE))) source(f)
R <- ficha(caso_corregido(0.10))     # cámara de 4 L, modelo corregido
```

`reproducir.R` empieza verificando que su corrida reproduce el caso enviado a
revisión. 

## Qué hay en cada archivo

| Archivo | Contenido |
|---|---|
| `R/00_params.R` | Conjunto de parámetros con claves de procedencia: `[lit]` publicado con cita, `[ope]` condición de operación, `[geo]` geometría medida, `[ing]` hipótesis de ingeniería |
| `R/01_thermo.R` | Presión barométrica (ISA), presión de vapor (Buck 1981), constante de Henry (Sander 2023), especiación carbonatada y pH (Plummer y Busenberg 1982) |
| `R/02_hydro.R` | Retención de gas y k_L a por Akita y Yoshida (1974), conversión O₂→CO₂ por teoría de penetración, factor de altitud. Incluye comentadas las correlaciones alternativas de Schumpe y Chisti |
| `R/03_bio.R` | Campo luminoso cilíndrico, cuadratura radial de Gauss-Legendre, cinética de Aiba, Monod sobre CO₂ y sobre nitrato, temperaturas cardinales |
| `R/04_model.R` | Balances acoplados, integración por tramos de fotoperiodo, dos verificaciones de cierre de carbono |
| `R/05_sa.R` | Estimadores de Jansen (1999) con intervalos por bootstrap con el paquete `sensitivity` |
| `R/06_opt.R` | Potencias, captura neta y optimización con `nloptr`. Incluye comentadas las variantes SLSQP, penalización con `optim` y MILP con `lpSolve` |
| `R/07_figures.R` | `figura_paper()` da la figura de cuatro paneles del artículo; |
| `R/08_revision.R` | Las dos configuraciones del caso de estudio y la función de reporte |
| `R/09_paralelo.R` | Reparto de corridas entre núcleos (`fork` en Linux y macOS, clúster PSOCK en Windows) y aviso de avance. `CS_NUCLEOS` fija los procesos; `CS_NUCLEOS=1` fuerza la vía secuencial, con la que se comprueba que el reparto no altera ningún resultado |
| `reproducir.R` | Guion maestro: verificación, escalera de correcciones, resultados, barridos |
| `sobol_v3.R` | Sensibilidad definitiva: 12 parámetros, índices de grupo, convergencia anidada |
| `delta_altitud.R` | Monte Carlo emparejado de la diferencia entre altitudes, con beta; responde a la tercera ronda |
| `analisis_v3.R` | Los análisis añadidos en la tercera versión: alcalinidad, cierre de nitrógeno, incertidumbre de kLa y de k_d, K_N sobre toda su ambigüedad, mapa de regímenes y robustez bajo conjuntos de parámetros publicados |
| `Resultados/` | CSV, registros de ejecución y figura de la corrida de referencia |
| `SupplementaryMaterial.pdf` | Material suplementario del artículo (secciones S1–S19, en inglés) |

## Las dos configuraciones

`caso_publicado()` reproduce la versión V1
`caso_corregido()` es el modelo de la versión V3
La diferencia son siete interruptores, y `reproducir.R` mide el efecto de cada
uno por separado:

| Interruptor | Qué cambia |
|---|---|
| `resp_return` | El carbono de la biomasa que decae por k_d vuelve al carbono inorgánico disuelto. Sin esto, la fijación neta excede en **24.6 %** el carbono realmente acumulado en biomasa |
| `t_ph` | Fotoperiodo en las ecuaciones diferenciales. |
| `geom` | Media de irradiancia ponderada por volumen en un cilindro con iluminación periférica, en vez de la aproximación de placa plana |
| `light_avg` | Integra la tasa local sobre el radio en vez de evaluar la tasa en la irradiancia media. Son distintas porque la cinética es no lineal |
| `n_balance` | Balance de nitrato del medio. Con K_N = 149 g m⁻³ la limitación es de **tasa** y no de inventario: ningún medio agota su nitrato en siete días. La captación sigue al crecimiento **bruto** y no se devuelve; ligarla al neto haría que el cultivo liberase nitrato cada noche |
| `alk_coupled` | Alcalinidad acoplada a la asimilación de nitrato, 1 eq por mol consumido |
| `PPE` | Eficacia fotónica citada (Kusuma et al. 2020) en lugar de un valor sin fuente |


**El modelo no está validado experimentalmente.** 
Se espera la calibración contra un rendimiento de biomasa sobre fotones absorbidos medido 
en el prototipo que se está construyendo.
Lo que sí es robusto es el signo del balance operativo: con la iluminación contada como gratis, 
el consumo auxiliar por sí solo emite 54.3 g de CO₂-eq por lote frente a 1.2–3.3 g fijados.

## Cómo citar

> Armijos-Arcos, F. M., Jerves-Cobo, R. F., & Salazar, C. A. (2026). *Modelling Altitude-Dependent CO2 Mass Transfer and the Operational Carbon Balance of Microalgal Photobioreactors: R code and supplementary material* (v3.0.0). Zenodo. https://doi.org/10.5281/zenodo.25698072

El DOI [10.5281/zenodo.25698071](https://doi.org/10.5281/zenodo.25698071) agrupa todas las versiones y resuelve siempre a la más reciente.

Los metadatos de cita están en [`CITATION.cff`](CITATION.cff) (botón *Cite this repository* en GitHub).

## Licencia

[MIT](LICENSE).
