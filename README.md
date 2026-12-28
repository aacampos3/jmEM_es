# Modelos conjuntos vía EM

Implementación en R del algoritmo EM para un modelo conjunto LME–AFT
con efectos aleatorios compartidos, con censura en el tiempo de evento
y censura por la izquierda en el biomarcador.

## Estructura
- `R/`: funciones (no ejecutan nada al hacer `source`)
- `src/`: E-step en C++
- `scripts/`: estudios de simulación, en orden de ejecución
- `resultados/`: tablas resumen
- `legacy/`: versiones anteriores

## Requisitos
R (>= 4.x), Rtools (Windows) y los paquetes: Rcpp, RcppArmadillo,
mvtnorm, MomTrunc, numDeriv, survival, nlme.