# Cruce de E(T): lado aritmético vs suma sobre ceros

Chequeo sugerido al cerrar la asintótica T→0+: comparar E(T) calculado
del lado aritmético (D+P+A, sin ceros, `audit_e.py` del repo
weil-positivity-audit) contra la suma truncada sobre ceros
2·Σ_{γ>0} e^(−Tγ²) (el factor 2 cuenta γ y −γ).

Ceros: los primeros 100 γ>0 de mpmath (`zetazero`), γ₁₀₀ ≈ 236.524229666.
Calculado en Muse (40 dps), no en el teléfono. Script: `cruce_ceros.py`.

| T | E(T) aritmético | E(T) ceros (100) | diferencia |
|---|---|---|---|
| 0.01 | 0.299396022507559 | 0.299396022507559 | −4.6e-41 |
| 0.005 | 1.07438392818208 | 1.07438392818208 | 9.2e-41 |
| 0.002 | 3.56676241075826 | 3.56676241075826 | 0 |
| 0.001 | 7.40916981824835 | 7.40916981824835 | 1.0e-24 |

En T=0.001 la diferencia (1.0e-24) es del tamaño del último término
incluido (2e^(−Tγ₁₀₀²) ≈ 1.0e-24): es la cola truncada, no una
discrepancia. En T ≥ 0.002 coinciden a las 15 cifras mostradas.

Lectura: la identidad de Weil con la normalización de W1-C queda
confirmada numéricamente por dos rutas independientes también en el
régimen T chico donde domina la singularidad arquimediana
log(1/T)/(4√(πT)). Es verificación numérica, no prueba de RH: la suma
sobre ceros usa los ceros reales conocidos, y la monotonía completa
para todo n y T sigue siendo equivalente a RH.
