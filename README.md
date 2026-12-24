# Weil positivity audit: Gaussian family

Author: Serafin Soria Camacho.

Arithmetic audit, without using Riemann zeros as input, of complete
monotonicity of

E(T) = D(T) + P(T) + A(T),  T > 0,

the Gaussian-family Weil form: D(T) = 2 exp(T/4), P(T) the prime-power
sum, A(T) the archimedean integral. Under RH,
E(T) = sum_gamma exp(-T gamma^2), completely monotone. The Gram matrix
for widths t_i, t_j is M_ij = E((t_i+t_j)/2).

Numerical evidence only: 42 of 42 values (-1)^n E^(n)(T) >= 0
(n = 0..4 at T = 0.01, 0.02, 0.05; n = 0..8 at T = 0.005, 0.002,
0.001), computed from primes and the archimedean factor alone.

Run `python audit_e.py` (requires mpmath) to reproduce every value;
derivatives are analytic, prime powers run to p^m <= e^10 (2532 terms),
and no Riemann zero is used as input. This is not a proof of RH; Gaussian
positivity is necessary, not sufficient, and complete monotonicity
for all n, T is equivalent in difficulty to Weil's criterion.

MIT licence.

Gram determinants from the arithmetic side, also printed by
`audit_e.py`: Delta_2(T) > 0 at T = 0.001, 0.002, 0.005, 0.01, 0.02,
0.05, and det M_3(T) > 0 at T = 0.005, 0.01, 0.02, 0.05, 0.1.

## Concentrated families at G = 1000

Four square test functions `h = phi^2` concentrated near `r = +/-1000`
(original Gaussian, node, cubic node, sine-Gauss), calibrated against
the explicit formula at a verified height. Scripts
`weil_sigma07_auditado.py`, `weil_nodo_auditado.py`, `weil_tercera.py`
and `weil_seno.py` (mpmath, prime powers to `p^m <= e^14`) print the
background `D + P + A`, centre quartet coefficient, prime-tail bound
and quadrature error estimate. See `nota_familias_concentradas.md`,
`nota_seno_gauss_completa.md` and `mapa_ruido_bandas.md` for the
derivations, comparison, zero-side closure (`cierre_ceros.py` with
`gamma_zetazero_dps35.csv`, first 2010 zeros from mpmath `zetazero`
at dps=35), inflection-window verification (`verificacion_hpp.py`,
zeros of `h''(G+delta)` for the four families) and limits.
Dependencies are pinned in `requirements.txt` (mpmath==1.2.1). Calibration
and sensitivity only: not a detection or exclusion criterion, and not
a proof of RH.
