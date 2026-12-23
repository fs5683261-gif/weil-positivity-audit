# Familias concentradas en G = 1000: original, nodo, cúbica, seno-Gauss

Calibración numérica a altura verificada, con la fórmula explícita de
Weil. No es una prueba de la hipótesis de Riemann ni un criterio de
exclusión: a altura no verificada, el fondo positivo de los ceros
vecinos sobre la recta no está controlado, y es ese fondo, no la
deriva del término primo `P(G)` (que se calcula exactamente), lo que
tapa la contribución negativa de un cuarteto hipotético.

## Marco común

Cada familia es `h(r) = phi(r)^2` con `phi` concentrada cerca de
`r = +/-G`, `G = 1000`, de modo que `h >= 0` en el eje real. El fondo
es `D + P + A` (polos, primos, arquimediano), calculado sin ceros como
entrada: mpmath `dps=30`, potencias primas `p^m <= e^14`, integral
arquimediana con puntos de quiebre en
`[0, 12s, G-12s, G, G+12s]` (supone `G > 24s`). La cota de cola prima
de cada script es cruda; el error de `quad` es la estimación de
mpmath, no una cota certificada.

Para un cuarteto hipotético en `G +/- i*eps`, el coeficiente de
`eps^2` en el centro y la ventana de `delta = gamma - G` donde el
coeficiente fuera del centro conserva su signo resumen el
intercambio de diseño. El ruido del fondo al mover `G` está
concentrado en potencias primas chicas (`u = m log p < 4` explica
97-100% de la varianza en las familias con y sin nodo; `u >= 6` es
despreciable): ver `mapa_ruido_bandas.md`.

## Las cuatro familias (s = 0.7 salvo seno-Gauss)

| familia | script | fondo | P | A | coef. centro | ventana signo |
|---------|--------|-------|---|---|--------------|---------------|
| original | `weil_sigma07_auditado.py` | 2.72616286603 | -0.1054612595 | 2.83162412556 | +4.0816327 | \|delta\| < 0.7 |
| nodo | `weil_nodo_auditado.py` | 2.8198143137 | -0.01180953819 | 2.83162385189 | -8.1632653 | \|delta\| <~ 0.464 |
| cúbica | `weil_tercera.py` | 1.3450052755 | -0.2123879251 | 1.55739320064 | -8.1632653 | \|delta\| <~ 0.389 |
| seno-Gauss s3=0.7 | `weil_seno.py` | 0.926087817029 | -0.2981148822 | 1.22420269922 | -8.1632653 | \|delta\| <~ 0.357 |

- **Original**: `phi` gaussiana, `h = phi^2`. Coeficiente positivo
  `+2/s^2`: sensibilidad sin el signo de Weil. Su `eps_1pct =
  0.081725755` es una escala de sensibilidad frente al mismo cuarteto
  formal en `eps = 0`, no un umbral de exclusión.
- **Nodo**: `phi(r) = ((r-G)/s) exp(-(r-G)^2/(4s^2)) + espejo`.
  Coeficiente `-4/s^2` en el centro, pero el fondo al mover `G` es
  más ruidoso (rango 2.2195 en `G = 996..1004`, contra 1.2322 sin
  nodo) porque el factor de Fourier `(1 - s^2 u^2)` traslada peso
  primo a la banda `u in [2,4)`.
- **Cúbica**: `P(x) = x - x^3/10` en lugar de `x`. Misma pendiente en
  el nodo y mismo coeficiente central, fondo y varianza menores
  (varianza larga 0.2695 contra 0.5085 del nodo), ventana de signo
  más angosta.
- **Seno-Gauss**: `sin(alpha*(r-G))` con `alpha = 10/7`; ver
  `nota_seno_gauss_completa.md` para derivación, tabla por `s3` y
  cierre. Fondo y ruido menores en `s3 = 0.7`, ventana más angosta;
  `s3 = 1` equilibra, `s3 = 2` paga fondo grande por ventana ancha.

## Cierre contra el lado de ceros

Con los primeros 2010 ceros (`gamma` hasta 2525.688, mpmath
`zetazero`, dps=35), `sum 2*h(gamma)` en `s = 0.7` da
2.72616286602602 (original), 2.81981431369515 (nodo) y
1.34500527549927 (cúbica), en acuerdo con los fondos aritméticos
hasta la cola prima truncada. El cierre de la seno-Gauss está en su
nota. Esto verifica la identidad y la normalización a altura
conocida; no aporta evidencia sobre ceros no verificados.

## Reproducción y procedencia

Cada script requiere mpmath y se corre tal cual
(`python weil_sigma07_auditado.py`, etc.). Hashes sha256:

- `weil_sigma07_auditado.py`:
  `6d6af4d5e76881046e3453f070dc2c3e0898b9f3b44d49b9a856e809d59a90f5`
- `weil_nodo_auditado.py`:
  `d08d20306119a6e60fbcc5cd72bb79a58453581824b322a81ba03e9f78c100b4`
- `weil_tercera.py`:
  `55ae4e7537b6659db03335d7ba94753fc91cea00a7c638cbc5b9dc272b90b5d9`
- `weil_seno.py`:
  `840d3e9a9b414783f50dcd2f616debfd15749816881554f7e952381744db3300`

La original y la seno-Gauss corrieron idénticas dígito por dígito en
la máquina de Muse y en el teléfono de Serafin (Pydroid, 2026-12-23);
la familia con nodo fue verificada además de forma independiente con
el mismo fondo; la cúbica corrió en la máquina de Muse.
