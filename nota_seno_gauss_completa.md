# Familia seno-Gauss con nodo en la fórmula explícita de Weil

Calibración numérica a altura verificada. No es una prueba de la
hipótesis de Riemann, ni un criterio de exclusión de ceros fuera de la
recta: el fondo positivo de los ceros vecinos no está controlado a
altura no verificada.

## Definición

Con `G = 1000`, `alpha = 10/7` y ancho `s3`:

    phi(r) = sin(alpha*(r-G)) * exp(-(r-G)^2/(4*s3^2))
           + sin(alpha*(r+G)) * exp(-(r+G)^2/(4*s3^2))
    h(r)   = phi(r)^2

`phi` es impar, `h` es par y `h >= 0` en el eje real. Hay un nodo en
`r = G` salvo el término espejo, suprimido por `exp(-G^2/s3^2)`.

Para un cuarteto hipotético `r = G +/- i*eps` (y su espejo), la
contribución principal es

    S(eps) = -4*sinh(alpha*eps)^2 * exp(eps^2/(2*s3^2))
             + O(exp(-G^2/s3^2))
           = -4*alpha^2*eps^2 + O(eps^4),

con `4*alpha^2 = 8.1632653`, el mismo coeficiente que la familia con
nodo `(r-G)^2` de ancho `s = 0.7`, para todo `s3`.

Fuera del centro, con `delta = gamma - G`, el coeficiente de `eps^2`
es `-2*h''(G+delta)` (término principal). La ventana donde conserva
el signo negativo es `|delta| <~ 0.285` para `s3 = 0.5`, `0.324` para `s3 = 0.6`,
`0.357` para `s3 = 0.7`, `0.426` para `s3 = 1` y `0.510` para `s3 = 2` (familia con nodo: `0.464`;
cúbica `P(x)=x-x^3/10`: `0.389`; sin nodo: `0.7`).

## Lado primo

Con la convención `g(u) = (1/2pi) * integral h(r) exp(-i*r*u) dr`:

    g(u) = sqrt(2/pi)*s3/2 * [ exp(-s3^2 u^2/2)
             - exp(-s3^2 (u-2*alpha)^2/2)/2
             - exp(-s3^2 (u+2*alpha)^2/2)/2 ] * cos(G*u)
           + sqrt(2/pi)*s3/2 * exp(-s3^2 u^2/2 - G^2/(2*s3^2))
             * [ cos(2*alpha*G)
                 - exp(-2*alpha^2*s3^2) * cosh(2*alpha*s3^2*u) ].

No hay factor polinómico en `u`: son gaussianas desplazadas a
`u = +/- 2*alpha`. El ruido del fondo al mover `G` está concentrado
en potencias primas chicas (`u < 4`); la cola `u >= 6` es despreciable
en las familias comparadas.

## Resultados (G = 1000, mpmath dps=30, p^m <= e^14)

| s3 | fondo D+P+A | P | A | cola prima <= | err. quad ~ |
|----|-------------|---|---|---------------|-------------|
| 0.5 | 0.330369026783 | -0.3164064957 | 0.646775522455 | 6.96e-5 | 8.76e-34 |
| 0.6 | 0.595313093203 | -0.3390423937 | 0.934355486929 | 5.88e-8 | 1.92e-34 |
| 0.7 | 0.926087817029 | -0.2981148822 | 1.22420269922 | 1.52e-11 | 3.53e-34 |
| 1 | 1.90402737948 | -0.08442009185 | 1.98844747134 | 1.8e-25 | 2.54e-33 |
| 2 | 4.28512199632 | 0.2399464028 | 4.04517559352 | 1.13e-106 | 2.41e-34 |

La cota de cola prima es cruda (envolvente gaussiana desplazada y
`Lambda(n) <= log n`); en `s3 = 0.5` no garantiza los dígitos
impresos del fondo (ver cierre abajo). El error de `quad` es la estimación que
devuelve mpmath, no una cota certificada. La integral arquimediana se
corta en `G + 12*s3`; los puntos de quiebre suponen `G > 24*s3`.

## Cierre contra el lado de ceros

Con los primeros 2010 ceros (`gamma` hasta 2525.688, mpmath
`zetazero`, dps=35), `sum 2*h(gamma)` reproduce el fondo aritmético:

| s3 | lado de ceros | diferencia |
|----|---------------|------------|
| 0.5 | 0.330369039742933 | 1.3e-8 |
| 0.6 | 0.595313093210333 | 7.33e-12 |
| 0.7 | 0.926087817028599 | -8.79e-16 |
| 1 | 1.90402737948388 | -2.52e-28 |
| 2 | 4.28512199631802 | 1.38e-28 |

Las diferencias en `s3 <= 0.7` son del tamaño de la cola prima
truncada en `u = 14`. Este cierre verifica la identidad a altura conocida; no
aporta evidencia sobre ceros no verificados.

## Comparación e interpretación

Al subir `s3`, el fondo arquimediano crece como `s3` y la varianza de
largo plazo del fondo al mover `G` también crece (0.1940 / 0.3820 /
0.7781 para `s3 = 0.7 / 1 / 2`, contra 0.5085 de la familia con nodo),
aunque el rango en una ventana corta de `G` pueda bajar porque el
ruido se concentra en `u` chico. `s3 = 0.7` da el fondo y el ruido
menores; `s3 = 1` equilibra fondo y ventana de signo; `s3 = 2` paga
fondo grande por ventana ancha.

El cociente `sqrt(fondo/(4*alpha^2)) = 0.336817` en `s3 = 0.7` es
solo una escala de sensibilidad (con la señal exacta el cruce es
`eps = 0.310390`), no un umbral de detección. Acotar `|P(G)|` tampoco
excluye un cuarteto: haría falta que el total aritmético quedara bajo
la contribución negativa del cuarteto, o una cota incondicional de la
contribución positiva de los demás ceros.

## Reproducción

Script: `weil_seno.py`, sha256
`31ac130b5dd60e51346dad5401172cef393500aaa85368002469a33737fb2a0e`.
Requiere mpmath. Corrido en la máquina de Muse y en el teléfono de
Serafin (Pydroid), con salida idéntica dígito por dígito en las cinco
filas el 2026-12-23.
