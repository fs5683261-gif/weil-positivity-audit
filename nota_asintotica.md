# Asintótica de E(T) cuando T → 0+ — constante exacta

Con la descomposición aritmética de W1-C, E(T) = D(T) + P(T) + A(T), sin usar ceros:

E(T) = [log(1/T) − γ − 4 log 2 − 2 log π] / (4√(πT)) + 7/4 + √T/(24√π) + O(T)

Es decir, en la notación propuesta, C_Γ = −1/4 exacto y lím R(T) = 2 + C_Γ = 7/4.

## Por qué C_Γ = −1/4

C_Γ = (1/π) ∫₀^∞ [Re ψ(1/4 + ir/2) − log(r/2)] dr.

Por la segunda fórmula de Binet, con z = 1/4 + ir/2:

ψ(z) = log z − 1/(2z) − 2 ∫₀^∞ t / ((t² + z²)(e^{2πt} − 1)) dt.

Al integrar en r de 0 a ∞, término a término:

- ∫₀^∞ [log|z| − log(r/2)] dr = ∫₀^∞ ½ log(1 + 1/(4r²)) dr = π/4.
- ∫₀^∞ Re[−1/(2z)] dr = ∫₀^∞ −2/(1 + 4r²) dr = −π/2.
- El término de Binet integra cero: para cada t > 0,
  ∫₀^∞ Re[1/(t² + (1/4 + ir/2)²)] dr = 0, porque la integral sobre toda la
  recta, con u = 1/4 + ir/2, es proporcional a ∫_{Re u = 1/4} du/(u² + t²),
  y cerrando el contorno hacia la derecha no se encierra ningún polo
  (los polos ±it quedan a la izquierda de la recta Re u = 1/4).

Total: C_Γ = (π/4 − π/2)/π = −1/4.

## Siguiente término

q(r) = Re ψ(1/4 + ir/2) − log(r/2) ~ −1/(24r²) cuando r → ∞, de donde
(1/π) ∫₀^∞ (e^{−Tr²} − 1) q(r) dr ~ √T/(24√π).
El bloque de primos es O(T^{−1/2} e^{−(log 2)²/(4T)}), exponencialmente
pequeño frente a cualquier potencia de T; D(T) = 2 + T/2 + O(T²).

## Verificación numérica (lado aritmético, sin ceros; audit_e.py, 50 dps)

| T | R(T) | 7/4 + √T/(24√π) | residuo/T |
|---|---|---|---|
| 0.01 | 1.75795864223913 | 1.75235078993145 | 0.56078523 |
| 0.001 | 1.75130582182079 | 1.75074338504840 | 0.56243677 |
| 0.0001 | 1.75029132648503 | 1.75023507899314 | 0.56247492 |
| 0.00001 | 1.75007996342046 | 1.75007433850484 | 0.56249156 |

El residuo/T se acerca a 0.5625 = 9/16 (identificación numérica, no demostrada
aquí: 1/2 vendría de D(T) y 1/16 del bloque archimediano).

Script: verifica_asintotica.py (usa E(T) de audit_e.py del repo
weil-positivity-audit). Calculado en Muse, no en el teléfono.
