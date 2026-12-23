"""Weil concentrado con nodo en Gamma0=1000. Pydroid/mpmath.

phi(r) = ((r-G)/s)*exp(-(r-G)^2/(4s^2)) + ((r+G)/s)*exp(-(r+G)^2/(4s^2))
h(r)   = phi(r)^2        (phi es impar, h es par, phi(G) ~ 0)

Convencion de Fourier de la formula explicita:
    g(u) = (1/(2*pi)) * integral h(r) exp(-i r u) dr
         = sqrt(2/pi)*s*exp(-s^2 u^2/2) * [ (1-s^2 u^2)*cos(G u)
             + exp(-G^2/(2s^2))*(1 - s^2 u^2 - G^2/s^2) ]
El factor (1-s^2 u^2) viene de transformar ((r-G)^2/s^2)exp(-(r-G)^2/(2s^2)).

Lado aritmetico: fondo = D + P + A, igual que en weil_sigma07_auditado.py.
    P = -2 * sum_{p^m <= e^14} (log p)/p^(m/2) * g(m log p)
    A = (1/pi) * integral_0^inf h(r) (Re psi(1/4 + i r/2) - log pi) dr
        (corte en G+12s; quad da error estimado, no certificado)

Senal del cuarteto centrado en gamma = G+delta, eps = desplazamiento
real desde la recta critica. Con f(z) = (z^2/s^2)*exp(-z^2/(2s^2))
(termino principal de h cerca de +G; el resto lleva exp(-G^2/(2s^2))):
    S(eps) = 4*Re h(G+delta+i eps)
           = S(0) + coeff(delta)*eps^2 + O(eps^4),
    coeff(delta) = -2 f''(delta)
                 = -(2/s^2)*exp(-x^2/2)*(x^4 - 5x^2 + 2),  x = delta/s.
En el centro coeff(0) = -4/s^2: signo negativo (el que pide Weil) y
doble magnitud que la familia sin nodo (+2/s^2). Pero el signo se
pierde antes fuera del centro: coeff = 0 en |x| = sqrt((5-sqrt(17))/2)
~= 0.662, o sea |delta| ~= 0.463 para s=0.7 (sin nodo: |delta|=s=0.7),
y coeff > 0 entre ahi y |x| = sqrt((5+sqrt(17))/2) ~= 2.136.

OJO: fondo positivo en G=1000 no es deteccion. Al mover G entre 996 y
1004 con s=0.7 el fondo de esta familia salta en un rango de ~2.22
(sin nodo: ~1.23), porque el factor (1-s^2 u^2) pesa mas el lado primo.
Calibracion a altura verificada, no exclusion ni RH.
Este script NO calcula el lado de ceros.
"""
from mpmath import mp, mpf, exp, log, sqrt, pi, digamma, quad, cos

mp.dps = 30
G = mpf(1000)
LIMIT = int(exp(14))          # p^m <= e^14  <=>  u = m log p <= 14


def prime_powers(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i::i] = b"\x00" * len(sieve[i * i::i])
    terms = []
    for p in range(2, limit + 1):
        if sieve[p]:
            pk, m = p, 1
            while pk <= limit:
                terms.append((mpf(m) * log(p), log(p) / sqrt(mpf(pk))))
                if pk > limit // p:
                    break
                pk *= p
                m += 1
    return terms


TERMS = prime_powers(LIMIT)


def prime_tail_bound(s):
    """Cota cruda |cola prima u>14|, sin usar oscilacion de cos(G u).

    |1-s^2 u^2| <= s^2 u^2 para u>=14, Lambda(n) <= log n, y la suma
    sobre n>e^14 se domina por la integral en u=log n de
    u^3*exp(u/2 - a u^2), a=s^2/2, acotada por exp(-phi)/phi' con
    phi(u) = a u^2 - u/2 - 3 log u. El termino cruzado de g(u) aporta
    < 1e-400000 a la cola en este regimen y no entra en la cota.
    """
    a = s ** 2 / 2
    U = mpf(14)
    phi = a * U ** 2 - U / 2 - 3 * log(U)
    dphi = 2 * a * U - mpf('0.5') - 3 / U
    return 2 * sqrt(2 / pi) * s ** 3 * exp(-phi) / dphi


def coeff_delta(s, delta):
    x = delta / s
    return -(2 / s ** 2) * exp(-x ** 2 / 2) * (x ** 4 - 5 * x ** 2 + 2)


def arith(sigma):
    s = mpf(sigma)
    assert G > 24 * s, "puntos de quiebre de quad suponen G > 24s"
    phi = lambda r: ((r - G) / s * exp(-(r - G) ** 2 / (4 * s ** 2))
                     + (r + G) / s * exp(-(r + G) ** 2 / (4 * s ** 2)))
    h = lambda r: phi(r) ** 2
    prime = mpf(0)
    cross = exp(-G ** 2 / (2 * s ** 2))
    for u, w in TERMS:
        gu = (sqrt(2 / pi) * s * exp(-s ** 2 * u ** 2 / 2)
              * ((1 - s ** 2 * u ** 2) * cos(G * u)
                 + cross * (1 - s ** 2 * u ** 2 - G ** 2 / s ** 2)))
        prime += -2 * w * gu
    arch, arch_err = quad(
        lambda r: h(r) * (digamma(mpf('0.25') + 1j * r / 2).real - log(pi)),
        [0, 12 * s, G - 12 * s, G, G + 12 * s], error=True)
    return (h(1j / 2) + h(-1j / 2)), prime, arch / pi, arch_err / pi


if __name__ == '__main__':
    for sig in ('1', '0.8', '0.7', '0.6'):
        s = mpf(sig)
        d, p, a, aerr = arith(sig)
        total = (d + p + a).real
        print(f"sigma={sig} fondo={mp.nstr(total, 12)} P={mp.nstr(p, 10)} "
              f"A={mp.nstr(a, 12)} coef_centro={mp.nstr(-4 / s ** 2, 8)} "
              f"cola_prima<={mp.nstr(prime_tail_bound(s), 3)} "
              f"err_quad~{mp.nstr(aerr, 3)}")
    s = mpf('0.7')
    for delta in ('0', '0.35', '0.4635', '0.7', '1.0'):
        print(f"delta={delta} coeff={mp.nstr(coeff_delta(s, mpf(delta)), 8)}")
