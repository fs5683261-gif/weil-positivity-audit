"""Familia seno-Gauss con nodo, G=1000, alpha=10/7. Pydroid/mpmath.

phi(r) = sin(alpha*(r-G))*exp(-(r-G)^2/(4*s3^2))
         + sin(alpha*(r+G))*exp(-(r+G)^2/(4*s3^2)),  h = phi^2.
Nodo en r=G, coeficiente del cuarteto centrado -4*alpha^2 = -8.1632653
(el mismo que la familia con nodo s=0.7), para todo s3.

Fourier, misma convencion que weil_sigma07_auditado.py:
    g(u) = sqrt(2/pi)*s3/2 * [ exp(-s3^2 u^2/2)
             - exp(-s3^2 (u-2a)^2/2)/2 - exp(-s3^2 (u+2a)^2/2)/2 ]
             * cos(G*u)
           + sqrt(2/pi)*s3/2 * exp(-s3^2 u^2/2 - G^2/(2 s3^2))
             * [ cos(2aG) - exp(-2 a^2 s3^2) cosh(2a s3^2 u) ].
Sin factor polinomico en u: gaussianas desplazadas. A cambio, s3
grande ensancha el fondo arquimediano (~s3) y concentra el ruido
primo en u chico (oscila lento en ventana corta, varianza larga mayor).
Calibracion, no deteccion. Sin lado de ceros. Quad supone G > 24*s3.
"""
from mpmath import (mp, mpf, exp, log, sqrt, pi, digamma, quad, cos,
                    sin, cosh)

mp.dps = 30
G = mpf(1000)
ALPHA = mpf(10) / 7
LIMIT = int(exp(14))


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


def prime_tail_bound(s3):
    """Cota cruda |cola prima u>14|: envolvente
    <= sqrt(2/pi)*s3*exp(-s3^2 (u-2a)^2/2), Lambda(n) <= log n."""
    U = mpf(14)
    a = s3 ** 2 / 2
    psi = a * (U - 2 * ALPHA) ** 2 - U / 2
    dpsi = 2 * a * (U - 2 * ALPHA) - mpf('0.5')
    return 2 * sqrt(2 / pi) * s3 * exp(-psi) / dpsi


def arith(s3_text):
    s3 = mpf(s3_text)
    assert G > 24 * s3, "puntos de quiebre de quad suponen G > 24*s3"
    a = ALPHA
    phi = lambda r: (sin(a * (r - G)) * exp(-(r - G) ** 2 / (4 * s3 ** 2))
                     + sin(a * (r + G)) * exp(-(r + G) ** 2 / (4 * s3 ** 2)))
    h = lambda r: phi(r) ** 2
    prime = mpf(0)
    cross_amp = exp(-G ** 2 / (2 * s3 ** 2))
    for u, w in TERMS:
        main = (exp(-s3 ** 2 * u ** 2 / 2)
                - exp(-s3 ** 2 * (u - 2 * a) ** 2 / 2) / 2
                - exp(-s3 ** 2 * (u + 2 * a) ** 2 / 2) / 2) * cos(G * u)
        cross = (exp(-s3 ** 2 * u ** 2 / 2) * cross_amp
                 * (cos(2 * a * G)
                    - exp(-2 * a ** 2 * s3 ** 2) * cosh(2 * a * s3 ** 2 * u)))
        gu = sqrt(2 / pi) * s3 / 2 * (main + cross)
        prime += -2 * w * gu
    arch, arch_err = quad(
        lambda r: h(r) * (digamma(mpf('0.25') + 1j * r / 2).real - log(pi)),
        [0, 12 * s3, G - 12 * s3, G, G + 12 * s3], error=True)
    return (h(1j / 2) + h(-1j / 2)), prime, arch / pi, arch_err / pi


if __name__ == '__main__':
    for s3 in ('0.5', '0.6', '0.7', '1', '2'):
        d, p, a, aerr = arith(s3)
        total = (d + p + a).real
        print(f"s3={s3} fondo={mp.nstr(total, 12)} P={mp.nstr(p, 10)} "
              f"A={mp.nstr(a, 12)} coef_centro={mp.nstr(-4 * ALPHA ** 2, 8)} "
              f"cola_prima<={mp.nstr(prime_tail_bound(mpf(s3)), 3)} "
              f"err_quad~{mp.nstr(aerr, 3)}")
