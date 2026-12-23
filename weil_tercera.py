"""Tercera familia: nodo cubico, G=1000. Pydroid/mpmath.

phi(r) = P((r-G)/s)*exp(-(r-G)^2/(4s^2))
         + P((r+G)/s)*exp(-(r+G)^2/(4s^2)),   P(x) = x - x^3/10.
h(r) = phi(r)^2.  Nodo en r=G (phi(G) ~ 0), pendiente P'(0)=1, igual
que la familia con nodo: coeficiente del cuarteto centrado -4/s^2.

Fourier, misma convencion que weil_sigma07_auditado.py, k = s*u:
    g(u) = sqrt(2/pi)*s*exp(-k^2/2) * [ Q(k)*cos(G*u)
             + exp(-G^2/(2s^2))*R(k) ],
    Q(k) = -k^6/100 - k^4/20 - k^2/4 + 11/20,
    R(k) = -(G/s)^6/100 + 3(G/s)^4/100 - 3(G/s)^4/50
           - 3(G/s)^2 k^4/100 + 9(G/s)^2 k^2/50 - 9(G/s)^2/100
           - k^6/100 + 3k^4/20 - 9k^2/20 + 3/20
           + k^4/5 - 6k^2/5 + 3/5 - (G/s)^2 - k^2 + 1
           (termino cruzado, despreciable en G=1000).
Q(0)=11/20: el fondo arquimediano baja a ~55% del de la familia con
nodo, con el mismo coeficiente en el centro. A cambio la ventana de
signo en delta se angosta (s=0.7: |delta| <~ 0.389, contra 0.464 con
nodo y 0.7 sin nodo). Calibracion, no deteccion ni exclusion.
Sin lado de ceros. Puntos de quiebre de quad suponen G > 24s.
"""
from mpmath import mp, mpf, exp, log, sqrt, pi, digamma, quad, cos

mp.dps = 30
G = mpf(1000)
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


def prime_tail_bound(s):
    """Cota cruda |cola prima u>14|: |Q(k)| <= 0.86*k^6 para k>=1,
    Lambda(n) <= log n, integral en u=log n con
    psi(u) = a u^2 - u/2 - 7 log u, a = s^2/2."""
    a = s ** 2 / 2
    U = mpf(14)
    psi = a * U ** 2 - U / 2 - 7 * log(U)
    dpsi = 2 * a * U - mpf('0.5') - 7 / U
    return (2 * sqrt(2 / pi) * s * mpf('0.86') * s ** 6
            * exp(-psi) / dpsi)


def arith(sigma):
    s = mpf(sigma)
    assert G > 24 * s, "puntos de quiebre de quad suponen G > 24s"
    P = lambda x: x - x ** 3 / 10
    phi = lambda r: (P((r - G) / s) * exp(-(r - G) ** 2 / (4 * s ** 2))
                     + P((r + G) / s) * exp(-(r + G) ** 2 / (4 * s ** 2)))
    h = lambda r: phi(r) ** 2
    prime = mpf(0)
    cross_amp = exp(-G ** 2 / (2 * s ** 2))
    gam = G / s
    for u, w in TERMS:
        k = s * u
        Q = -k ** 6 / 100 - k ** 4 / 20 - k ** 2 / 4 + mpf(11) / 20
        R = (-gam ** 6 / 100 + 3 * gam ** 4 / 100 - 3 * gam ** 4 / 50
             - 3 * gam ** 2 * k ** 4 / 100 + 9 * gam ** 2 * k ** 2 / 50
             - 9 * gam ** 2 / 100 - k ** 6 / 100 + 3 * k ** 4 / 20
             - 9 * k ** 2 / 20 + mpf(3) / 20 + k ** 4 / 5
             - 6 * k ** 2 / 5 + mpf(3) / 5 - gam ** 2 - k ** 2 + 1)
        gu = (sqrt(2 / pi) * s * exp(-k ** 2 / 2)
              * (Q * cos(G * u) + cross_amp * R))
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
