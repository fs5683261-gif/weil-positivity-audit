"""Weil concentrado en Gamma0=1000, version cuadrado. Pydroid/mpmath.

phi(r) = exp(-(r-G)^2/(4s^2)) + exp(-(r+G)^2/(4s^2))   (real en r real)
h(r)   = phi(r)^2
       = exp(-(r-G)^2/(2s^2)) + exp(-(r+G)^2/(2s^2))
         + 2*exp(-(r^2+G^2)/(2s^2))

Convencion de Fourier usada en la formula explicita:
    g(u) = (1/(2*pi)) * integral h(r) exp(-i r u) dr
         = sqrt(2/pi)*s*exp(-s^2 u^2/2) * (cos(G*u) + exp(-G^2/(2s^2)))
El termino cruzado NO lleva un 2 extra en g(u): el 2 de h(r) se cancela
con el 1/(2*pi) frente a sqrt(2*pi)*s de la gaussiana.

Lado aritmetico: fondo = D + P + A, con
    D = h(i/2) + h(-i/2)
    P = -2 * sum_{p^m <= e^14} (log p)/p^(m/2) * g(m log p)
    A = (1/pi) * integral_0^inf h(r) (Re psi(1/4 + i r/2) - log pi) dr
        (la integral se corta en G+12s; cola gaussiana despreciable,
         ver nota de auditoria; quad da error estimado, no certificado)

Senal del cuarteto (eps = desplazamiento real desde la recta critica,
rho = 1/2 + eps + iG y su cuarteto; no es resolucion en altura):
    S(eps) = sum_{z en {G,-G} x {+i eps,-i eps}} h(z)
    = 4*exp(eps^2/(2s^2))
      + 8*exp(-(2G^2-eps^2)/(2s^2))*cos(G*eps/s^2)
      + 4*exp(-(4G^2-eps^2)/(2s^2))*cos(2G*eps/s^2)
    = S(0) + coeff*eps^2 + O(eps^4),
    coeff = 2/s^2 + (4/s^2)*exp(-G^2/s^2)*(1-G^2/s^2)
                  + (2/s^2)*exp(-2G^2/s^2)*(1-4G^2/s^2).
En G=1000 las correcciones a coeff=2/s^2 son ~exp(-G^2/s^2), nulas en
la practica; con G comparable a s hay que usar el coeff exacto.
Los puntos de quiebre de quad suponen G > 24s (para que
0 < 12s < G-12s < G < G+12s); fuera de ese regimen hay que rehacerlos.
OJO: el 4 es el mismo cuarteto formal en eps=0 (par contado dos veces).
Contra un par simple en la recta (suma 2) la diferencia seria
2 + (2/s^2) eps^2 + ...; eps_1pct es solo una escala de sensibilidad,
no un umbral de exclusion. Calibracion a altura verificada, no RH.
Este script NO calcula el lado de ceros: no prueba el cierre por si solo.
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

    Lambda(n) <= log n, suma sobre todo n > e^14 dominada por la integral
    en u = log n de u*exp(u/2 - a u^2), a = s^2/2, y esa integral por
    exp(-phi(14))/phi'(14) con phi(u) = a u^2 - u/2 - log u.
    """
    a = s ** 2 / 2
    U = mpf(14)
    phi = a * U ** 2 - U / 2 - log(U)
    dphi = 2 * a * U - mpf('0.5') - 1 / U
    # |cos(G u) + cross_amp| <= 1 + cross_amp
    return (2 * sqrt(2 / pi) * s * (1 + exp(-G ** 2 / (2 * s ** 2)))
            * exp(-phi) / dphi)


def arith(sigma):
    s = mpf(sigma)
    assert G > 24 * s, "puntos de quiebre de quad suponen G > 24s"
    h = lambda r: (exp(-(r - G) ** 2 / (2 * s ** 2))
                   + exp(-(r + G) ** 2 / (2 * s ** 2))
                   + 2 * exp(-(r ** 2 + G ** 2) / (2 * s ** 2)))
    prime = mpf(0)
    cross_amp = exp(-G ** 2 / (2 * s ** 2))
    for u, w in TERMS:
        gu = sqrt(2 / pi) * s * exp(-s ** 2 * u ** 2 / 2) * (cos(G * u) + cross_amp)
        prime += -2 * w * gu
    arch, arch_err = quad(
        lambda r: h(r) * (digamma(mpf('0.25') + 1j * r / 2).real - log(pi)),
        [0, 12 * s, G - 12 * s, G, G + 12 * s], error=True)
    return (h(1j / 2) + h(-1j / 2)), prime, arch / pi, arch_err / pi, cross_amp


if __name__ == '__main__':
    for sig in ('1', '0.8', '0.7', '0.6'):
        s = mpf(sig)
        d, p, a, aerr, c = arith(sig)
        total = (d + p + a).real
        coeff = 2 / s ** 2
        eps = sqrt(mpf('0.01') * total / coeff)
        print(f"sigma={sig} fondo={mp.nstr(total, 12)} P={mp.nstr(p, 10)} "
              f"A={mp.nstr(a, 12)} coef={mp.nstr(coeff, 8)} "
              f"eps_1pct={mp.nstr(eps, 8)} cruzado_amp={mp.nstr(c, 3)} "
              f"cola_prima<={mp.nstr(prime_tail_bound(s), 3)} "
              f"err_quad~{mp.nstr(aerr, 3)}")
