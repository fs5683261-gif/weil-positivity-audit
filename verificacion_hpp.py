"""Ceros de h''(G+delta) en las cuatro familias concentradas, G=1000, s=0.7.

Pydroid/mpmath. Incluye los terminos espejo en phi; h = phi^2.
Verificacion numerica a 30 digitos, no certificacion por intervalos.
"""
from mpmath import mp, mpf, exp, sin, diff, findroot

mp.dps = 30
G = mpf(1000)
s = mpf("0.7")
alpha = mpf(10) / 7


def make_h(kind):
    if kind == "original":
        phi = lambda r: exp(-(r - G) ** 2 / (4 * s**2)) + exp(-(r + G) ** 2 / (4 * s**2))
    elif kind == "nodo":
        phi = lambda r: ((r - G) / s * exp(-(r - G) ** 2 / (4 * s**2))
                         + (r + G) / s * exp(-(r + G) ** 2 / (4 * s**2)))
    elif kind == "cubica":
        P = lambda x: x - x**3 / 10
        phi = lambda r: (P((r - G) / s) * exp(-(r - G) ** 2 / (4 * s**2))
                         + P((r + G) / s) * exp(-(r + G) ** 2 / (4 * s**2)))
    elif kind == "seno":
        phi = lambda r: (sin(alpha * (r - G)) * exp(-(r - G) ** 2 / (4 * s**2))
                         + sin(alpha * (r + G)) * exp(-(r + G) ** 2 / (4 * s**2)))
    else:
        raise ValueError(kind)
    return lambda r: phi(r) ** 2


for kind in ("original", "nodo", "cubica", "seno"):
    h = make_h(kind)
    f = lambda d: diff(h, G + d, 2)
    roots = []
    n = 4000
    prev_d = mpf(2) / n
    prev = f(prev_d)
    for i in range(2, n + 1):
        d = mpf(2) * i / n
        v = f(d)
        if v * prev < 0:
            roots.append(findroot(f, (prev_d, d), solver="bisect",
                                  tol=mpf("1e-25"), maxsteps=200))
        prev_d, prev = d, v
    print(kind, "h''(G) =", mp.nstr(f(mpf(0)), 15),
          "ceros en (0,2]:", [mp.nstr(r, 15) for r in roots])
