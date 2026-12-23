"""Cierre contra el lado de ceros, G=1000. Requiere mpmath.

Lee gamma_zetazero_dps35.csv (primeros 2010 ceros, gamma = Im(rho),
generados con mpmath zetazero a dps=35; gamma_max = 2525.688) y suma
2*h(gamma) para cada familia concentrada. Compara contra el fondo
aritmetico D+P+A de los scripts weil_*.py. La diferencia es del
tamano de la cola prima truncada en u=14 (y de la cola de ceros
omitida, despreciable a esta altura). Calibracion a altura verificada,
no evidencia sobre ceros no verificados.
"""
import csv
import sys

from mpmath import mp, mpf, exp, sin

mp.dps = 35
G = mpf(1000)
S = mpf('0.7')
ALPHA = mpf(10) / 7


def load_gammas(path):
    gammas = []
    with open(path) as f:
        for row in csv.reader(f):
            try:
                gammas.append(mpf(row[-1]))
            except (ValueError, IndexError):
                pass
    return gammas


def families():
    s = S
    yield ('original', lambda r: exp(-(r - G) ** 2 / (4 * s ** 2))
           + exp(-(r + G) ** 2 / (4 * s ** 2)), '2.72616286603')
    yield ('nodo', lambda r: ((r - G) / s) * exp(-(r - G) ** 2 / (4 * s ** 2))
           + ((r + G) / s) * exp(-(r + G) ** 2 / (4 * s ** 2)),
           '2.81981431369515')
    yield ('cubica', lambda r: ((r - G) / s - ((r - G) / s) ** 3 / 10)
           * exp(-(r - G) ** 2 / (4 * s ** 2))
           + ((r + G) / s - ((r + G) / s) ** 3 / 10)
           * exp(-(r + G) ** 2 / (4 * s ** 2)), '1.3450052755')
    for s3 in ('0.5', '0.6', '0.7', '1', '2'):
        w = mpf(s3)
        fondo = {'0.5': '0.330369026783', '0.6': '0.595313093203',
                 '0.7': '0.926087817029', '1': '1.90402737948',
                 '2': '4.28512199632'}[s3]
        yield (f'seno s3={s3}',
               lambda r, w=w: sin(ALPHA * (r - G))
               * exp(-(r - G) ** 2 / (4 * w ** 2))
               + sin(ALPHA * (r + G)) * exp(-(r + G) ** 2 / (4 * w ** 2)),
               fondo)


if __name__ == '__main__':
    path = sys.argv[1] if len(sys.argv) > 1 else 'gamma_zetazero_dps35.csv'
    gammas = load_gammas(path)
    print(f"ceros={len(gammas)} gamma_max={mp.nstr(gammas[-1], 12)}")
    for name, phi, fondo in families():
        total = sum(2 * phi(g) ** 2 for g in gammas)
        print(f"{name} lado_ceros={mp.nstr(total, 15)} "
              f"fondo={fondo} dif={mp.nstr(total - mpf(fondo), 3)}")
