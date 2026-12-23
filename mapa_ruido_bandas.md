# Mapa de ruido por bandas de u (2026-12-23, corrido aqui, float64 salvo P exacto)
s=0.7, G en [996,1004] paso 0.1. P exacto nodo G=1000 (mpmath dps30):
-0.0118095381948651, A=2.83162385189001, fondo=2.81981431369515.
Rango/std de P en la ventana: sin nodo 1.3595/0.3754; con nodo 2.3482/0.5202.
Varianza analitica aprox sobre G largo, (1/2)sum c_n^2, por banda u:
sin nodo: [0,2) 87.7%, [2,4) 12.3%, [4,6) ~0.05%, >=6 despreciable; var total 0.4906.
con nodo: [0,2) 27.1%, [2,4) 70.1%, [4,6) 2.8%, >=6 despreciable; var total 0.5085.
O sea: varianza de largo plazo casi igual; el nodo traslada peso de u<2
(oscila lento en la ventana) a u en [2,4) (oscila dentro de la ventana),
por eso el rango corto casi se duplica. Solo 24 potencias primas con u<4
explican ~100% (sin nodo) y 97.2% (con nodo) de la varianza.
Corte: u<=6 ya reproduce rango/std; u>=8 no cambia nada visible.
Bajar el corte no quita ruido: quita terminos que ya no aportan y rompe
la identidad si se baja a u<=4 (P nodo pasa a +0.0792).
Combinacion h=h_sin+a*h_nodo: coeff=(2-4a)/s^2, negativo solo si a>1/2;
varianza larga minima en a=0.112871 (coeff todavia positivo 3.1602).
En a=0.75 coeff=-2.0408 pero var=0.6905, peor relacion coeff/ruido que
el nodo solo (-8.1633, var 0.5085). En este span no hay almuerzo gratis.
