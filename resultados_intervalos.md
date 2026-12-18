# Certificación intervalar de S_n(T), lado aritmético

Ejecutado en Muse con python-flint 0.9.0, Arb a 320 bits.
Integral finita con `acb.integral`; cola gamma acotada con Binet y gamma incompleta;
cola prima acotada con Lambda(m)<=log m, monotonía e integral gaussiana.

| T | n | S_n(T) certificado | L>0 |
|---:|---:|---|---|
| 0.01 | 0 | 0.299396022507559155789163943544 +/- 1.97e-31 | sí |
| 0.01 | 1 | 67.4584912112369626020239249248 +/- 4.78e-29 | sí |
| 0.01 | 2 | 17246.1028251319508444913526238 +/- 3.94e-26 | sí |
| 0.03 | 0 | 0.00499227469697598720121592637283 +/- 3.70e-33 | sí |
| 0.03 | 1 | 0.998260735427090711560739592247 +/- 1.40e-31 | sí |
| 0.03 | 2 | 199.820551869126664674334920083 +/- 4.34e-28 | sí |
| 0.1 | 0 | 4.20959959164470256897940391015e-9 +/- 4.00e-39 | sí |
| 0.1 | 1 | 8.41037817108005041593414725499e-7 +/- 4.84e-37 | sí |
| 0.1 | 2 | 0.000168031328024981153268477486616 +/- 1.70e-34 | sí |
| 0.3 | 0 | 1.86492930962124466605406733e-26 +/- 5.72e-53 | sí |
| 0.3 | 1 | 3.7259507499947769103283014e-24 +/- 5.69e-50 | sí |
| 0.3 | 2 | 7.4440939502452941984653112e-22 +/- 9.45e-48 | sí |

Esto certifica el signo en estos 12 puntos del lado aritmético, supuesta la identidad explícita de Weil. No demuestra RH.
