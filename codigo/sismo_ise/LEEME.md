# sismo_ise — Evaluación sísmica de edificios aporticados con OpenSeesPy

Herramienta desarrollada para la tesis *«Influencia de la interacción suelo–estructura en el desempeño sísmico del
Pabellón de Aulas Módulo 2A EPIC-UNSCH al añadir un nivel: análisis pushover comparativo»* (J. L. Gomez Huamani, UNSCH).

Un edificio se describe en **un solo archivo Excel**. Con él, la herramienta arma el modelo 3D en OpenSees y hace el análisis
sísmico de la Norma E.030-2026; luego la interacción suelo–estructura, el pushover, el desempeño y la verificación de zapatas.
**El manual de usuario completo está en `MANUAL.md` (y `MANUAL.pdf`).**

| Etapa | Contenido | Estado |
|---|---|---|
| 1 | Plantilla Excel, validación de datos, modelo 3D lineal, análisis E.030 | lista |
| 2 | Resortes de cimentación (ASCE 41-23), pushover 2D (fibras / híbrido), desempeño (ATC-40, FEMA 440, ASCE 41-23) | lista |
| 3 | Verificación de zapatas (E.050, E.060), cabeceo y giros (ASCE 41-23, Tabla 8-8) y gráficos | lista |
| 4 | Cuadernos 01 a 03, manual de usuario, validación contra la tesis | lista (v1.0) |

## Contenido

```
sismo_ise/            el paquete
  entrada.py          lee, valida y escribe la plantilla Excel
  modelo3d.py         construye el modelo 3D en OpenSees a partir de los datos
  e030.py             modal, estático, espectral, derivas, irregularidades, cortante mínimo
  graficos.py         figuras de la etapa 1 (modelo, modos, planta CM/CR, espectro, derivas, reparto de cortante)
  nolineal.py         materiales (Mander, Steel02), secciones de fibras, armado, resortes ASCE 41-23
  modelo2d.py         reconoce los pórticos, arma el modelo 2D no lineal (fibras o híbrido), gravedad, modal, pushover
  desempeno.py        ATC-40, FEMA 440, ASCE 41-23; estado de rótulas; niveles de desempeño
  zapatas.py          reacciones 3D, E.050, E.060, cabeceo (Mc) y giros (Tabla 8-8)
  graficos_nl.py      figuras de las etapas 2 y 3
  ejecutar.py         etapa1, etapa2, etapa3 y todo: datos -> validación -> análisis -> Excel + figuras
ejemplos/
  plantilla_vacia.xlsx                plantilla para un edificio nuevo
  Modulo2A/Modulo2A_2N.xlsx, _3N.xlsx  ejemplo resuelto de la tesis
  Edificio_prueba/Edificio_prueba_4P.xlsx  edificio regular de 4 pisos (prueba de generalidad)
cuadernos/01_modelo_y_E030.ipynb      etapa 1 paso a paso (Colab)
cuadernos/02_pushover_y_desempeno.ipynb   etapa 2 paso a paso
cuadernos/03_zapatas.ipynb            etapa 3 paso a paso
validacion/verificar_instalacion.py   comprueba que su instalación reproduce la tesis (etapas 1 a 3)
validacion/validar_etapas23.py        comparación completa con la tesis -> validacion_etapas23.md
validacion/crear_*.py                 cómo se generaron los ejemplos y los cuadernos (crear_ejemplo_modulo2A.py y luego
                                      crear_ejemplo_modulo2A_nl.py, que necesita la carpeta ise/ del anexo de la tesis)
MANUAL.md / MANUAL.pdf                manual de usuario
```

## Instalación

```bash
pip install -r requirements.txt
python validacion/verificar_instalacion.py      # debe terminar con "la instalación reproduce la tesis"
```

En Google Colab: suba la carpeta completa (o clone el repositorio) y ejecute `!pip install openseespy openpyxl shapely`.

## Uso rápido

```bash
python -m sismo_ise.ejecutar ejemplos/Modulo2A/Modulo2A_3N.xlsx resultados_3N todo      # o 1, 2, 3 para una sola etapa
```

o en Python:

```python
from sismo_ise import ejecutar
M = ejecutar.etapa1("mi_edificio.xlsx", "resultados")      # E.030: resultados_E030.xlsx y figuras
P = ejecutar.etapa2("mi_edificio.xlsx", "resultados")      # pushover y desempeño: resultados_pushover_desempeno.xlsx
Z = ejecutar.etapa3("mi_edificio.xlsx", "resultados", P)   # zapatas: resultados_zapatas.xlsx
```

## Cómo preparar un edificio nuevo

1. Copie `ejemplos/plantilla_vacia.xlsx`. Lea la hoja **LEEME** de la plantilla: explica cada hoja y cada columna.
2. Llene las celdas en azul. Unidades: **tf, m, s** (f'c en kg/cm²).
   - **Puntos:** todas las intersecciones de ejes que tengan columna o nudo de viga.
   - **Secciones:** `rect` (b, h), `poli` (rectángulos en la hoja *Rectangulos*, para T, L, etc.) o `variable` (de una sección a otra).
     En columnas, el eje local 2 es X global y el 3 es Y global; `h` va a lo largo del eje 2.
   - **Columnas y Vigas:** una fila por elemento **y por piso**. El *piso* de una columna es el piso en cuyo techo termina.
     Vigas curvas: un punto intermedio del arco en *Xm, Ym*.
   - **Losas:** contorno (puntos en orden, separados por comas), dirección del aligerado (X, Y o 2D) y cargas por piso.
     Las cargas no incluyen el peso propio de vigas y columnas, que el modelo calcula.
   - **E030:** parámetros del sitio y del sistema. Empiece con `Ia = Ip = 1`.
3. Corra el análisis. Revise primero los **avisos y errores de validación** y el **peso sísmico por piso** contra su metrado.
4. Revise la hoja *Verificaciones*. Si aparece una irregularidad, ponga los factores `Ia`, `Ip` correspondientes, `Vmin = 0.90` y
   `fac_deriva = 0.85`, y **vuelva a correr**: los resultados dependen de R = R0·Ia·Ip.
5. Para las etapas 2 y 3, llene además las hojas **No_lineal, Armado_columnas, Armado_vigas, Suelo y Zapatas**
   (y, si quiere la posición exacta de las barras, **Barras_columnas**). El manual explica cada parámetro.

## Qué calcula la etapa 1

- Propiedades de secciones (también T, L y variables), zonas rígidas con la geometría real, elementos Timoshenko.
- Peso sísmico, centro de masa e inercia rotacional por piso; diafragma rígido; base empotrada.
- Análisis modal con masa participativa; centro de rigidez.
- Sismo estático con excentricidad accidental; análisis espectral CQC con 100 % + 30 % y excentricidad (art. 45).
- Escala del cortante dinámico, derivas inelásticas, rigidez de entrepiso, irregularidades de piso blando, torsión y masa.
- Comparación de dos configuraciones (periodos, MAC, rigidez), usada para el objetivo a de la tesis.

## Validación

- **Etapa 1, Módulo 2A (2 y 3 niveles):** reproduce los resultados del código usado en la tesis con diferencia nula
  (periodos, pesos, cortantes, derivas, irregularidad torsional). Ver `validacion/validacion_etapa1.json`.
- **Etapas 2 y 3, Módulo 2A** (versión final de la tesis: Df = 2.40 m y módulo de elasticidad esperado en los modelos no lineales):
  pushover (8 curvas) con diferencias de 1.7 % como máximo; desplazamientos de desempeño con 0.05 cm como máximo; verificación
  de zapatas idéntica; 127 de 128 niveles de giro iguales. Ver `validacion/validacion_etapas23.md`.
- **Edificio de prueba de 4 pisos:** peso sísmico del piso típico 160.46 tf, igual al metrado manual; centro de rigidez en el centro
  de masa por simetría; C y k del sismo estático conforme a la E.030.

## Alcance y limitaciones

- Pórticos de concreto armado con diafragma rígido por piso. No modela muros, losas como placas ni diafragmas flexibles.
- Base empotrada en la etapa 1 (la interacción suelo–estructura se añade en la etapa 2 con resortes lineales por zapata).
- El pushover es 2D por dirección (pórticos en serie); vigas curvas y secciones excluidas no entran al modelo 2D.
- Los parámetros de vigas de la Tabla 10-7 de la ASCE 41-23 los da el usuario (hoja No_lineal).
- Las irregularidades de piso blando, torsión y masa se calculan; las demás (geométrica vertical, discontinuidad, esquinas entrantes,
  diafragma, sistemas no paralelos) debe revisarlas el usuario.
- OpenSees muestra un aviso sobre el solucionador `fullGenLapack`: es esperado (se usa por exactitud; el modelo condensado es pequeño).
