# Anexo digital de la tesis — Pabellón de Aulas Módulo 2A EPIC-UNSCH

**Influencia de la interacción suelo–estructura en el desempeño sísmico del Pabellón de Aulas Módulo 2A EPIC-UNSCH al añadir un nivel: análisis pushover comparativo**
Bach. Jose Luis Gomez Huamani — Universidad Nacional de San Cristóbal de Huamanga

Aquí están los modelos, el código y los resultados con los que obtuve las tablas y figuras de la tesis. Unidades: tf, m y s, salvo que el archivo diga otra cosa.

## Cómo correrlo

La forma más rápida es el cuaderno **`Tesis_Modulo2A_Colab.ipynb`**: se abre en Google Colab, descarga este repositorio e instala lo necesario. Corre el análisis E.030, la validación con ETABS, los 16 pushover, el desempeño, la prueba pareada con los registros y los giros de las zapatas, en unos minutos.

En una computadora propia (Python 3.10 o superior):

```bash
pip install openseespy numpy scipy matplotlib pandas openpyxl shapely ezdxf
cd codigo/ise
python run_2d.py        # cada script se corre desde su propia carpeta
```

FreeFEM 4.x solo hace falta para `codigo/FreeFEM`. `CODIGO_FUENTE_COMPLETO.pdf` contiene todo el código impreso, para revisarlo sin instalar nada.

## Contenido

| Carpeta | Qué contiene |
|---|---|
| `modelos_ETABS/` | Modelos `.e2k` de 2 y 3 niveles (E.030-2026, R = 4.5) y las tablas exportadas de ETABS |
| `planos_expediente/` | Láminas E-02 del expediente técnico (cimentación, columnas, vigas y aligerado) |
| `codigo/run_s2/` | Modelo 3D en OpenSees, análisis E.030 y validación con ETABS |
| `codigo/acero/` | Lectura del armado de los planos |
| `codigo/ise/` | Modelo 2D de fibras, resortes ASCE/SEI 41-23, pushover, desempeño, medio continuo, tiempo-historia, sensibilidad y reforzamiento |
| `codigo/zap/` | Verificación de las zapatas (E.050, E.060) y cabeceo según la ASCE/SEI 41-23 |
| `codigo/FreeFEM/` | Modelos del suelo en FreeFEM (2D y 3D); ver su `LEEME.md` |
| `codigo/sismo_ise/` | Herramienta general para otros edificios aporticados, a partir de un Excel; ver su `LEEME.md` y `MANUAL.md` |
| `codigo/estilo/` | Estilo de las figuras y `regenerar_figuras.sh` |
| `analisis_complementarios/` | Verificación por cortante, rótulas, suelo estratificado, sismo máximo de 1.5 DE y prueba pareada |

## De la tesis al código

| Parte de la tesis | Script principal | Carpeta |
|---|---|---|
| Modelo 3D y análisis E.030 | `Modulo2A_2N_autonomo.py`, `Modulo2A_3N_autonomo.py`, `e030_ops.py`, `figs_irreg.py` | `run_s2/` |
| Validación ETABS – OpenSees | `validacion_etabs.py`, `mac.py` | `run_s2/` |
| Materiales y armado | `calibracion.py`, `armado.py` | `ise/` |
| Modelo 2D, resortes y pushover (16 casos) | `edificio2d.py`, `pushover2d.py`, `run_2d.py`, `fig_po2d.py` | `ise/` |
| Rótulas concentradas y modelo híbrido | `rotulas_etabs.py`, `run_2d_rot.py`, `run_hib.py` | `ise/` |
| Pushover 3D de verificación | `global3d.py`, `run_g3d.py` | `ise/` |
| Desempeño ATC-40 y tres métodos | `desempeno.py`, `desempeno_metodos.py` | `ise/` |
| Suelo como medio continuo y FreeFEM | `ise_continuo.py`, `ise_dinamico.py`, `ise_freefem.py` | `ise/`, `FreeFEM/` |
| Tiempo-historia con 7 registros | `procesar_registros.py`, `th_registros.py` | `ise/` |
| Sensibilidad y variantes de cimentación | `sensibilidad.py`, `_po_d60.py`, `_po_gg060.py`, `_po_max.py`, `_po_minunif.py` | `ise/` |
| Reforzamiento | `refuerzo.py` | `ise/` |
| Zapatas y cabeceo | `verificar.py`, `run_cabeceo.py`, `asce41_giros.py` | `zap/` |
| Sismo máximo 1.5 DE y prueba pareada | `sismo_maximo_15.py`, `prueba_pareada.py` | `analisis_complementarios/` |

Los scripts que empiezan con `_` repiten un grupo de casos o arman una tabla con resultados ya guardados. El Anexo D de la tesis indica qué archivo produce cada figura y cada tabla.

Los resultados están guardados (`res2d/`, `res_ise/`, `*.json`), así que las figuras se pueden regenerar sin repetir los análisis: `bash codigo/estilo/regenerar_figuras.sh`.

## Licencia

El código es mío y se publica con licencia MIT. Los registros sísmicos (CISMID), los planos del expediente (UNSCH) y los estudios citados conservan los derechos de sus autores.
