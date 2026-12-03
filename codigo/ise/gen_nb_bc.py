import nbformat as nbf, json
R = lambda f: open(f, encoding="utf-8").read()
nb = nbf.v4.new_notebook(); C = []
md = lambda s: C.append(nbf.v4.new_markdown_cell(s))
code = lambda s: C.append(nbf.v4.new_code_cell(s))
md("""# Pabellón Módulo 2A EPIC-UNSCH — Objetivos b) y c)
**b)** Curvas de capacidad (pushover) con base rígida y con interacción suelo–estructura (ISE) en un **modelo 2D de elementos finitos**.
**c)** Nivel de desempeño del pabellón con un nivel adicional, con y sin ISE, para los sismos de servicio, diseño y máximo de **ATC-40**.

Pasos:
1. Calibración de materiales: Mander (Concrete04) y acero Steel02, momento–curvatura.
2. Resortes de cimentación de la ASCE 41-23 (Figura 8-2) con corrección por profundidad (Gazetas, 1991).
3. Pushover 2D: pórticos en serie unidos por el diafragma, en X e Y, para 2N y 3N, con base rígida e ISE (y límites ×0.5 y ×2).
4. Curvas de capacidad, bilineal ASCE 41 y variaciones de Ke, Vmax y μ.
5. Espectro de capacidad ATC-40 (procedimiento A), punto de desempeño, derivas, rótulas y mecanismo.

Unidades: tf, m, s. **Uso:** `Entorno de ejecución ▸ Ejecutar todas` (unos 15 min para los 16 pushover).""")
md("## 0 · Instalar")
code("""import sys, subprocess, os
if "google.colab" in sys.modules:
    subprocess.run([sys.executable, "-m", "pip", "-q", "install", "openseespy"], check=False)
os.environ["RUTA_MODELOS"] = "."; os.makedirs("res2d", exist_ok=True)
print("listo")""")
md("## 1 · Archivos: modelos validados, datos del modelo 3D y código")
for f, ruta in (("Modulo2A_2N_autonomo.py", "../ise/opensees/Modulo2A_2N_autonomo.py"), ("Modulo2A_3N_autonomo.py", "../ise/opensees/Modulo2A_3N_autonomo.py"),
                ("figuras_tesis.py", "../ise/opensees/figuras_tesis.py"), ("pushover2d.py", "pushover2d.py"), ("edificio2d.py", "edificio2d.py"),
                ("desempeno.py", "desempeno.py"), ("datos3d.json", "datos3d.json"), ("armado.py", "armado.py"),
                ("columnas_modulo2A.json", "columnas_modulo2A.json"), ("armado_dwg.py", "../acero/armado_dwg.py"), ("rotulas_etabs.py", "rotulas_etabs.py")):
    code(f"%%writefile {f}\n" + R(ruta))
md("""## 2 · Paso 1: armado del expediente, calibración de materiales y momento–curvatura
Las barras de las columnas se leyeron de la lámina E-02 del expediente técnico de liquidación (posición y diámetro de cada barra) y el acero de las vigas de los cortes y elevaciones de la lámina E-03. `columnas_modulo2A.json` guarda lo leído.""")
code("%%writefile fig_armado.py\n" + R("../acero/fig_armado.py"))
code("""%run fig_armado.py
from IPython.display import Image, display
for f in ("armado_columnas.png", "armado_vigas_cortes.png"): display(Image(f, width=800))""")
code("%%writefile calibracion.py\n" + R("calibracion.py"))
code("""import warnings; warnings.filterwarnings("ignore")
%run calibracion.py
from IPython.display import Image, display
for f in ("fig_mander.png", "fig_acero.png", "fig_momento_curvatura.png"): display(Image(f, width=750))""")
md("## 3 · Paso 2: resortes de cimentación con corrección por profundidad")
code("%%writefile fig_resortes.py\n" + R("fig_resortes.py"))
code("""%run fig_resortes.py
display(Image("fig_resortes.png", width=800))""")
md("## 4 · Paso 3: pushover 2D (16 casos)")
code("%%writefile run_2d.py\n" + R("run_2d.py"))
code("""import subprocess
subprocess.run([sys.executable, "run_2d.py", "0", "1"])
print(sorted(os.listdir("res2d")))""")
md("## 5 · Paso 4: curvas de capacidad y variaciones por la ISE")
code("%%writefile fig_po2d.py\n" + R("fig_po2d.py"))
code("""%run fig_po2d.py
display(Image("curvas_capacidad_2D.png", width=800))""")
code("%%writefile fig_eventos.py\n" + R("fig_eventos.py"))
code("""%run fig_eventos.py
display(Image("pushover_eventos.png", width=800))""")
md("## 6 · Paso 5: desempeño ATC-40, derivas y formación de rótulas")
code("%%writefile fig_desempeno.py\n" + R("fig_desempeno.py"))
code("""%run fig_desempeno.py
for f in ("espectro_capacidad_ATC40.png", "derivas_desempeno.png"): display(Image(f, width=800))""")
code("%%writefile fig_rotulas.py\n" + R("fig_rotulas.py"))
code("""%run fig_rotulas.py
for c in ("C3_Y", "C4_Y", "C3_X", "C4_X"): display(Image(f"rotulas_{c}.png", width=800))""")
md("""## 7 · Paso 6: pushover con rótulas concentradas, como en ETABS
Elementos elásticos con 0.3 EcIg y rótulas automáticas de la ASCE 41 (A-B-C-D-E) en las caras de los nudos; My con la sección de fibras del armado del plano.
Salidas como ETABS: propiedades de rótula, tabla *Pushover Curve* por paso y deformadas con los colores B, IO, LS, CP, C, D, E.""")
code("%%writefile run_2d_rot.py\n" + R("run_2d_rot.py"))
code("""os.makedirs("res2d_rot", exist_ok=True)
subprocess.run([sys.executable, "run_2d_rot.py", "0", "1"])""")
code("%%writefile etabs_salidas.py\n" + R("etabs_salidas.py"))
code("""%run etabs_salidas.py
for f in ("etabs_rotula_propiedades.png", "etabs_deformada_C4_Y.png", "fibras_vs_rotulas.png"): display(Image(f, width=800))
import pandas as pd; pd.read_excel("etabs_tablas_pushover.xlsx", sheet_name="PUSH C4_Y").head(40)""")
md("## 8 · Descargar")
code("""import shutil, glob
os.makedirs("salida", exist_ok=True)
for f in glob.glob("*.png") + glob.glob("*.pdf") + glob.glob("*.json") + glob.glob("*.xlsx"): shutil.copy(f, "salida")
shutil.make_archive("objetivos_b_c", "zip", "salida")
if "google.colab" in sys.modules:
    from google.colab import files; files.download("objetivos_b_c.zip")""")
nb["cells"] = C; nb.metadata["kernelspec"] = {"name": "python3", "display_name": "Python 3"}
nbf.write(nb, "Modulo2A_ObjetivosB_C_2D.ipynb"); print("ok")
