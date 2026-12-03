import nbformat as nbf
nb = nbf.v4.new_notebook(); C = []
md = lambda s: C.append(nbf.v4.new_markdown_cell(s)); code = lambda s: C.append(nbf.v4.new_code_cell(s))
md("""# Módulo 2A – Interacción suelo–estructura: el suelo como medio continuo
Método directo (suelo de elementos finitos) frente a subestructuras (resortes) y base empotrada.
Efecto **inercial** (alargamiento del periodo, amortiguamiento) y **cinemático** (filtrado del movimiento por la cimentación).

Módulos: `ise_continuo.py` (malla, bordes, zapatas, calibración), `ise_dinamico.py` (sismo, deconvolución, tiempo-historia),
`ise_teoria.py` (impedancias, NIST/ASCE 41-23), `ise_post.py` (gráficos). Unidades tf, m, s.""")
code("""import json, numpy as np
from IPython.display import Image, display
import ise_continuo as C, edificio2d as E
P = C.props(); print({k: round(v, 3) for k, v in P.items()})
print("Periodo del estrato Ts = 4H/Vs = %.2f s (Tp del perfil S2 = 0.60 s)" % P["Ts"])""")
md("## 1. Malla del medio continuo y calibración del espesor equivalente")
code("""filas = C.filas_zapatas("Y"); xs, zs = C.malla(filas)
print(len(xs), "x", len(zs), "nudos;", "dominio", round(xs[0], 1), "a", round(xs[-1], 1), "m")
cal = json.load(open("ise_calibracion_Y.json")); print("t_eq =", round(cal["t_eq"], 1), "m")
# para recalcular: cal = C.calibrar("Y")
display(Image("fig_ise_malla_continuo.png"))""")
md("## 2. Periodos: empotrado, resortes y medio continuo (≈ 1 min)")
code("""for n in (2, 3):
    T_r = C.modal_flex(E.modelo(n, "Y", "rigida"))[0]
    T_s = C.modal_flex(E.modelo(n, "Y", "ise"))[0]
    T_c = C.modal_flex(C.modelo_continuo(n, "Y", con_masa=False))[0]
    print(f"{n}N: empotrado {T_r:.3f} s | resortes {T_s:.3f} s ({T_s/T_r:.2f}) | continuo {T_c:.3f} s ({T_c/T_r:.2f})")""")
md("## 3. Columna de suelo, sismo de entrada y bulbo de presiones")
code("""display(Image("fig_ise_columna_suelo.png")); display(Image("fig_ise_bulbo_3N.png"))
# regenerar: !python ise_dinamico.py sismo   ;   import ise_post as PO; PO.fig_bulbo(3)""")
md("## 4. Impedancias dinámicas e interacción inercial")
code("""display(Image("fig_ise_impedancias.png")); display(Image("fig_ise_inercial.png"))
th = json.load(open("ise_teoria.json"))
for n in ("2", "3"):
    b = th["base"][n]; print(n, "N: β0 =", round(100 * b["beta"]["beta0"], 1), "%  βf =", round(100 * b["beta"]["beta_f"], 1), "%")""")
md("## 5. Tiempo-historia (ya calculado; cada análisis continuo tarda ~25 min)\n`python ise_dinamico.py continuo 3`, `python ise_dinamico.py resortes 3`, `python ise_dinamico.py empotrado 3`")
code("""import ise_post as PO
print(json.dumps(PO.fig_inercial_th(3), indent=1))
display(Image("fig_ise_respuesta_3N.png")); display(Image("fig_ise_envolventes.png"))""")
md("## 6. Interacción cinemática y el suelo durante el sismo")
code("""print(PO.fig_cinematica(3)); display(Image("fig_ise_cinematica_3N.png"))
PO.fig_campo(3); display(Image("fig_ise_campo_deformado_3N.png"))
display(Image("anim_ise_continuo_3N.gif"))""")
md("## 7. Curvas de capacidad sobre el medio continuo\n`python ise_po_continuo.py 3`")
code("""print(json.dumps(PO.fig_pushover(), indent=1)); display(Image("fig_ise_pushover_continuo.png"))""")
nb["cells"] = C
nbf.write(nb, "Modulo2A_ISE_medio_continuo.ipynb")
