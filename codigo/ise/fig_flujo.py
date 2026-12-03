import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import sys; sys.path.insert(0, "../ise/opensees")
try:
    import figuras_tesis as ft; ft.estilo_tesis()
except Exception: pass
pasos = [
 ("1. Modelo validado (objetivo a)", "Geometría, masas y cargas del expediente;\nperiodos y derivas iguales a ETABS"),
 ("2. Materiales", "Concreto de Mander (Concrete04) con f'ce = 1.5 f'c;\nacero Steel02 con fye = 1.25 fy"),
 ("3. Secciones de fibras", "Núcleo confinado, recubrimiento y barras del expediente;\n4 subelementos, extremos de longitud 0.5h"),
 ("4. Base", "Empotrada  o  resortes ASCE 41-23 (Fig. 8-2)\ncon corrección por profundidad (Gazetas, 1991)"),
 ("5. Gravedad", "CM + 0.25 CV en 10 pasos; cargas axiales\nde columnas iguales a las del modelo 3D"),
 ("6. Modos", "Rigidez tangente condensada al diafragma:\nperiodo T1 y forma φ1"),
 ("7. Carga lateral", "Fi proporcional a mi·φi1 en el nudo maestro de cada nivel"),
 ("8. Control de desplazamiento", "Incrementos de 2 mm en el techo; en cada paso:\nV basal, derivas y deformación de cada rótula"),
 ("9. Estado último", "Núcleo en εcu, barra en 0.05 o caída al 80 % de Vmax"),
 ("10. Bilineal ASCE 41", "Ke secante a 0.6Vy, áreas iguales → Ke, Vy, Vmax, δu, μ"),
]
fig, ax = plt.subplots(figsize=(16 / 2.54, 15 / 2.54)); ax.axis("off"); ax.set_xlim(0, 2); ax.set_ylim(-0.4, len(pasos) / 2 + 0.2)
col = ["#E8F1FA", "#FDEBD9"]
for k, (t, d) in enumerate(pasos):
    c, r = k % 2, k // 2
    x = 0.05 + c * 1.0; y = len(pasos) / 2 - 0.5 - r * 1.0 + (0.0 if c == 0 else -0.5) * 0 
    y = len(pasos) / 2 - 0.45 - r
    if c == 1: x = 1.03
    box = FancyBboxPatch((x, y - 0.33), 0.92, 0.66, boxstyle="round,pad=0.02,rounding_size=0.04", fc=col[0] if k < 4 else (col[1] if k < 9 else "#E3F4EC"), ec="0.4", lw=0.8)
    ax.add_patch(box)
    ax.text(x + 0.46, y + 0.17, t, ha="center", va="center", fontsize=8, fontweight="bold")
    ax.text(x + 0.46, y - 0.10, d, ha="center", va="center", fontsize=6.7)
    if k < len(pasos) - 1:
        if c == 0: ax.annotate("", xy=(1.03, y), xytext=(0.97, y), arrowprops=dict(arrowstyle="->", lw=0.9))
        else: ax.annotate("", xy=(0.51, y - 0.52), xytext=(1.49, y - 0.35), arrowprops=dict(arrowstyle="->", lw=0.9, connectionstyle="arc3,rad=0.0"))
fig.savefig("flujo_pushover.pdf", bbox_inches="tight"); fig.savefig("flujo_pushover.png", dpi=300, bbox_inches="tight")
