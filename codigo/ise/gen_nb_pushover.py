import nbformat as nbf
R = lambda f: open(f, encoding="utf-8").read()
nb = nbf.v4.new_notebook(); C = []
md = lambda s: C.append(nbf.v4.new_markdown_cell(s))
code = lambda s, o=False: C.append(nbf.v4.new_code_cell(s, metadata={"cellView": "form"} if o else {}))
md("""# Pabellón Módulo 2A EPIC-UNSCH — Objetivo b): capacidad sísmica con y sin interacción suelo–estructura
Pushover **global 3D** en OpenSees, construido sobre el mismo modelo autónomo validado contra ETABS (objetivo a):
misma geometría, zonas rígidas, diafragma rígido, masas y cargas. Se cambian solo tres cosas:

1. **Elementos de fibras** (`dispBeamColumn`, 4 subelementos con extremos de longitud igual a la rótula plástica 0.5h):
   concreto confinado de Mander (Concrete02), acero Steel02, resistencias esperadas de la ASCE 41-23 (f'c×1.5, fy×1.25),
   cortante y torsión elásticos.
2. **Base**: empotrada (C1, C3) o sobre **resortes de cimentación** de la ASCE 41-23 (Figura 8-2, Pais y Kausel) en las 16 zapatas
   aisladas (C2, C4), con Vs = 196 m/s (MASW-04), G/G0 = 0.80 y factores de empotramiento Df = 2.30 m. Límites ×0.5 y ×2.
3. **Gravedad del pushover**: CM + 0.25 CV.

Estado último: primera fibra del núcleo confinado que llega a εcu de Mander, acero a 0.05 o caída al 80 % de Vmax.
Bilinealización de la ASCE 41 (Ke secante a 0.6Vy, áreas iguales). Unidades: tf, m, s.

**Uso:** `Entorno de ejecución ▸ Ejecutar todas`. Cada pushover tarda de 5 a 10 min en Colab; en la celda 3 eliges qué casos correr.
Los resultados ya calculados se pueden subir en la celda 4 (archivos `res3d/*.json`) para graficar sin volver a correr.""")
md("## 0 · Instalar OpenSeesPy")
code("""import sys, subprocess, os
if "google.colab" in sys.modules:
    subprocess.run([sys.executable, "-m", "pip", "-q", "install", "openseespy"], check=False)
os.environ["RUTA_MODELOS"] = "."
os.makedirs("res3d", exist_ok=True)
import openseespy.opensees as ops
print("OpenSeesPy listo")""")
md("## 1 · Modelos autónomos validados (objetivo a)")
code("%%writefile Modulo2A_2N_autonomo.py\n" + R("../ise/opensees/Modulo2A_2N_autonomo.py"))
code("%%writefile Modulo2A_3N_autonomo.py\n" + R("../ise/opensees/Modulo2A_3N_autonomo.py"))
md("""## 2 · Código del objetivo b)
- `pushover2d.py`: materiales (Mander, Steel02), armado de los planos, zapatas, **resortes ASCE 41**, secciones de fibras,
  estado último y bilinealización. También contiene el pórtico 2D del eje C usado como verificación.
- `global3d.py`: modelo global 3D no lineal (parcha el modelo validado), análisis modal con la rigidez tangente y pushover.""")
code("%%writefile pushover2d.py\n" + R("pushover2d.py"))
code("%%writefile global3d.py\n" + R("global3d.py"))
code("%%writefile figuras_tesis.py\n" + R("../ise/opensees/figuras_tesis.py"))
md("## 3 · Parámetros y casos")
code("""#@title 3. Suelo y casos a correr
import pushover2d as P2
P2.SUELO.update(Vs0 = 196.0,   #@param {type:"number"}
                gamma = 1.71,  #@param {type:"number"}
                nu = 0.30,     #@param {type:"number"}
                G_G0 = 0.80,   #@param {type:"number"}
                Df = 2.30)     #@param {type:"number"}
CORRER = "principales"  #@param ["principales", "todos", "ninguno"]
DERIVA_TECHO_MAX = 0.03  #@param {type:"number"}
PASO = 0.003  #@param {type:"number"}
CASOS = []
for nom, n, base, fk in [("C1",2,"rigida",1.0),("C2",2,"ise",1.0),("C3",3,"rigida",1.0),("C4",3,"ise",1.0)]:
    for dr in ("X","Y"):
        for pat in ("modal","uniforme"): CASOS.append((nom,n,base,fk,dr,pat))
for nom, n, fk in [("C2-LI",2,0.5),("C2-LS",2,2.0),("C4-LI",3,0.5),("C4-LS",3,2.0)]:
    for dr in ("X","Y"): CASOS.append((nom,n,"ise",fk,dr,"modal"))
if CORRER == "principales": CASOS = [c for c in CASOS if c[5] == "modal" and "-" not in c[0]]
if CORRER == "ninguno": CASOS = []
print(len(CASOS), "casos:", [f"{c[0]} {c[4]} {c[5]}" for c in CASOS])""", True)
md("## 4 · (Opcional) subir resultados ya calculados (`*.json`)")
code("""if "google.colab" in sys.modules and CORRER == "ninguno":
    from google.colab import files
    for nombre, data in files.upload().items(): open(os.path.join("res3d", nombre), "wb").write(data)""")
md("## 5 · Modos iniciales (comprobación contra el modelo validado)")
code("""import warnings; warnings.filterwarnings("ignore")
import global3d as G, numpy as np
for n in (2, 3):
    for base in ("rigida", "ise"):
        M = G.construir(n, base); G.gravedad(M); T = G.modal(M)
        print(f"{n} niveles, base {base:6s}: T1..T3 = {np.round(T[:3], 3)} s")
print("Modelo elástico validado: 2N 0.408/0.390/0.317 s · 3N 0.495/0.477/0.392 s")""")
md("## 6 · Pushover")
code("""import json, time
for nom, n, base, fk, dr, pat in CASOS:
    f = f"res3d/{nom}_{dr}_{pat}.json"
    if os.path.exists(f): continue
    t0 = time.time()
    M = G.construir(n, base, factor_k=fk); G.gravedad(M); T = G.modal(M)
    cur, der = G.pushover(M, dr, pat, deriva_techo=DERIVA_TECHO_MAX, du=PASO)
    dfm = M["deform"]; iu, causa = P2.estado_ultimo(cur, dfm); b = P2.bilineal(cur, iu=iu); b["causa"] = causa
    inv = {x: e for e, t in M["SUBE"].items() for x in t}
    gob = M["gob"][iu - 1] if iu >= 1 else None; eg = M["ELEM"][inv[gob] - 1] if gob in inv else None
    R = dict(caso=nom, n=n, base=base, fk=fk, dir=dr, patron=pat, T=T, part=[[p[0], p[1]] for p in M["part"]],
             W=sum(M["W_PISO"].values()), H=M["Z"][M["NIV"][-1]], curva=cur.tolist(), der=der.tolist(), deform=dfm.tolist(),
             rot=M["rot"].tolist(), iu=iu, bil=b, gob=[str(x) for x in eg] if eg else None, resortes=M.get("SUELO_RES", {}))
    json.dump(R, open(f, "w"), default=float)
    print(nom, dr, pat, f"T1={T[0]:.3f} Vmax={b['Vmax']:.1f} Ke={b['Ke']:.0f} Vy={b['Vy']:.1f} du={b['du']:.3f} mu={b['mu']:.2f} ({causa}) {time.time()-t0:.0f}s")""")
md("## 7 · Curvas de capacidad y tabla resumen")
code(R("fig_g3d.py").replace('sys.path.insert(0, "../ise/opensees")\n', ""))
code("""from IPython.display import Image, display
for dr in ("X", "Y"):
    if os.path.exists(f"curvas_capacidad_3D_{dr}.png"): display(Image(f"curvas_capacidad_3D_{dr}.png", width=800))""")
md("## 8 · Descargar")
code("""import shutil
shutil.make_archive("objetivo_b_resultados", "zip", ".", "res3d")
if "google.colab" in sys.modules:
    from google.colab import files; files.download("objetivo_b_resultados.zip")""")
nb["cells"] = C
nb.metadata["colab"] = {"provenance": []}; nb.metadata["kernelspec"] = {"name": "python3", "display_name": "Python 3"}
nbf.write(nb, "Modulo2A_Pushover_ISE_ObjetivoB.ipynb"); print("ok")
