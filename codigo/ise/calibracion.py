# -*- coding: utf-8 -*-
"""Paso 1 del objetivo b): calibración de los modelos constitutivos y momento-curvatura de las secciones tipo.
Genera: fig_mander.png/pdf, fig_acero.png/pdf, fig_momento_curvatura.png/pdf y calibracion.json."""
import json, math, sys
import numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import openseespy.opensees as ops
sys.path.insert(0, "../ise/opensees")
import pushover2d as P2, edificio2d as E, armado as ARM
try:
    import figuras_tesis as ft; ft.estilo_tesis()
except Exception: pass
g = 9.80665
D = P2.datos(3); Ec = D["Ec"]; SECC = D["SECCIONES"]
M = P2.MAT; rec = M["recub_col"]
fco = M["fc"] * M["k_fc"]; fyh = M["fyh"] * M["k_fy"]; Ab = M["d_estribo"] * 1e4   # kg/cm², cm²
Ec_kg = Ec / 10; eco = 0.002
NUCLEOS = {   # núcleo (bc x dc, m) del rectángulo mayor de cada sección, como en el modelo
    "Columnas C-1, C-2 y C-3 (s = 12.5 cm)": (0.30 - 2 * rec, 0.75 - 2 * rec, 12.5),
    "Vigas 30×60 (s = 10 cm)": (0.30 - 2 * rec, 0.60 - 2 * rec, 10.0),
    "Vigas 30×50 (s = 15 cm)": (0.30 - 2 * rec, 0.50 - 2 * rec, 15.0),
}

def mander_props(bc, dc, s):
    rx, ry = 2 * Ab / (s * dc * 100), 2 * Ab / (s * bc * 100)
    fcc, ecc, ecu = P2.mander(fco, fyh, rx, ry, eco=eco)
    fl = 0.75 * (rx + ry) / 2 * fyh
    return dict(bc=bc, dc=dc, s=s, rho_x=rx, rho_y=ry, fl=fl, fcc=fcc, ecc=ecc, ecu=ecu, K=fcc / fco)

def mander_curva(fc, ec, ecu, n=300, esp=None):
    """Curva de Mander et al. (1988): f = fc·x·r/(r − 1 + x^r)."""
    eps = np.linspace(0, ecu, n); Esec = fc / ec; r = Ec_kg / (Ec_kg - Esec); x = eps / ec
    f = fc * x * r / (r - 1 + x ** r)
    if esp:   # no confinado: tramo lineal hasta el desprendimiento εsp
        e2 = 2 * ec; f2 = fc * 2 * r / (r - 1 + 2 ** r)
        m = eps > e2; f[m] = np.maximum(f2 * (esp - eps[m]) / (esp - e2), 0)
    return eps, f

def respuesta_material(args, eps):
    ops.wipe(); ops.uniaxialMaterial(*args)
    ops.testUniaxialMaterial(args[1]); out = []
    for e in eps:
        ops.setStrain(float(e)); out.append(ops.getStress())
    return np.array(out)

# ---------------------------------------------------------------- concreto
cal = {"fco": fco, "eco": eco, "Ec": Ec_kg, "fyh": fyh, "nucleos": {}}
fig, ax = plt.subplots(figsize=(16 / 2.54, 8.5 / 2.54))
cols = ["#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00"]
e_nc, f_nc = mander_curva(fco, eco, 0.006)
ax.plot(1000 * e_nc, f_nc, color="0.35", lw=1.6, label=f"No confinado (f'ce = {fco:.0f} kg/cm²)")
sim = respuesta_material(["Concrete04", 1, -fco, -eco, -0.006, Ec_kg, 0.1 * fco, 0.1 * fco / Ec_kg], -e_nc)
ax.plot(1000 * e_nc[::15], -sim[::15], "o", color="0.35", ms=3, mfc="white")
for (nom, (bc, dc, sv)), c in zip(NUCLEOS.items(), cols):
    p = mander_props(bc, dc, sv); cal["nucleos"][nom] = p
    e, f = mander_curva(p["fcc"], p["ecc"], p["ecu"])
    ax.plot(1000 * e, f, color=c, lw=1.6, label=f"{nom}: f'cc = {p['fcc']:.0f}, εcu = {p['ecu']:.4f}")
    sim = respuesta_material(["Concrete04", 1, -p["fcc"], -p["ecc"], -1.5 * p["ecu"], Ec_kg, 0.1 * fco, 0.1 * fco / Ec_kg], -e)
    ax.plot(1000 * e[::15], -sim[::15], "o", color=c, ms=3, mfc="white")
    ax.plot(1000 * p["ecu"], f[-1], "x", color=c, ms=5)
ax.plot([], [], color="0.3", lw=1.6, label="Mander et al. (1988), analítico")
ax.plot([], [], "o", color="0.3", ms=3, mfc="white", label="Concrete04 en OpenSees (mismos parámetros)")
ax.set_xlabel("Deformación unitaria de compresión (‰)"); ax.set_ylabel("Esfuerzo (kg/cm²)")
ax.set_xlim(0, None); ax.set_ylim(0, None)
ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), fontsize=7, frameon=False)
fig.savefig("fig_mander.pdf", bbox_inches="tight"); fig.savefig("fig_mander.png", dpi=300, bbox_inches="tight"); plt.close(fig)

# ---------------------------------------------------------------- acero
fy = M["fy"] * M["k_fy"]; Es = 2.0e6 * 1.0197   # kg/cm² (200 GPa)
Es = 2.0e8 / g / 10
cal.update(fy_nom=M["fy"], fye=fy, Es=Es, ey=fy / Es, b=0.01)
fig, axs = plt.subplots(1, 2, figsize=(16 / 2.54, 6.8 / 2.54))
eps = np.linspace(0, 0.06, 400)
st = respuesta_material(["Steel02", 1, fy, Es, 0.01, 18, 0.925, 0.15], eps)
axs[0].plot(1000 * eps, st, color="#0072B2", lw=1.6, label="Steel02 (fye = 1.25 fy)")
axs[0].plot([0, 1000 * fy / Es, 60], [0, fy, fy + 0.01 * Es * (0.06 - fy / Es)], color="0.4", lw=0.9, ls=":", label="Bilineal, b = 1 %")
axs[0].axhline(M["fy"], color="0.6", lw=0.8, ls="--"); axs[0].text(30, M["fy"] - 350, "fy nominal = 4200 kg/cm² (ASTM A615 G60)", fontsize=7, color="0.35", ha="center")
axs[0].set_xlabel("Deformación unitaria (‰)"); axs[0].set_ylabel("Esfuerzo (kg/cm²)"); axs[0].set_xlim(0, 60); axs[0].set_ylim(0, 7000)
axs[0].legend(fontsize=7, frameon=False, loc="lower right"); axs[0].set_title("(a) Monotónico", loc="left", fontweight="bold")
cyc = np.concatenate([np.linspace(0, 0.01, 50), np.linspace(0.01, -0.006, 80), np.linspace(-0.006, 0.02, 120), np.linspace(0.02, -0.01, 120)])
st = respuesta_material(["Steel02", 1, fy, Es, 0.01, 18, 0.925, 0.15], cyc)
axs[1].plot(1000 * cyc, st, color="#D55E00", lw=1.2)
axs[1].set_xlabel("Deformación unitaria (‰)"); axs[1].set_title("(b) Cíclico (efecto Bauschinger)", loc="left", fontweight="bold")
axs[1].axhline(0, color="0.7", lw=0.6); axs[1].axvline(0, color="0.7", lw=0.6)
fig.savefig("fig_acero.pdf", bbox_inches="tight"); fig.savefig("fig_acero.png", dpi=300, bbox_inches="tight"); plt.close(fig)

# ---------------------------------------------------------------- momento-curvatura (zeroLengthSection)
N3 = E.datos_3d()["3"]["N"]
def mphi(constructor, N, kmax=0.12, n=240):
    ops.wipe(); ops.model("basic", "-ndm", 2, "-ndf", 3)
    mats = P2.Materiales(Ec); E.MON.clear()
    tag = constructor(mats)
    ops.node(1, 0, 0); ops.node(2, 0, 0); ops.fix(1, 1, 1, 1); ops.fix(2, 0, 1, 0)
    ops.element("zeroLengthSection", 1, 1, 2, tag)
    ops.timeSeries("Constant", 1); ops.pattern("Plain", 1, 1); ops.load(2, -N, 0.0, 0.0)
    ops.system("BandGeneral"); ops.numberer("Plain"); ops.constraints("Plain"); ops.test("NormUnbalance", 1e-8, 50)
    ops.algorithm("Newton"); ops.integrator("LoadControl", 0.0); ops.analysis("Static"); ops.analyze(1)
    ops.timeSeries("Linear", 2); ops.pattern("Plain", 2, 2); ops.load(2, 0.0, 0.0, 1.0)
    ops.integrator("DisplacementControl", 2, 3, kmax / n); out = [(0, 0)]; m = E.MON[tag]; ecu = m["ecu"]; eu = None
    for i in range(n):
        if ops.analyze(1) != 0:
            ops.algorithm("NewtonLineSearch");
            if ops.analyze(1) != 0: break
        k = ops.nodeDisp(2, 3); Mm = ops.getLoadFactor(2); e0 = ops.nodeDisp(2, 1)
        out.append((k, Mm))
        ec = max(-(e0 - y * k) / ecu for y in m["yc"]); es = max(e0 - y * k for y in m["yb"])
        if eu is None and (ec >= 1 or es >= 0.05): eu = len(out) - 1
    out = np.array(out); ey = cal["ey"]
    # fluencia: primera barra en εy
    return out, eu, m

def col(nombre, nivel):
    R_ = SECC[nombre]["rects"] if SECC[nombre]["tipo"] == "poli" else [(-0.15, -0.375, 0.15, 0.375)]
    return lambda mt: E.seccion_columna(mt, 11, R_, 1, 0, 1, rec, barras=ARM.barras_columna(nombre, R_, nivel))
def vig(tipo, zona, h, neg):
    def f(mt):
        capas = ARM.capas_viga(tipo, zona, h, rec)
        if neg: capas = [(-y, A) for y, A in capas]       # momento negativo: se invierte la sección
        return E.seccion_viga(mt, 11, 0.30, h, capas, rec, s_est=ARM.VIGAS[tipo]["s"])
    return f
SEC_MPHI = [
    ("C2 (T) nivel 1, eje 6", col("CT(75x50-30x30)INFERIOR", 1), N3["6|Story1"]),
    ("C1 (L) nivel 1, eje 11", col("CL (75x30)INFERIOR IZQUIERDO 1 PISO", 1), N3["11|Story1"]),
    ("C3 (30×75) nivel 1, eje 14", col("CR(30X75)", 1), N3["14|Story1"]),
    ("Viga V-103 (30×60), apoyo (−)", vig("Y_BDE", "apoyo", 0.60, True), 0.0),
    ("Viga V-103 (30×60), centro (+)", vig("Y_BDE", "centro", 0.60, False), 0.0),
    ("Viga longitudinal (30×50), apoyo (−)", vig("X", "apoyo", 0.50, True), 0.0),
    ("Viga longitudinal (30×50), centro (+)", vig("X", "centro", 0.50, False), 0.0),
]
fig, ax = plt.subplots(figsize=(16 / 2.54, 8 / 2.54)); cal["mphi"] = {}
cols_m = list(cols) + ["#56B4E9", "0.25"]
for (nom, f, N), c in zip(SEC_MPHI, cols_m):
    mp, eu, m = mphi(f, N)
    eu = eu or len(mp) - 1
    ax.plot(mp[:eu + 1, 0], mp[:eu + 1, 1], color=c, lw=1.6, ls="--" if "30×50" in nom else "-", label=f"{nom} (N = {N:.0f} tf)")
    ax.plot(mp[eu, 0], mp[eu, 1], "x", color=c, ms=6)
    # fluencia efectiva (Priestley et al., 2007): primera fluencia escalada a Mn
    cal["mphi"][nom] = dict(N=N, Mmax=float(mp[:eu + 1, 1].max()), phi_u=float(mp[eu, 0]), h=m["h"])
ax.set_xlabel("Curvatura (1/m)"); ax.set_ylabel("Momento (tf·m)"); ax.set_xlim(0, None); ax.set_ylim(0, None)
ax.legend(fontsize=7, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=2)
fig.savefig("fig_momento_curvatura.pdf", bbox_inches="tight"); fig.savefig("fig_momento_curvatura.png", dpi=300, bbox_inches="tight"); plt.close(fig)
json.dump(cal, open("calibracion.json", "w"), indent=1, default=float)
for k, v in cal["nucleos"].items(): print(k, {a: round(b, 4) for a, b in v.items()})
for k, v in cal["mphi"].items(): print(k, {a: round(b, 4) for a, b in v.items()})
