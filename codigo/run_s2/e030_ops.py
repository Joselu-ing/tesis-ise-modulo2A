# =====================================================================================
#  ANÁLISIS SÍSMICO E.030 A PARTIR DEL MODELO OPENSEES  (unidades: tf, m, s)
# =====================================================================================
import math, runpy
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import openseespy.opensees as ops

g = 9.80665

# ------------------------------------------------------------------ 1. Espectro E.030
def factor_C(T, TP, TL):
    """Factor de amplificación sísmica C (E.030). Para T < 0.2TP se usa 1 + 7.5 T/TP (solo análisis modal)."""
    if T < 0.2 * TP:
        return 1 + 7.5 * T / TP
    if T < TP:
        return 2.5
    if T < TL:
        return 2.5 * TP / T
    return 2.5 * TP * TL / T ** 2

def C_estatico(T, TP, TL):
    return 2.5 if T < TP else (2.5 * TP / T if T < TL else 2.5 * TP * TL / T ** 2)

def Sa(T, p):
    """Aceleración espectral de diseño en m/s²: Sa = Z·U·C·S/R · g."""
    return p["Z"] * p["U"] * factor_C(T, p["TP"], p["TL"]) * p["S"] / p["R"] * g

# ------------------------------------------------------------------ 2. Cargar el modelo OpenSees
def cargar_modelo(script, nombre):
    """Ejecuta el script del modelo y extrae del dominio de OpenSees: nudos, pisos, nodos maestros y masas."""
    ns = runpy.run_path(script, run_name="modelo")
    for p in range(1, 50):                       # quitamos los patrones de carga del script (los análisis ponen los suyos)
        try: ops.remove("loadPattern", p)
        except Exception: pass
    M = dict(nombre=nombre, script=script, ns=ns)
    M["xyz"] = {n: tuple(ops.nodeCoord(n)) for n in ops.getNodeTags()}
    M["maestros"] = sorted([n for n in M["xyz"] if n >= 900000], key=lambda n: M["xyz"][n][2])
    M["z"] = [M["xyz"][m][2] for m in M["maestros"]]
    M["pisos"] = [f"Piso {i+1}" for i in range(len(M["maestros"]))]
    M["h"] = list(np.diff([0.0] + M["z"]))
    masas = [ops.nodeMass(m) for m in M["maestros"]]
    M["m"] = np.array([mm[0] for mm in masas]); M["Ip"] = np.array([mm[5] for mm in masas])
    M["P"] = M["m"] * g                                            # peso sísmico por piso (tf)
    M["CM"] = [M["xyz"][m][:2] for m in M["maestros"]]
    # nudos de cada nivel (para derivas): clave = coordenadas en planta
    M["nudos"] = {}
    for n, (x, y, z) in M["xyz"].items():
        if n < 800000:                       # 800000+: extremos de brazos rígidos (no son nudos estructurales)
            M["nudos"].setdefault(round(z, 3), {})[(round(x, 3), round(y, 3))] = n
    M["elem"] = []
    for e in ops.getEleTags():
        a, b = ops.eleNodes(e)[:2]
        tipo = "BRAZO" if e >= 800000 else ("COL" if abs(M["xyz"][a][2] - M["xyz"][b][2]) > 1e-6 else "VIGA")
        M["elem"].append((e, a, b, tipo))
    M["apoyos"] = [n for n in M["xyz"] if n < 900000 and abs(M["xyz"][n][2]) < 1e-6]
    xs = [M["xyz"][n][0] for n in M["xyz"] if n < 900000]; ys = [M["xyz"][n][1] for n in M["xyz"] if n < 900000]
    M["Lx"], M["Ly"] = max(xs) - min(xs), max(ys) - min(ys)
    return M

# ------------------------------------------------------------------ 3. Análisis estático lineal en OpenSees
_tag = [100]
def resolver(M, cargas, fuerzas_col=False):
    """cargas = {nodo: (Fx, Fy, Mz)} -> desplazamientos (ux, uy, rz) de TODOS los nudos (ops.analyze)."""
    _tag[0] += 1; t = _tag[0]
    ops.timeSeries("Constant", t); ops.pattern("Plain", t, t)
    for n, (fx, fy, mz) in cargas.items():
        ops.load(n, fx, fy, 0, 0, 0, mz)
    ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("UmfPack")
    ops.test("NormDispIncr", 1e-12, 10); ops.algorithm("Linear"); ops.integrator("LoadControl", 1.0)
    ops.analysis("Static"); ops.analyze(1)
    U = {n: (ops.nodeDisp(n, 1), ops.nodeDisp(n, 2), ops.nodeDisp(n, 6)) for n in M["xyz"]}
    if fuerzas_col:      # cortante de cada columna (fuerza global en su nudo inferior)
        U["_col"] = {e: ops.eleResponse(e, "globalForce")[:2] for e, a, b, tp in M["elem"] if tp == "COL"}
    ops.remove("loadPattern", t); ops.wipeAnalysis(); ops.setTime(0.0)
    return U

def derivas_nudos(M, U, d):
    """Deriva de cada nudo en la dirección d (0 = X, 1 = Y): (u_i − u_i−1)/h_i, en nudos que existen también abajo."""
    out = []
    niveles = [0.0] + M["z"]
    for i in range(1, len(niveles)):
        arriba, abajo = M["nudos"][round(niveles[i], 3)], M["nudos"].get(round(niveles[i - 1], 3), {})
        h = niveles[i] - niveles[i - 1]
        out.append({xy: (U[n][d] - U[abajo[xy]][d]) / h for xy, n in arriba.items() if xy in abajo})
    return out

# ------------------------------------------------------------------ 4. Análisis modal
def modal(M, n_modos=None):
    n = n_modos or 3 * len(M["maestros"])
    lam = np.array(ops.eigen("-fullGenLapack", n))
    M["w"] = np.sqrt(lam); M["T"] = 2 * np.pi / M["w"]
    # formas modales en los maestros (ux, uy, rz) y en todos los nudos (para derivas)
    phi = np.array([[ops.nodeEigenvector(m, k + 1, d) for m in M["maestros"] for d in (1, 2, 6)] for k in range(n)]).T
    Mv = np.ravel([[mi, mi, ip] for mi, ip in zip(M["m"], M["Ip"])])
    norm = np.sqrt((Mv[:, None] * phi ** 2).sum(0)); phi = phi / norm          # normalizado a masa unitaria
    M["phi"] = phi; M["Mv"] = Mv
    M["phi_nudo"] = {nd: np.array([[ops.nodeEigenvector(nd, k + 1, d) for d in (1, 2)] for k in range(n)]) / norm[:, None]
                     for nd in M["xyz"] if nd < 900000}
    r = np.zeros((len(Mv), 3)); r[0::3, 0] = 1; r[1::3, 1] = 1; r[2::3, 2] = 1
    M["Gamma"] = phi.T @ (Mv[:, None] * r)
    Mtot = np.array([M["m"].sum(), M["m"].sum(), M["Ip"].sum()])
    M["Mr"] = M["Gamma"] ** 2 / Mtot                                           # masa participativa (UX, UY, RZ)
    M["tipo"] = [["Traslación X", "Traslación Y", "Torsión"][int(np.argmax(f))] for f in M["Mr"]]
    return M

def tabla_modal(M):
    S = np.cumsum(M["Mr"], 0)
    return pd.DataFrame({"Modo": np.arange(1, len(M["T"]) + 1), "T (s)": M["T"], "f (Hz)": 1 / M["T"], "Tipo": M["tipo"],
                         "UX (%)": 100 * M["Mr"][:, 0], "UY (%)": 100 * M["Mr"][:, 1], "RZ (%)": 100 * M["Mr"][:, 2],
                         "ΣUX (%)": 100 * S[:, 0], "ΣUY (%)": 100 * S[:, 1], "ΣRZ (%)": 100 * S[:, 2]}).set_index("Modo")

# ------------------------------------------------------------------ 5. Centro de rigidez (cargas unitarias por piso)
def centro_rigidez(M):
    CR = []
    for i, m in enumerate(M["maestros"]):
        tx = resolver(M, {m: (1, 0, 0)})[m][2]; ty = resolver(M, {m: (0, 1, 0)})[m][2]; tz = resolver(M, {m: (0, 0, 1)})[m][2]
        x, y = M["CM"][i]
        CR.append((x - ty / tz, y + tx / tz))
    M["CR"] = CR
    return CR

# ------------------------------------------------------------------ 6. Sismo estático E.030
def estatico(M, p, d):
    """d = 0 (X) o 1 (Y). Devuelve fuerzas, cortantes, desplazamientos y derivas (centrado y con ±excentricidad)."""
    k_modo = int(np.argmax(M["Mr"][:, d])); T = M["T"][k_modo]
    C = C_estatico(T, p["TP"], p["TL"]); CR_ = max(C / p["R"], 0.11)
    ZUCS_R = p["Z"] * p["U"] * CR_ * p["S"]
    k = 1.0 if T <= 0.5 else min(0.75 + 0.5 * T, 2.0)
    P = M["P"]; V = ZUCS_R * P.sum()
    alfa = P * np.array(M["z"]) ** k / (P * np.array(M["z"]) ** k).sum(); F = alfa * V
    L = M["Ly"] if d == 0 else M["Lx"]
    res = dict(T=T, C=C, k=k, coef=ZUCS_R, V=V, F=F, Vpiso=np.cumsum(F[::-1])[::-1], casos={})
    for nom, sg in (("centrado", 0), ("+e", 1), ("-e", -1)):
        cargas = {}
        for i, m in enumerate(M["maestros"]):
            Mz = sg * p["ecc"] * L * F[i] * (-1 if d == 0 else 1)
            cargas[m] = (F[i], 0, Mz) if d == 0 else (0, F[i], Mz)
        res["casos"][nom] = resolver(M, cargas, fuerzas_col=(sg == 0))
    return res

# ------------------------------------------------------------------ 7. Análisis espectral (modal) E.030
def cqc(R, w, z=0.05):
    r = w[None, :] / w[:, None]
    rho = 8 * z ** 2 * (1 + r) * r ** 1.5 / ((1 - r ** 2) ** 2 + 4 * z ** 2 * r * (1 + r) ** 2)
    return np.sqrt(np.abs(np.einsum("i...,ij,j...->...", R, rho, R)))

def espectral(M, p, d):
    """Respuesta espectral en la dirección d con el % ortogonal indicado (SRSS entre direcciones)."""
    comps = [(d, 1.0)] + ([(1 - d, p["ortogonal"])] if p["ortogonal"] > 0 else [])
    niveles = [0.0] + M["z"]; nm = len(M["T"])
    drift = [dict() for _ in M["pisos"]]; V = np.zeros(len(M["pisos"]))
    for dc, fac in comps:
        sa = np.array([Sa(T, p) for T in M["T"]]) * fac
        q = M["Gamma"][:, dc] * sa / M["w"] ** 2                       # desplazamiento modal
        # derivas por nudo: modo a modo y luego CQC
        for i in range(1, len(niveles)):
            arriba, abajo = M["nudos"][round(niveles[i], 3)], M["nudos"].get(round(niveles[i - 1], 3), {})
            h = niveles[i] - niveles[i - 1]
            for xy, n in arriba.items():
                if xy not in abajo: continue
                dm = q * (M["phi_nudo"][n][:, d] - M["phi_nudo"][abajo[xy]][:, d]) / h
                drift[i - 1][xy] = drift[i - 1].get(xy, 0) + cqc(dm, M["w"], p["amort"]) ** 2
        # cortantes: fuerzas modales en los maestros
        Fm = (M["Mv"][:, None] * M["phi"]) * (M["Gamma"][:, dc] * sa)[None, :]
        Fd = Fm[d::3, :]
        Vm = np.array([Fd[i:, :].sum(0) for i in range(len(M["pisos"]))])
        V += np.array([cqc(Vm[i], M["w"], p["amort"]) for i in range(len(M["pisos"]))]) ** 2
    drift = [{xy: math.sqrt(v) for xy, v in dd.items()} for dd in drift]
    V = np.sqrt(V); torsor = None
    if p.get("ecc_din", False):
        # Excentricidad accidental en el análisis dinámico (E.030-2026, art. 45): momentos torsores estáticos
        # Mz_i = e·L·F_i con F_i = V_i − V_i+1 (fuerzas de piso del espectral); su efecto se suma en valor
        # absoluto a la respuesta espectral de cada nudo (signo más desfavorable), como hace ETABS.
        F = V - np.append(V[1:], 0.0); L = M["Ly"] if d == 0 else M["Lx"]
        Ut = resolver(M, {m: (0, 0, p["ecc"] * L * F[i]) for i, m in enumerate(M["maestros"])})
        dt = derivas_nudos(M, Ut, d); torsor = p["ecc"] * L * F
        drift = [{xy: v + abs(dt[i].get(xy, 0.0)) for xy, v in dd.items()} for i, dd in enumerate(drift)]
    return dict(deriva=[max(dd.values()) for dd in drift], deriva_nudos=drift, V=V, torsor=torsor)

# ------------------------------------------------------------------ 8. Todo el análisis E.030 de un modelo
def analisis_E030(script, nombre, p):
    M = cargar_modelo(script, nombre); modal(M); centro_rigidez(M)
    M["est"] = {d: estatico(M, p, d) for d in (0, 1)}
    M["din"] = {d: espectral(M, p, d) for d in (0, 1)}
    # escalamiento V_din >= 80 % (regular) / 90 % (irregular) del V_est
    M["escala"] = {d: max(1.0, p["Vmin"] * M["est"][d]["V"] / M["din"][d]["V"][0]) for d in (0, 1)}
    # rigidez lateral de entrepiso (sismo estático centrado): K_i = V_i / (u_CM,i − u_CM,i−1)
    M["K"] = {}
    for d in (0, 1):
        U = M["est"][d]["casos"]["centrado"]; u = [U[m][d] for m in M["maestros"]]
        M["K"][d] = M["est"][d]["Vpiso"] / np.diff([0.0] + u)
    # irregularidad torsional (sismo estático con excentricidad): Δmáx / Δprom por piso
    M["torsion"] = {}
    for d in (0, 1):
        rat = []
        for i in range(len(M["pisos"])):
            best = 0
            for c in ("+e", "-e"):
                dn = list(derivas_nudos(M, M["est"][d]["casos"][c], d)[i].values())
                mx, mn = max(np.abs(dn)), min(np.abs(dn)); best = max(best, mx / ((mx + mn) / 2))
            rat.append(best)
        M["torsion"][d] = np.array(rat)
    return M

# ------------------------------------------------------------------ 9. Tablas de resultados
def tabla_pisos(M, p):
    f = p["fac_deriva"] * p["R"]
    t = pd.DataFrame({"h (m)": M["h"], "Peso P (tf)": M["P"], "XCM (m)": [c[0] for c in M["CM"]], "YCM (m)": [c[1] for c in M["CM"]],
                      "XCR (m)": [c[0] for c in M["CR"]], "YCR (m)": [c[1] for c in M["CR"]]}, index=M["pisos"])
    t["ex (m)"] = t["XCR (m)"] - t["XCM (m)"]; t["ey (m)"] = t["YCR (m)"] - t["YCM (m)"]
    for d, D in ((0, "X"), (1, "Y")):
        t[f"F est {D} (tf)"] = M["est"][d]["F"]; t[f"V est {D} (tf)"] = M["est"][d]["Vpiso"]
        t[f"V din {D} (tf)"] = M["din"][d]["V"]; t[f"K{D} (tf/m)"] = M["K"][d]
        t[f"Δel {D} (‰)"] = 1000 * np.array(M["din"][d]["deriva"]); t[f"Δinel {D} (‰)"] = f * t[f"Δel {D} (‰)"]
        t[f"Δmáx/Δprom {D}"] = M["torsion"][d]
    return t

def verificaciones(M, p):
    f = p["fac_deriva"] * p["R"]; filas = []
    for d, D in ((0, "X"), (1, "Y")):
        e = M["est"][d]
        filas += [(f"T fundamental {D} (s)", e["T"], ""), (f"C {D}", e["C"], ""), (f"k {D}", e["k"], ""),
                  (f"ZUCS/R {D}", e["coef"], ""), (f"V estático {D} (tf)", e["V"], ""),
                  (f"V dinámico {D} (tf)", M["din"][d]["V"][0], ""),
                  (f"V din / V est {D}", M["din"][d]["V"][0] / e["V"], f"≥ {p['Vmin']:.2f} → factor de escala {M['escala'][d]:.3f}"),
                  (f"Deriva inelástica máx {D} (‰)", 1000 * f * max(M["din"][d]["deriva"]),
                   "CUMPLE" if f * max(M["din"][d]["deriva"]) <= p["lim_deriva"] else "NO CUMPLE")]
        K = M["K"][d]
        r = [K[i] / K[i + 1] for i in range(len(K) - 1)]
        filas.append((f"mín Ki/Ki+1 {D}", min(r) if r else np.nan,
                      "Irregular (piso blando)" if r and min(r) < p.get("lim_piso_blando", 0.70) else "Regular"))
        filas.append((f"máx Δmáx/Δprom {D}", M["torsion"][d].max(),
                      "Irregular (torsión)" if M["torsion"][d].max() > p.get("lim_torsion", 1.3) else "Regular"))
    P = M["P"]
    rm = [P[i] / P[i + 1] for i in range(len(P) - 2)] if len(P) > 2 else []
    filas.append(("máx Pi/Pi+1 (sin azotea)", max(rm) if rm else np.nan,
                  "Irregular (masa)" if rm and max(rm) > 1.5 else "Regular"))
    mt = tabla_modal(M)
    filas.append(("Masa participativa acumulada X / Y (%)", mt["ΣUX (%)"].iloc[-1], f"{mt['ΣUY (%)'].iloc[-1]:.1f} % (≥ 90 %)"))
    return pd.DataFrame(filas, columns=["Indicador", "Valor", "Comentario"]).set_index("Indicador")

# ------------------------------------------------------------------ 10. Gráficos (estilo del modelo 3D)
COL_COL, COL_VIGA, COL_APOYO = "#1f3fd6", "#3a3a3a", "#c400c4"

def _ajustar(fig):
    """tight_layout solo si la figura no usa ya otro motor de diseño (p. ej. la plantilla de figuras_tesis)."""
    if fig.get_layout_engine() is None:
        fig.tight_layout()

def _lineas(M, desp=None, esc=0.0):
    segs = []
    for e, a, b, tp in M["elem"]:
        pa, pb = np.array(M["xyz"][a]), np.array(M["xyz"][b])
        if desp is not None:
            pa = pa + esc * np.r_[desp.get(a, (0, 0)), 0]; pb = pb + esc * np.r_[desp.get(b, (0, 0)), 0]
        segs.append((pa, pb, tp))
    return segs

def fig_modelo_3d(M, titulo=None, ax=None):
    if ax is None:
        fig = plt.figure(figsize=(7, 6)); ax = fig.add_subplot(projection="3d")
    for pa, pb, tp in _lineas(M):
        ax.plot(*zip(pa, pb), color=COL_COL if tp == "COL" else COL_VIGA, lw=1.8 if tp == "COL" else 1.1)
    ap = np.array([M["xyz"][n] for n in M["apoyos"]])
    ax.scatter(ap[:, 0], ap[:, 1], ap[:, 2], marker="s", s=40, color=COL_APOYO, depthshade=False)
    cm = np.array([[*c, z] for c, z in zip(M["CM"], M["z"])])
    ax.scatter(cm[:, 0], cm[:, 1], cm[:, 2], color="#eb6834", s=30, depthshade=False, label="CM")
    ax.set_xlabel("X (m)"); ax.set_ylabel("Y (m)"); ax.set_zlabel("Z (m)")
    ax.set_box_aspect((M["Lx"], M["Ly"] + 1e-9, max(M["z"]) * 1.2))
    ax.set_title(titulo or f"Modelo 3D — {M['nombre']}")
    return ax.figure

def fig_modos_3d(M, n=3):
    fig = plt.figure(figsize=(5 * n, 4.8))
    for k in range(n):
        ax = fig.add_subplot(1, n, k + 1, projection="3d")
        desp = {nd: M["phi_nudo"][nd][k] for nd in M["phi_nudo"]}
        amp = max(np.hypot(*v) for v in desp.values()); esc = 0.06 * max(M["Lx"], M["Ly"]) / amp
        for pa, pb, tp in _lineas(M):
            ax.plot(*zip(pa, pb), color="#cfcfcf", lw=0.6)
        for pa, pb, tp in _lineas(M, desp, esc):
            ax.plot(*zip(pa, pb), color=COL_COL if tp == "COL" else COL_VIGA, lw=1.4)
        ax.set_box_aspect((M["Lx"], M["Ly"], max(M["z"]) * 1.2)); ax.set_axis_off()
        ax.set_title(f"Modo {k+1}: T = {M['T'][k]:.3f} s\n{M['tipo'][k]}")
    fig.suptitle(f"Modos de vibración — {M['nombre']}")
    return fig

def fig_planta(M):
    fig, ax = plt.subplots(figsize=(8, 4.2))
    for pa, pb, tp in _lineas(M):
        if tp == "VIGA" and abs(pa[2] - M["z"][0]) < 1e-6:
            ax.plot([pa[0], pb[0]], [pa[1], pb[1]], color="#9a9a9a", lw=0.9)
    for (x, y), n in M["nudos"][0.0].items():
        ax.add_patch(plt.Rectangle((x - 0.18, y - 0.18), 0.36, 0.36, color=COL_COL))
    cols = plt.cm.Oranges(np.linspace(0.45, 0.95, len(M["pisos"])))
    for i, p in enumerate(M["pisos"]):
        (xm, ym), (xr, yr) = M["CM"][i], M["CR"][i]
        ax.plot(xm, ym, "o", color=cols[i], ms=9, mec="k", label=f"CM {p}")
        ax.plot(xr, yr, "^", color=cols[i], ms=10, mec="k", label=f"CR {p}")
        ax.annotate("", xy=(xr, yr), xytext=(xm, ym), arrowprops=dict(arrowstyle="->", color=cols[i]))
    ax.set_aspect("equal"); ax.set_xlabel("X (m)"); ax.set_ylabel("Y (m)"); ax.grid(alpha=0.3)
    ax.legend(ncol=2 * len(M["pisos"]), fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.14), frameon=False)
    ax.set_title(f"Centro de masa (●) y centro de rigidez (▲) — {M['nombre']}")
    _ajustar(fig); return fig

def fig_espectro(p):
    T = np.linspace(0, 3, 301)
    fig, ax = plt.subplots(figsize=(7, 3.6))
    ax.plot(T, [Sa(t, p) / g for t in T], color=COL_COL, lw=2)
    ax.axvline(p["TP"], ls="--", color="gray"); ax.axvline(p["TL"], ls=":", color="gray")
    ax.text(p["TP"], ax.get_ylim()[1] * 0.95, " TP", color="gray"); ax.text(p["TL"], ax.get_ylim()[1] * 0.95, " TL", color="gray")
    ax.set_xlabel("Periodo T (s)"); ax.set_ylabel("Sa / g"); ax.grid(alpha=0.3)
    ax.set_title(f"Espectro E.030: Z={p['Z']}, U={p['U']}, S={p['S']}, TP={p['TP']}, TL={p['TL']}, R={p['R']}")
    return fig

def fig_comparacion(MODS, p):
    f = p["fac_deriva"] * p["R"]; colores = ["#1f3fd6", "#eb6834", "#1baf7a"]
    fig, axs = plt.subplots(1, 4, figsize=(16, 4.2), sharey=True)
    for c, M in zip(colores, MODS):
        z = [0] + M["z"]
        for j, d in enumerate((0, 1)):
            v = [0] + list(1000 * f * np.array(M["din"][d]["deriva"]))
            axs[j].step(v, z, where="post", color=c, lw=2, label=M["nombre"])
            for vi, zi, zj in zip(v[1:], z[:-1], z[1:]): axs[j].text(vi, (zi + zj) / 2, f" {vi:.2f}", color=c, fontsize=8)
            axs[2 + j].barh(np.array(M["z"]) - (0.5 if c == colores[0] else 0), M["K"][d] / 1000, height=0.45, color=c,
                            label=M["nombre"])
    for j, D in enumerate("XY"):
        axs[j].axvline(1000 * p["lim_deriva"], color="r", ls="--"); axs[j].set_title(f"Deriva inelástica {D} (‰)")
        axs[2 + j].set_title(f"Rigidez lateral K{D} (×10³ tf/m)")
    axs[0].set_ylabel("Altura (m)"); axs[0].legend()
    for a in axs: a.grid(alpha=0.3)
    return fig


# =====================================================================================
#  OBJETIVO a): PROPIEDADES DINÁMICAS ANTES Y DESPUÉS DE AÑADIR UN NIVEL
# =====================================================================================
def comparar_periodos(A, B, n=6):
    ta, tb = tabla_modal(A).head(n), tabla_modal(B).head(n)
    t = pd.DataFrame({"T antes (s)": ta["T (s)"], "Tipo antes": ta.Tipo, "T después (s)": tb["T (s)"], "Tipo después": tb.Tipo})
    t["ΔT (s)"] = t["T después (s)"] - t["T antes (s)"]; t["ΔT (%)"] = 100 * t["ΔT (s)"] / t["T antes (s)"]
    t["T después / T antes"] = t["T después (s)"] / t["T antes (s)"]
    return t

def vector_modal(M, k, n_pisos, r):
    v = M["phi"][:, k].reshape(-1, 3)[:n_pisos]
    return np.r_[v[:, 0], v[:, 1], r * v[:, 2]]

def matriz_MAC(A, B, n=3):
    """MAC entre modos del modelo A (antes) y B (después) en los pisos comunes; giro como r·θ."""
    r = math.sqrt((A["Lx"] ** 2 + A["Ly"] ** 2) / 12); npc = min(len(A["pisos"]), len(B["pisos"]))
    mac = lambda a, b: (a @ b) ** 2 / ((a @ a) * (b @ b))
    return np.array([[mac(vector_modal(A, i, npc, r), vector_modal(B, j, npc, r)) for j in range(n)] for i in range(n)])

def rigidez_global(M):
    """K global = V basal / desplazamiento del CM del techo (sismo estático centrado)."""
    out = {}
    for d in (0, 1):
        U = M["est"][d]["casos"]["centrado"]; out[d] = M["est"][d]["V"] / U[M["maestros"][-1]][d]
    return out

def reparto_cortante(M, d, piso=0):
    """% del cortante del piso que toma cada columna (sismo estático centrado en la dirección d)."""
    fc = M["est"][d]["casos"]["centrado"]["_col"]; z0 = ([0.0] + M["z"])[piso]; z1 = M["z"][piso]
    filas = []
    for e, a, b, tp in M["elem"]:
        if tp != "COL": continue
        za, zb = M["xyz"][a][2], M["xyz"][b][2]
        if abs(min(za, zb) - z0) < 1e-6 and abs(max(za, zb) - z1) < 1e-6:
            nb = a if za < zb else b
            filas.append((e, *M["xyz"][nb][:2], -fc[e][d] if nb == a else fc[e][d]))
    t = pd.DataFrame(filas, columns=["Elemento", "X (m)", "Y (m)", "V (tf)"])
    t["% del piso"] = 100 * t["V (tf)"] / t["V (tf)"].sum()
    return t

def hallazgos(A, B, p):
    tp = comparar_periodos(A, B, 3); mac = np.diag(matriz_MAC(A, B, 3)); ga, gb = rigidez_global(A), rigidez_global(B)
    out = []
    for k in range(3):
        out.append(f"Modo {k+1}: el periodo pasó de {tp['T antes (s)'].iloc[k]:.3f} s a {tp['T después (s)'].iloc[k]:.3f} s "
                   f"({tp['ΔT (%)'].iloc[k]:+.1f} %); tipo {tp['Tipo antes'].iloc[k].lower()} → {tp['Tipo después'].iloc[k].lower()}; "
                   f"MAC = {mac[k]:.3f}.")
    out.append(f"El peso sísmico aumentó {100*(B['P'].sum()/A['P'].sum()-1):.1f} % ({A['P'].sum():.1f} → {B['P'].sum():.1f} tf) y la "
               f"rigidez lateral global varió {100*(gb[0]/ga[0]-1):+.1f} % en X y {100*(gb[1]/ga[1]-1):+.1f} % en Y; "
               f"por eso el periodo creció (T ∝ √(M/K)).")
    for d, D in ((0, "X"), (1, "Y")):
        ka, kb = A["K"][d], B["K"][d]
        out.append(f"Rigidez de entrepiso {D}: piso 1 {ka[0]:,.0f} → {kb[0]:,.0f} tf/m ({100*(kb[0]/ka[0]-1):+.1f} %); "
                   f"relación K1/K2 {ka[0]/ka[1]:.2f} → {kb[0]/kb[1]:.2f} (límite de piso blando 0.70).")
    m1a, m1b = A["Mr"][0].max(), B["Mr"][0].max()
    out.append(f"La masa participativa del modo fundamental pasó de {100*m1a:.1f} % a {100*m1b:.1f} %: "
               f"{'el modo 1 se vuelve más puro (menos acoplado)' if m1b > m1a else 'el modo 1 se acopla más'}.")
    sep_a = abs(A["T"][0] - A["T"][1]) / A["T"][0]; sep_b = abs(B["T"][0] - B["T"][1]) / B["T"][0]
    out.append(f"Separación entre T1 y T2: {100*sep_a:.1f} % → {100*sep_b:.1f} % (periodos cercanos: modos traslacionales acoplados).")
    out.append(f"Razón torsional Tθ/T1: {A['T'][2]/A['T'][0]:.2f} → {B['T'][2]/B['T'][0]:.2f} (< 1: la torsión no gobierna el primer modo).")
    return out

def fig_objetivo_a(A, B):
    """Figura resumen: periodos, MAC, formas modales en altura y rigidez de entrepiso."""
    colA, colB = "#1f3fd6", "#eb6834"
    fig = plt.figure(figsize=(16, 9)); gs = fig.add_gridspec(2, 4)
    ax = fig.add_subplot(gs[0, :2]); n = 6; x = np.arange(n)
    ax.bar(x - 0.2, A["T"][:n], 0.4, color=colA, label=A["nombre"]); ax.bar(x + 0.2, B["T"][:n], 0.4, color=colB, label=B["nombre"])
    for i in range(n):
        ax.text(x[i] + 0.2, B["T"][i], f"+{100*(B['T'][i]/A['T'][i]-1):.0f}%", ha="center", va="bottom", fontsize=8)
    ax.set_xticks(x); ax.set_xticklabels([f"Modo {i+1}" for i in x]); ax.set_ylabel("T (s)"); ax.legend(); ax.set_title("(a) Periodos naturales")
    ax = fig.add_subplot(gs[0, 2]); mac = matriz_MAC(A, B, 3)
    im = ax.imshow(mac, cmap="Blues", vmin=0, vmax=1)
    for (i, j), v in np.ndenumerate(mac): ax.text(j, i, f"{v:.2f}", ha="center", va="center", color="w" if v > 0.6 else "k")
    ax.set_xticks(range(3)); ax.set_yticks(range(3)); ax.set_xticklabels([1, 2, 3]); ax.set_yticklabels([1, 2, 3])
    ax.set_xlabel(f"Modos {B['nombre']}"); ax.set_ylabel(f"Modos {A['nombre']}"); ax.set_title("(b) MAC")
    ax = fig.add_subplot(gs[0, 3])
    for M, c in ((A, colA), (B, colB)):
        Mr = M["Mr"][:3] * 100; bottom = np.zeros(3)
        for j, (lab, hatch) in enumerate((("UX", ""), ("UY", "//"), ("RZ", ".."))):
            ax.bar(np.arange(3) + (0.2 if c == colB else -0.2), Mr[:, j], 0.38, bottom=bottom, color=c, alpha=[1, 0.65, 0.35][j],
                   hatch=hatch, edgecolor="w", label=f"{M['nombre']} {lab}"); bottom += Mr[:, j]
    ax.set_xticks(range(3)); ax.set_xticklabels(["Modo 1", "Modo 2", "Modo 3"]); ax.set_ylabel("%")
    ax.legend(fontsize=6, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.08), frameon=False)
    ax.set_title("(c) Masa participativa")
    r = math.sqrt((A["Lx"] ** 2 + A["Ly"] ** 2) / 12)
    for k in range(3):
        ax = fig.add_subplot(gs[1, k])
        for M, c in ((A, colA), (B, colB)):
            v = M["phi"][:, k].reshape(-1, 3); z = [0] + M["z"]
            comp = {"UX": v[:, 0], "UY": v[:, 1], "r·θ": r * v[:, 2]}; a = max(np.abs(np.r_[*comp.values()]).max(), 1e-12)
            sg = np.sign(max((c_[-1] for c_ in comp.values()), key=abs)) or 1
            for (lab, val), ls in zip(comp.items(), ("-", "--", ":")):
                ax.plot(sg * np.r_[0, val] / a, z, ls, color=c, marker="o", ms=3, label=f"{M['nombre']} {lab}")
        ax.axvline(0, color="k", lw=0.6); ax.set_xlim(-1.1, 1.1); ax.set_title(f"({'def'[k]}) Forma modal {k+1}")
        ax.set_xlabel("Amplitud normalizada"); ax.set_ylabel("z (m)") if k == 0 else None
        if k == 0: ax.legend(fontsize=6)
    ax = fig.add_subplot(gs[1, 3])
    for M, c, dz in ((A, colA, -0.3), (B, colB, 0.3)):
        ax.barh(np.array(M["z"]) + dz, M["K"][0] / 1000, 0.55, color=c, label=f"{M['nombre']} X")
        ax.plot(M["K"][1] / 1000, np.array(M["z"]) + dz, "k^", ms=6)
    ax.set_xlabel("K de entrepiso (×10³ tf/m)  [barra X · ▲ Y]"); ax.set_ylabel("z (m)"); ax.legend(fontsize=7); ax.set_title("(g) Rigidez lateral")
    _ajustar(fig); return fig

def fig_reparto_cortante(M, d=0, piso=0):
    t = reparto_cortante(M, d, piso)
    fig, ax = plt.subplots(figsize=(8, 4))
    for pa, pb, tp in _lineas(M):
        if tp == "VIGA" and abs(pa[2] - M["z"][piso]) < 1e-6: ax.plot([pa[0], pb[0]], [pa[1], pb[1]], color="#bbbbbb", lw=0.8)
    sc = ax.scatter(t["X (m)"], t["Y (m)"], s=t["% del piso"] * 35, c=t["% del piso"], cmap="Blues", edgecolors="k")
    for _, rr in t.iterrows(): ax.text(rr["X (m)"], rr["Y (m)"] + 0.6, f"{rr['% del piso']:.1f}%", ha="center", fontsize=7)
    plt.colorbar(sc, label="% del cortante del piso"); ax.set_aspect("equal"); ax.set_xlabel("X (m)"); ax.set_ylabel("Y (m)")
    ax.set_title(f"Cortante que toma cada columna (% del piso)\n{M['nombre']} · piso {piso+1} · sismo en {'XY'[d]}")
    _ajustar(fig); return fig


# ------------------------------------------------------------------ 11. Gráficos interactivos (Plotly)
def interactivo_modos(M, n=6):
    """Modelo 3D interactivo: elige el modo en el menú y gira/haz zoom con el ratón."""
    import plotly.graph_objects as go
    def coords(desp=None, esc=0):
        X, Y, Z = [], [], []
        for pa, pb, tp in _lineas(M, desp, esc):
            X += [pa[0], pb[0], None]; Y += [pa[1], pb[1], None]; Z += [pa[2], pb[2], None]
        return X, Y, Z
    X0, Y0, Z0 = coords()
    fig = go.Figure([go.Scatter3d(x=X0, y=Y0, z=Z0, mode="lines", line=dict(color="#cccccc", width=2), name="Sin deformar", hoverinfo="skip")])
    vis = []
    for k in range(min(n, len(M["T"]))):
        desp = {nd: M["phi_nudo"][nd][k] for nd in M["phi_nudo"]}
        esc = 0.06 * max(M["Lx"], M["Ly"]) / max(np.hypot(*v) for v in desp.values())
        X, Y, Z = coords(desp, esc)
        fig.add_trace(go.Scatter3d(x=X, y=Y, z=Z, mode="lines", line=dict(color="#1f3fd6", width=4), visible=(k == 0),
                                   name=f"Modo {k+1}"))
    ap = np.array([M["xyz"][a] for a in M["apoyos"]])
    fig.add_trace(go.Scatter3d(x=ap[:, 0], y=ap[:, 1], z=ap[:, 2], mode="markers", marker=dict(symbol="square", size=4, color="#c400c4"),
                               name="Apoyos"))
    nk = min(n, len(M["T"]))
    botones = [dict(label=f"Modo {k+1}: T={M['T'][k]:.3f} s ({M['tipo'][k]})", method="update",
                    args=[{"visible": [True] + [j == k for j in range(nk)] + [True]}]) for k in range(nk)]
    fig.update_layout(updatemenus=[dict(buttons=botones, x=0, y=1.08, xanchor="left")], height=600,
                      title=f"{M['nombre']} — modos de vibración (OpenSees)",
                      scene=dict(aspectmode="data", xaxis_title="X (m)", yaxis_title="Y (m)", zaxis_title="Z (m)"))
    return fig

def interactivo_derivas(MODS, p):
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots
    f = p["fac_deriva"] * p["R"]; cols = ["#1f3fd6", "#eb6834", "#1baf7a"]
    fig = make_subplots(1, 2, shared_yaxes=True, subplot_titles=("Dirección X", "Dirección Y"))
    for c, M in zip(cols, MODS):
        for j in (0, 1):
            v = 1000 * f * np.array(M["din"][j]["deriva"])
            z = [0] + M["z"]; xs, ys = [], []
            for i, vi in enumerate(v): xs += [vi, vi]; ys += [z[i], z[i + 1]]
            fig.add_trace(go.Scatter(x=xs, y=ys, mode="lines+markers", line=dict(color=c, width=3),
                                     name=M["nombre"], showlegend=(j == 0),
                                     hovertemplate="z = %{y:.1f} m<br>deriva = %{x:.2f} ‰<extra>" + M["nombre"] + "</extra>"), 1, j + 1)
        for j in (1, 2):
            fig.add_vline(x=1000 * p["lim_deriva"], line=dict(color="red", dash="dash"), row=1, col=j)
    fig.update_xaxes(title="Deriva inelástica (‰)"); fig.update_yaxes(title="Altura (m)", col=1)
    fig.update_layout(height=480, title=f"Derivas inelásticas ({p['fac_deriva']}·R = {f:g})")
    return fig


# ------------------------------------------------------------------ 12. Derivas (formato de tesis: deriva vs piso)
def fig_deriva_estilo(MODS, p, d, comparar=True):
    """Deriva inelástica vs piso (valores calculados unidos con segmentos rectos), límite E.030 y valor máximo (como en las tesis)."""
    D = "XY"[d]; f = p["fac_deriva"] * p["R"]; cols = ["#3b6fc4", "#e0702a", "#2e9e6b"]
    fig, ax = plt.subplots(figsize=(5.2, 3.8))
    nmax = max(len(M["pisos"]) for M in MODS); xmax = p["lim_deriva"]
    for i, M in enumerate(MODS):
        y = np.arange(len(M["pisos"]) + 1); x = np.r_[0, f * np.array(M["din"][d]["deriva"])]
        ax.plot(x, y, "-", color=cols[i], lw=1.6)          # segmentos rectos entre valores calculados (sin interpolar)
        ax.plot(x, y, "o", color=cols[i], ms=6)
        ax.plot([], [], "-o", color=cols[i], ms=5, label=f"Deriva {M['nombre']}" if len(MODS) > 1 else "Deriva")
        k = int(np.argmax(x)); xmax = max(xmax, x.max())
        ax.annotate(f"{x[k]:.4f}", (x[k], y[k]), xytext=(8, 4 + 12 * i), textcoords="offset points",
                    fontsize=11, fontweight="bold", color=cols[i] if len(MODS) > 1 else "black")
    ax.axvline(p["lim_deriva"], color="red", ls=(0, (5, 3)), lw=1.8, label=f"Límite E.030 ({p['lim_deriva']:g})")
    ax.set_xlim(0, xmax * 1.35); ax.set_ylim(0, nmax + 0.1); ax.set_yticks(range(nmax + 1))
    ax.set_xlabel("Derivas (Δi)", fontsize=11, family="serif"); ax.set_ylabel("Pisos", fontsize=11, family="serif")
    ax.set_title(f'DERIVA INELÁSTICA EN "{D}"', fontsize=12, family="serif")
    for s_ in ("top", "right"): ax.spines[s_].set_visible(False)
    ax.legend(loc="center left", bbox_to_anchor=(1.02, 0.5), frameon=True, edgecolor="#3b6fc4", fontsize=9)
    _ajustar(fig); return fig

def tabla_derivas(M, p):
    f = p["fac_deriva"] * p["R"]; filas = []
    for i, piso in enumerate(M["pisos"]):
        fila = {"Piso": piso, "h (m)": M["h"][i]}
        for d, D in ((0, "X"), (1, "Y")):
            de = M["din"][d]["deriva"][i]
            fila[f"Δ elástica {D}"] = de; fila[f"Δ inelástica {D}"] = f * de
            fila[f"¿Cumple {D}?"] = "Sí" if f * de <= p["lim_deriva"] else "No"
        filas.append(fila)
    return pd.DataFrame(filas).set_index("Piso")
