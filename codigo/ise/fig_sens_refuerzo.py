# -*- coding: utf-8 -*-
"""Tornado de sensibilidad y comparación del reforzamiento."""
import os, json, glob, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import ise_teoria as TE
COL = TE.COL; RS = "res_ise/sensibilidad"; RR = "res_ise/refuerzo"
PARES = [("rigidez del relleno", "Grel25", "Grel100"), ("profundidad del estrato", "H45", "H15"),
         ("Vs del suelo (±20 %)", "Vs-20", "Vs+20"), ("amortiguamiento de radiación", "C0", "C2")]
def L(nm, n):
    f = f"{RS}/{nm}_{n}N.json"; return json.load(open(f)) if os.path.exists(f) else None
TR = json.load(open("registros/resumen_th.json"))
def M_th(nm, n):
    """Promedio de los máximos con los 7 registros reales (deriva máxima de la estructura)."""
    k = f"DE_ff3d_{n}N" if nm == "base" else f"DE_sens-{nm}_{n}N"
    if k not in TR: return None
    v = [x for x in __import__("sensibilidad").VAR if x[0] == nm]
    return (max(TR[k]["drift_est_prom"]) * 100, v[0][2] if v else nm)
def M_po(nm, n):
    f = f"{RS}/po_{nm}_{n}N.json"
    if not os.path.exists(f): return None
    r = json.load(open(f)); v = [x for x in __import__("sensibilidad").VAR if x[0] == nm]
    return (r["niveles"]["DE"]["dmax"] * 100, v[0][2] if v else nm)
def tornado():
    fig, axs = plt.subplots(2, 2, figsize=(15, 8.6))
    for j, (met, tit, ref) in enumerate(((M_po, "ATC-40, punto de desempeño ante el DE (deriva máx. de la estructura)", ("gazetas", "base_emp")),
                                          (M_th, "Tiempo-historia, 7 registros reales (promedio de los máximos, deriva de la estructura)", None))):
        for i, n in enumerate((3, 2)):
            ax = axs[i, j]; b = met("base", n)
            if b is None: ax.set_visible(False); continue
            d0 = b[0]; filas = []
            for lab, lo, hi in PARES:
                a, c = met(lo, n), met(hi, n)
                if a is None or c is None: continue
                filas.append((lab, a, c, abs(c[0] - a[0])))
            filas.sort(key=lambda f: f[3])
            if not filas: ax.set_visible(False); continue
            vals0 = [d0] + [x for f in filas for x in (f[1][0], f[2][0])]
            xt = max(vals0) + 0.012
            for k, (lab, a, c, _) in enumerate(filas):
                for r, col in sorted(((a, "#2a78d6"), (c, "#eda100")), key=lambda z: -abs(z[0][0] - d0)):
                    v = r[0]
                    if abs(v - d0) < 0.003: ax.plot([d0], [k], "o", color=col, ms=6, mec="k", mew=0.5)
                    else: ax.barh(k, v - d0, left=d0, color=col, height=0.55, alpha=0.95)
                ax.text(xt, k, f"{a[1]}: {a[0]:.2f} %\n{c[1]}: {c[0]:.2f} %", va="center", ha="left", fontsize=7.2)
            ax.set_yticks(range(len(filas))); ax.set_yticklabels([f[0] for f in filas], fontsize=8)
            ax.axvline(d0, color="k", lw=1.0); ax.text(d0, len(filas) - 0.4, f" base {d0:.2f} %", fontsize=7.5)
            ax.axvline(1.0, color=COL["res"], lw=1.0, ls="--"); ax.text(1.0, -0.85, "1 % IO/DC", fontsize=7.3, color=COL["res"], ha="center")
            refs = {}
            if ref:
                for nm, lab in zip(ref, ("Gazetas", "empotrado")):
                    f = f"{RS}/po_{nm}_{n}N.json"
                    if os.path.exists(f): refs[lab] = json.load(open(f))["niveles"]["DE"]["dmax"] * 100
            else:
                refs = {"Gazetas": max(TR[f"DE_resortes_{n}N"]["drift_est_prom"]) * 100, "empotrado": max(TR[f"DE_empotrado_{n}N"]["drift_est_prom"]) * 100}
            for q, (lab, v) in enumerate(refs.items()):
                ax.axvline(v, color="#a9a9a3", lw=1.0, ls=":"); ax.text(v, -0.55 - 0.3 * q, f"{lab} {v:.2f}", fontsize=7, ha="center", color="#6b6b66")
            vals = [d0] + [x for f in filas for x in (f[1][0], f[2][0])] + list(refs.values())
            ax.set_xlim(min(vals) - 0.05, max(vals) + 0.24); ax.set_ylim(-1.2, len(filas) - 0.1)
            ax.set_xlabel("deriva (%)"); ax.grid(axis="y", visible=False)
            ax.set_title(f"({'abcd'[2*i+j]}) {n} niveles – {tit}", fontsize=9, loc="left")
    from matplotlib.patches import Patch
    fig.legend(handles=[Patch(color="#2a78d6", label="valor más flexible / sin amortiguadores"), Patch(color="#eda100", label="valor más rígido / amortiguamiento × 2")],
               loc="lower center", ncol=2, fontsize=8, bbox_to_anchor=(0.5, -0.02))
    fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig("fig_sensibilidad.png", dpi=150, bbox_inches="tight"); fig.savefig("fig_sensibilidad.pdf", bbox_inches="tight"); print("ok tornado")

def refuerzo():
    OP = [("original", "original (sin refuerzo)", "#8a8a84"), ("E1", "E1: encamisado del 1.er piso", "#2a78d6"),
          ("E12", "E12: encamisado de los pisos 1 y 2", "#1baf7a"), ("E123", "E123: encamisado de los 3 pisos", "#eda100")]
    J = lambda f: json.load(open(f)) if os.path.exists(f) else None
    fig, ax = plt.subplots(1, 3, figsize=(15.5, 5.2), gridspec_kw=dict(width_ratios=[1.35, 1, 1]))
    H = np.array([0, 5.4, 8.6, 11.8]); yy = np.repeat(H, 2)[1:-1]
    for op, lab, col in OP:
        p = J(f"{RR}/po_{op}_ff3d_3N.json")
        if p:
            c = np.array(p["curva"]); iu = p["iu"]; ax[0].plot(c[:iu + 1, 0] * 100, c[:iu + 1, 1], color=col, lw=1.8, label=lab)
            ax[0].plot(c[iu, 0] * 100, c[iu, 1], "o", color=col, ms=4)
            s = J(f"{RS}/po_base{'' if op == 'original' else '_' + op}_3N.json")
            if s and s["niveles"]["DE"]["ok"]:
                dr = s["niveles"]["DE"]["droof"] * 100; v = np.interp(dr / 100, c[:, 0], c[:, 1])
                ax[0].plot(dr, v, "D", color=col, ms=7, mec="k", mew=0.6)
                ax[0].annotate(f"{op} DE: {s['niveles']['DE']['dmax']*100:.2f} %", (dr, v), xytext={"original": (6, -12), "E1": (8, -16), "E12": (-70, 8)}.get(op, (4, 4)), textcoords="offset points", fontsize=7, color=col)
        TR = json.load(open("registros/resumen_th.json")); sfx = "" if op == "original" else "_" + op
        for k, niv in enumerate(("DE", "NORMA")):
            key = f"{niv}_ff3d{sfx}_3N"
            if key in TR:
                ax[1 + k].plot(np.repeat(np.array(TR[key]["drift_est_prom"]) * 100, 2), yy, color=col, lw=1.8, label=lab)
    ax[0].set_xlabel("desplazamiento de techo (cm)"); ax[0].set_ylabel("cortante basal (tf)"); ax[0].legend(fontsize=7.5, loc="lower right")
    ax[0].set_title("(a) Capacidad con ISE (3D relleno 0.5G); ◆ punto de desempeño ATC-40 ante el DE", fontsize=9, loc="left")
    ax[1].axvline(1.0, color=COL["res"], ls="--", lw=1); ax[1].text(1.0, 0.3, " 1 % IO/DC", fontsize=7, color=COL["res"])
    ax[2].axvline(0.875, color=COL["res"], ls="--", lw=1); ax[2].text(0.875, 0.3, " 1.25 × 0.007 (Art. 49.2)", fontsize=7, color=COL["res"])
    for k, t in enumerate(("(b) 7 registros, sismo de diseño (U = 1), promedio", "(c) 7 registros, verificación E.030 (U = 1.5), promedio")):
        a = ax[1 + k]; a.set_xlabel("deriva máxima de entrepiso (%)"); a.set_ylabel("altura (m)"); a.set_xlim(0, 1.7); a.set_title(t, fontsize=9, loc="left")
    ax[1].legend(fontsize=7, loc="upper right")
    fig.suptitle("Reforzamiento del edificio de 3 niveles por encamisado de columnas – con ISE (resortes de grupo 3D), 7 registros reales escalados (E.030, Arts. 47-49) + FIM",
                 fontsize=11, x=0.01, ha="left")
    fig.tight_layout(); fig.savefig("fig_refuerzo.png", dpi=150, bbox_inches="tight"); fig.savefig("fig_refuerzo.pdf", bbox_inches="tight"); print("ok refuerzo")

if __name__ == "__main__":
    tornado(); refuerzo()
