# -*- coding: utf-8 -*-
"""Resultados del tiempo-historia con los 7 registros reales (promedio de los máximos, E.030-2026 Art. 49.1)."""
import os, json, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import th_registros as TR, ise_teoria as TE
COL = TE.COL; C = "registros"; F = os.path.join(C, "figuras")
R = TR.resumen(C); M = json.load(open("res_ise/metodos/comparacion.json"))
CAS = [("empotrado", "empotrado", "#8a8a84"), ("resortes", "Gazetas", COL["res"]), ("ff3d", "3D relleno", COL["con"]), ("ff3d_E12", "3D + E12", "#2a78d6")]
H = {2: [0, 5.4, 8.6], 3: [0, 5.4, 8.6, 11.8]}
fig, ax = plt.subplots(2, 3, figsize=(16, 10))
for i, n in enumerate((2, 3)):
    # (a) deriva estructural máxima por par y promedio
    x = ax[i, 0]; k = 0
    for mod, lab, col in CAS:
        key = f"DE_{mod}_{n}N"
        if key not in R: continue
        v = [max(p["drift_est"]) * 100 for p in R[key]["pares"]]
        x.scatter(np.full(len(v), k) + np.linspace(-0.15, 0.15, len(v)), v, color=col, s=22, alpha=0.8)
        m = np.mean(v); x.hlines(m, k - 0.3, k + 0.3, color=col, lw=2.5); x.text(k + 0.32, m, f"{m:.2f} %", va="center", fontsize=8)
        k += 1
    x.axhline(1.0, color=COL["res"], ls="--", lw=1); x.set_xticks(range(k)); x.set_xticklabels([c[1] for c in CAS if f"DE_{c[0]}_{n}N" in R], fontsize=8)
    x.set_ylabel("deriva máxima de entrepiso (%)"); x.set_title(f"({'ad'[i]}) {n}N, sismo de diseño: 7 pares y promedio", fontsize=9.5, loc="left")
    # (b) perfiles promedio DE
    x = ax[i, 1]; yy = np.repeat(H[n], 2)[1:-1]
    for mod, lab, col in CAS:
        key = f"DE_{mod}_{n}N"
        if key in R: x.plot(np.repeat(np.array(R[key]["drift_est_prom"]) * 100, 2), yy, color=col, lw=2, label=lab)
    x.axvline(1.0, color=COL["res"], ls="--", lw=1); x.text(1.0, H[n][-1] * 0.95, " 1 % IO/DC", fontsize=7.5, color=COL["res"])
    x.set_xlim(0, 1.6); x.set_xlabel("deriva promedio (%)"); x.set_ylabel("altura (m)"); x.legend(fontsize=8)
    x.set_title(f"({'be'[i]}) {n}N, sismo de diseño (U = 1): promedio de máximos", fontsize=9.5, loc="left")
    # (c) verificación E.030
    x = ax[i, 2]
    for mod, lab, col in CAS:
        key = f"NORMA_{mod}_{n}N"
        if key in R: x.plot(np.repeat(np.array(R[key]["drift_est_prom"]) * 100, 2), yy, color=col, lw=2, label=f"{lab} ({R[key]['n_pares']} pares)")
    x.axvline(0.875, color=COL["res"], ls="--", lw=1); x.text(0.875, H[n][-1] * 0.95, " 0.875 % (Art. 49.2)", fontsize=7.5, color=COL["res"])
    x.set_xlim(0, 2.0); x.set_xlabel("deriva promedio (%)"); x.legend(fontsize=8)
    x.set_title(f"({'cf'[i]}) {n}N, verificación E.030 (U = 1.5)", fontsize=9.5, loc="left")
fig.tight_layout(); fig.savefig(os.path.join(F, "fig_th_registros.png"), dpi=150, bbox_inches="tight"); fig.savefig(os.path.join(F, "fig_th_registros.pdf"), bbox_inches="tight")
# comparación con los métodos estáticos
fig, x = plt.subplots(figsize=(7.2, 4.8)); casos = [("empotrado_2N", "DE_empotrado_2N"), ("gazetas_2N", "DE_resortes_2N"), ("ff3d_2N", "DE_ff3d_2N"),
     ("empotrado_3N", "DE_empotrado_3N"), ("gazetas_3N", "DE_resortes_3N"), ("ff3d_3N", "DE_ff3d_3N"), ("ff3d_E12_3N", "DE_ff3d_E12_3N")]
w = 0.2
for j, (m, col) in enumerate((("ATC-40", "#2a78d6"), ("FEMA 440", "#1baf7a"), ("ASCE 41-23", "#eda100"))):
    x.bar(np.arange(len(casos)) + (j - 1.5) * w, [M[a]["DE"][m]["dmax"] * 100 for a, _ in casos], w * 0.9, color=col, label=m)
x.bar(np.arange(len(casos)) + 1.5 * w, [max(R[b]["drift_est_prom"]) * 100 if b in R else np.nan for _, b in casos], w * 0.9, color="k", label="T-H, 7 registros (promedio)")
x.axhline(1.0, color=COL["res"], ls="--", lw=1); x.set_xticks(range(len(casos)))
x.set_xticklabels(["2N empotrado", "2N Gazetas", "2N 3D relleno", "3N empotrado", "3N Gazetas", "3N 3D relleno", "3N 3D + E12"], rotation=20, fontsize=8)
x.set_ylabel("deriva máxima (%)"); x.legend(fontsize=8, ncol=4, loc="upper left"); x.set_ylim(0, 1.4)
x.set_title("Sismo de diseño: métodos estáticos frente al tiempo-historia con registros reales", fontsize=9.5, loc="left")
fig.tight_layout(); fig.savefig(os.path.join(F, "fig_th_vs_metodos.png"), dpi=150, bbox_inches="tight"); fig.savefig(os.path.join(F, "fig_th_vs_metodos.pdf"), bbox_inches="tight")
for k, v in R.items(): print(k, v["n_pares"], "u=%.1f" % (v["u_prom"] * 100), "est", np.round(np.array(v["drift_est_prom"]) * 100, 2), "noconv", v["n_noconv"])
