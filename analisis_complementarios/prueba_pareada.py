"""Prueba pareada del efecto de la ISE en la deriva con los siete registros (sismo de diseño).
Usa codigo/ise/registros/resumen_th.json (deriva de la estructura, campo drift_est). Deja resultados/prueba_pareada.json."""
import json, numpy as np
from scipy import stats
import comun
d = json.load(open(comun.ISE / "registros" / "resumen_th.json"))
out = {}
for n in (2, 3):
    emp = np.array([max(p["drift_est"]) for p in d[f"DE_empotrado_{n}N"]["pares"]])
    for m in ("resortes", "ff3d", "resortes-fim", "ff3d-vacio", "ff3d-relleno"):
        if f"DE_{m}_{n}N" not in d or d[f"DE_{m}_{n}N"]["n_pares"] < 7:
            continue
        ise = np.array([max(p["drift_est"]) for p in d[f"DE_{m}_{n}N"]["pares"]])
        dif = ise - emp; t = stats.ttest_rel(ise, emp, alternative="greater"); w = stats.wilcoxon(ise, emp, alternative="greater")
        r = dict(emp=float(emp.mean()), ise=float(ise.mean()), variacion=float(ise.mean() / emp.mean() - 1),
                 pares_aumento=int((dif > 0).sum()), t=float(t.statistic), p_t=float(t.pvalue), p_wilcoxon=float(w.pvalue))
        out[f"{n}N_{m}"] = r
        print(f"{n}N {m:9s} {r['emp']*100:.2f} -> {r['ise']*100:.2f} % ({r['variacion']*100:+.0f} %)  "
              f"t = {r['t']:.2f}  p = {r['p_t']:.3f}  Wilcoxon p = {r['p_wilcoxon']:.3f}  aumentos {r['pares_aumento']}/7")
# efecto de la rigidez de la cimentación con el mismo movimiento de entrada (filtro cinemático en ambos)
for n in (2, 3):
    if all(f"DE_{m}_{n}N" in d and d[f"DE_{m}_{n}N"]["n_pares"] == 7 for m in ("resortes-fim", "ff3d")):
        a = np.array([max(p["drift_est"]) for p in d[f"DE_resortes-fim_{n}N"]["pares"]])
        b = np.array([max(p["drift_est"]) for p in d[f"DE_ff3d_{n}N"]["pares"]])
        out[f"{n}N_ff3d_vs_resortes-fim"] = dict(resortes_fim=float(a.mean()), ff3d=float(b.mean()), variacion=float(b.mean() / a.mean() - 1))
        print(f"{n}N ff3d frente a resortes-fim: {a.mean()*100:.2f} -> {b.mean()*100:.2f} % ({(b.mean()/a.mean()-1)*100:+.0f} %)")
json.dump(out, open(comun.SAL / "prueba_pareada.json", "w"), indent=1)
