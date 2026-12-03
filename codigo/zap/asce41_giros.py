"""Giros de cabeceo frente a los límites IO/LS/CP de la Tabla 8-8 de la ASCE/SEI 41-23, tal como la
reproduce FEMA P-2208 (Parte 3, Apéndice D, p. D-48). Zapata rectangular (A_missing = 0).
b = lado perpendicular a la dirección del momento; Lc = N/(b qc); Ac/Af = N/(qc A)."""
import sys, json, numpy as np; sys.path.insert(0, "../ise")
import pushover2d as P2
QC = 3 * 29.8
BL = [0.3, 1.0, 3.0, 10.0]; AC = [0.02, 0.13, 0.5, 1.0]
TAB = {"IO": [[0.01, 0.007, 0.001, 0.0], [0.02, 0.007, 0.002, 0.0], [0.02, 0.011, 0.002, 0.0], [0.02, 0.015, 0.002, 0.0]],
       "LS": [[0.04, 0.024, 0.003, 0.0], [0.056, 0.04, 0.003, 0.0], [0.068, 0.06, 0.003, 0.0], [0.08, 0.08, 0.003, 0.0]],
       "CP": [[0.05, 0.03, 0.004, 0.0], [0.07, 0.05, 0.004, 0.0], [0.085, 0.075, 0.004, 0.0], [0.1, 0.1, 0.004, 0.0]]}
def lim(niv, bl, ac):
    bl = min(max(bl, BL[0]), BL[-1]); ac = min(max(ac, AC[0]), AC[-1])
    fila = [np.interp(ac, AC, TAB[niv][i]) for i in range(4)]
    return float(np.interp(bl, BL, fila))
out = {}
for n in (2, 3):
    J = json.load(open(f"cabeceo_{n}N.json"))
    for d in ("X", "Y"):
        for s in ("DE", "ME"):
            r = J[f"cabeceo_{d}"][s]
            if not r.get("ok"): continue
            res = {}
            for p, z in r["zap"].items():
                Bx, By = P2.zapata_de(p); L, B = (By, Bx) if d == "Y" else (Bx, By)
                N = z["N"]; ac = N / (QC * B * L); Lc = N / (B * QC); bl = B / Lc
                L_ = {k: lim(k, bl, ac) for k in ("IO", "LS", "CP")}
                th = z["theta"]
                nivel = "IO" if th <= L_["IO"] else ("LS" if th <= L_["LS"] else ("CP" if th <= L_["CP"] else ">CP"))
                res[p] = dict(B=B, L=L, N=N, Ac_Af=ac, b_Lc=bl, theta=th, **{f"lim_{k}": v for k, v in L_.items()}, nivel=nivel, r_IO=th / L_["IO"])
            out[f"{n}N_{d}_{s}"] = res
            niv = [v["nivel"] for v in res.values()]
            peor = max(res.items(), key=lambda t: t[1]["r_IO"])
            print(f"{n}N {d} {s}: IO {niv.count('IO')}, LS {niv.count('LS')}, CP {niv.count('CP')}, >CP {niv.count('>CP')} | max θ/θIO={peor[1]['r_IO']:.2f} (zap {peor[0]}, θ={peor[1]['theta']*1000:.1f} mrad, θIO={peor[1]['lim_IO']*1000:.1f}, Ac/Af={peor[1]['Ac_Af']:.2f}, b/Lc={peor[1]['b_Lc']:.1f})")
json.dump(out, open("asce41_giros.json", "w"), indent=1)
