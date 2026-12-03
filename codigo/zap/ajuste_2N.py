# 2N: presión de servicio y deslizamiento con sismo E.030; empuje pasivo sobre la cara de la zapata y refuerzo mínimo
import json, math, numpy as np
exec(open("verificar.py").read().split("def evaluar")[0])
PHI = 28; KP = math.tan(math.radians(45 + PHI / 2)) ** 2
def pasivo(b):   # empuje pasivo de Rankine sobre la cara de la zapata (profundidad DF-H a DF), ancho b, movilizado al 50 %
    return 0.5 * 0.5 * GS * KP * (DF ** 2 - (DF - H) ** 2) * b
def revisar(n, Bxy=None):
    G = R[f"{n}N"]["grav"]; S = R[f"{n}N"]["sismo"]; out = {}
    for p in sorted(G["CM"], key=int):
        Bx, By = (Bxy or {}).get(p, P2.zapata_de(p)); A = Bx * By
        D = np.array(G["CM"][p]); L = np.array(G["CV"][p]) + np.array(G["CV AZOTEA"][p]); Wz = (GC * H + GS * (DF - H)) * A
        def base(v): Fx, Fy, Fz, Mx, My = v; return Fz, abs(Mx) + abs(Fy) * H, abs(My) + abs(Fx) * H, abs(Fx), abs(Fy)
        Nd, Mxd, Myd, _, _ = base(D); Nl, Mxl, Myl, _, _ = base(L)
        q, _, _ = presion(Nd + Nl + Wz, Mxd + Mxl, Myd + Myl, Bx, By)
        fs, fsp = 1e9, 1e9
        for D_ in ("X", "Y"):
            Ne, _, _, Fx, Fy = base(np.array(S[D_]["R"][p])); He = math.hypot(Fx, Fy)
            N = Nd + Nl + Wz - 0.8 * Ne
            fs = min(fs, MU * max(N, 0) / (0.8 * He))
            # pasivo en las dos direcciones, combinado vectorialmente con el cortante
            Pp = math.hypot(pasivo(By) * Fx / He, pasivo(Bx) * Fy / He)
            fsp = min(fsp, (MU * max(N, 0) + Pp) / (0.8 * He))
        out[p] = dict(Bx=Bx, By=By, q=q / 10, FS=fs, FSp=fsp)
    return out
r = revisar(2)
for p, v in r.items(): print(p, P2.ZAPATA_EN[p], f"q={v['q']:.2f}  FS={v['FS']:.2f}  FS+pasivo={v['FSp']:.2f}")
json.dump(r, open("ajuste_2N.json", "w"), indent=1)
# ampliación mínima (pasos de 5 cm por lado) para q ≤ qadm y FS ≥ 1.25 con pasivo
LIM = 1.25; nuevo = {}
for p in ("9", "10", "15"):
    Bx0, By0 = P2.zapata_de(p)
    for k in range(0, 60):
        b = (round(Bx0 + 0.10 * k, 2), round(By0 + 0.10 * k, 2))
        v = revisar(2, {p: b})[p]
        if v["q"] <= QADM / 10 and v["FSp"] >= LIM: nuevo[p] = dict(b=b, **v); break
    print("ampliar", p, (Bx0, By0), "->", nuevo[p]["b"], f"q={nuevo[p]['q']:.2f} FS+pasivo={nuevo[p]['FSp']:.2f} FS sin pasivo={nuevo[p]['FS']:.2f}")
# deslizamiento global del edificio
G = R["2N"]["grav"]; S = R["2N"]["sismo"]
for D_, k in (("X", 0), ("Y", 1)):
    Ntot = sum(G["CM"][p][2] + G["CV"][p][2] + G["CV AZOTEA"][p][2] + (GC * H + GS * (DF - H)) * np.prod(P2.zapata_de(p)) for p in G["CM"])
    V = sum(abs(S[D_]["R"][p][k]) for p in G["CM"])
    print("global", D_, f"FS = μΣN/(0.8ΣV) = {MU*Ntot/(0.8*V):.2f}")
json.dump(nuevo, open("ajuste_2N_ampliacion.json", "w"), indent=1)
