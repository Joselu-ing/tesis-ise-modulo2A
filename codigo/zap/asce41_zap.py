# ASCE 41-23 cap. 8: capacidad de momento de las zapatas aisladas (cabeceo) frente a la demanda del pushover con ISE
import sys, json, numpy as np
sys.path.insert(0, "../ise"); import pushover2d as P2
RP = json.load(open("reac_pushover.json")); J = json.load(open("../ise/res2d_hib/asce41_comparacion.json"))
QC = 3 * 29.8                     # capacidad esperada = 3 × qadm (ASCE 41-23, 8.4.1.1), tf/m²
H, DF, GC, GS = 0.60, 2.30, 2.4, 1.65
res = {}
for key, caso in (("3N_Y", "C4|Y"), ("3N_X", "C4|X"), ("2N_Y", "C2|Y"), ("2N_X", "C2|X")):
    R = RP[key]; curva = np.array(R["curva"]); d = key[-1]
    filas = {}
    for s in ("DE", "ME"):
        dt = J[f"fibras|{caso.split('|')[0]}|{caso.split('|')[1]}"][s]["dt"]
        i = int(np.clip(np.searchsorted(curva[:, 0], dt), 1, len(curva) - 1))
        Hs = np.array(R["hist"][i - 1])
        for k, p in enumerate(R["puntos"]):
            Bx, By = P2.zapata_de(p); L, B = (By, Bx) if d == "Y" else (Bx, By)
            Wz = (GC * H + GS * (DF - H)) * Bx * By
            N = Hs[k][1] + Wz; M = abs(Hs[k][2]); q = N / (B * L)
            Mc = L * N / 2 * (1 - q / QC); e = M / N
            f = filas.setdefault(p, dict(zapata=P2.ZAPATA_EN[p], L=L))
            f[s] = dict(N=N, M=M, Mc=Mc, ratio=M / Mc, e_L=e / L, levanta=e > L / 6, qmax=(N / (B * L) + 6 * M / (B * L ** 2)) if e <= L / 6 else 2 * N / (3 * B * (L / 2 - e)) if e < L / 2 else float("inf"))
    res[key] = filas
    print(f"\n{key} (pushover de fibras con ISE; ASCE 41: Mc = L·P/2·(1 − q/qc), qc = 3 qadm = {QC/10:.2f} kg/cm²)")
    for p, f in sorted(filas.items(), key=lambda t: int(t[0])):
        de, me = f["DE"], f["ME"]
        print(f"  {p:>3} {f['zapata']:5s} N={de['N']:5.1f}  M_DE={de['M']:5.1f} Mc={de['Mc']:5.1f} M/Mc={de['ratio']:.2f} e/L={de['e_L']:.2f} {'LEV' if de['levanta'] else '   '} q={de['qmax']/10:5.2f} | ME M/Mc={me['ratio']:.2f} e/L={me['e_L']:.2f} q={me['qmax']/10:5.2f}")
json.dump(res, open("asce41_zapatas.json", "w"), indent=1, default=float)
