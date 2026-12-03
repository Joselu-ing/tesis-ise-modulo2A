import sys, pickle, json, numpy as np; sys.path.insert(0, "../ise")
N_ = int(sys.argv[1]) if len(sys.argv) > 1 else 2; CL_ = "C2" if N_ == 2 else "C4"
import desempeno as DS, desempeno_metodos as DM, pushover2d as P2
NOM = {0: "IO", 1: "IO", 2: "LS", 3: "CP", 4: ">CP"}; QC = 3 * 29.8
out = {}
for d in ("X", "Y"):
    for tag, f in (("lineal", f"../ise/res2d/{CL_}_{d}.pkl"), ("cabeceo", f"cab_{N_}N_{d}.pkl")):
        R = pickle.load(open(f, "rb")); R.setdefault("n", N_); R.setdefault("modelo", "fibras")
        res = dict(T=R["T"][0], Vmax=float(R["bil"]["Vmax"]))
        for s in ("DE", "ME"):
            e = DM.asce41(R, DS.SISMOS[s])
            if not e["ok"]: res[s] = dict(ok=False); continue
            i = e["paso"]; est, thp = DS.estados(R, i); tipos = [r["tipo"] for r in R["rotulas"]]
            r = dict(ok=True, dt=float(e["droof"]), drift=float(e["dmax"]), nivel=NOM[int(est.max())],
                     vig_IO=int((est[[t == "VIGA" for t in tipos]] >= 2).sum()), col_IO=int((est[[t == "COL" for t in tipos]] >= 2).sum()))
            if tag == "cabeceo":
                Z = R["zap"]; h = Z["hist"]; k = min(i, len(h)) - 1; zz = {}
                for j, p in enumerate(Z["puntos"]):
                    Bx, By = P2.zapata_de(p); L, B = (By, Bx) if d == "Y" else (Bx, By)
                    th, M, N, fc, v = h[k][j]; thmax = max(abs(h[q][j][0] - Z["grav"][j][0]) for q in range(k + 1))
                    N0 = Z["grav"][j][2]; Mc = L * N / 2 * (1 - N / (QC * B * L)) if N > 0 else 0.0
                    zz[p] = dict(N0=N0, A_Ac0=QC * B * L / N0, N=N, M=M, Mc=Mc, MMc=abs(M) / Mc if Mc > 0 else np.inf,
                                 contacto=fc, theta=thmax, A_Ac=QC * B * L / N if N > 0 else np.inf)
                r["zap"] = zz
            res[s] = r
        out[f"{tag}_{d}"] = res
        print(d, tag, f"T={res['T']:.3f} Vmax={res['Vmax']:.0f}", {s: (round(res[s]['dt']*100, 1), round(res[s]['drift']*100, 2), res[s]['nivel'], res[s]['vig_IO'], res[s]['col_IO']) for s in ("DE", "ME") if res[s]['ok']})
    for p, z in sorted(out[f"cabeceo_{d}"]["DE"]["zap"].items(), key=lambda t: int(t[0])):
        print(f"   {p:>3} N0={z['N0']:5.1f} A/Ac0={z['A_Ac0']:4.1f} | DE: N={z['N']:5.1f} M/Mc={z['MMc']:4.2f} contacto={z['contacto']*100:3.0f}% θ={z['theta']*1000:6.2f} mrad A/Ac={z['A_Ac']:5.1f}")
json.dump(out, open(f"cabeceo_{N_}N.json", "w"), indent=1, default=float)
