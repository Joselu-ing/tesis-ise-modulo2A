import pickle, json, numpy as np, desempeno as DS, desempeno_metodos as DM
NOM = {0: "IO", 1: "IO", 2: "LS", 3: "CP", 4: ">CP"}
out = {}
for mod, carp in (("fibras", "res2d"), ("hibrido", "res2d_hib"), ("rotulas", "res2d_rot")):
    for c in ("C1", "C2", "C3", "C4"):
        for d in ("X", "Y"):
            try: R = pickle.load(open(f"{carp}/{c}_{d}.pkl", "rb"))
            except FileNotFoundError: continue
            R.setdefault("n", R.get("n_niv")); R.setdefault("modelo", "fibras" if mod == "fibras" else mod)
            fila = dict(T=R["T"][0], Ke=R["bil"]["Ke"], Vmax=R["bil"]["Vmax"], du=R["bil"]["du"], mu=R["bil"]["mu"], causa=R["bil"].get("causa"))
            for s, fac in DS.SISMOS.items():
                e = DM.asce41(R, fac)
                if not e["ok"]: fila[s] = dict(ok=False); continue
                i = e["paso"]; est, thp = DS.estados(R, i)
                tipos = [r["tipo"] for r in R["rotulas"]]
                nv = int((est[[t == "VIGA" for t in tipos]] >= 2).sum()); nc = int((est[[t == "COL" for t in tipos]] >= 2).sum())
                fila[s] = dict(ok=True, dt=e["droof"], C1=e["C1"], C2=e["C2"], Te=e["Te"], drift=e["dmax"], nivel_elem=NOM[int(est.max())],
                               n_IO=nv + nc, vigas_IO=nv, cols_IO=nc, n_LS=int((est >= 3).sum()), thp=float(np.max(thp)))
            out[f"{mod}|{c}|{d}"] = fila
            def f(s): x = fila[s]; return "--" if not x.get("ok") else f"{x['dt']*100:5.1f}cm {x['drift']*100:.2f}% {x['nivel_elem']:3s} (v{x['vigas_IO']}/c{x['cols_IO']}>IO)"
            print(f"{mod:8s} {c} {d} T={fila['T']:.3f} Ke={fila['Ke']:5.0f} Vmax={fila['Vmax']:4.0f} du={fila['du']*100:4.1f} mu={fila['mu']:.2f} | SE {f('SE')} | DE {f('DE')} | ME {f('ME')}")
json.dump(out, open("res2d_hib/asce41_comparacion.json", "w"), indent=1, default=float)
