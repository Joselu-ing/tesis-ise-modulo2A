import warnings, json, sys, time, os; warnings.filterwarnings("ignore")
import global3d as G, pushover2d as P, numpy as np, openseespy.opensees as ops
CASOS = []
for nom, n, base, fk in [("C1",2,"rigida",1.0),("C2",2,"ise",1.0),("C3",3,"rigida",1.0),("C4",3,"ise",1.0)]:
    for dr in ("X","Y"):
        for pat in ("modal","uniforme"): CASOS.append((nom,n,base,fk,dr,pat))
for nom, n, fk in [("C2-LI",2,0.5),("C2-LS",2,2.0),("C4-LI",3,0.5),("C4-LS",3,2.0)]:
    for dr in ("X","Y"): CASOS.append((nom,n,"ise",fk,dr,"modal"))
CASOS.sort(key=lambda c: (c[5] != "modal", "-" in c[0]))
w, nw = int(sys.argv[1]), int(sys.argv[2])
for i, (nom,n,base,fk,dr,pat) in enumerate(CASOS):
    if i % nw != w: continue
    f = f"res3d/{nom}_{dr}_{pat}.json"
    if os.path.exists(f): continue
    t0 = time.time()
    M = G.construir(n, base, factor_k=fk); G.gravedad(M); T = G.modal(M)
    cur, der = G.pushover(M, dr, pat, deriva_techo=0.03, du=0.003)
    dfm = M["deform"]; iu, causa = P.estado_ultimo(cur, dfm); b = P.bilineal(cur, iu=iu); b["causa"] = causa
    inv = {x: e for e, t in M["SUBE"].items() for x in t}
    gob = M["gob"][iu - 1] if iu >= 1 else None; eg = M["ELEM"][inv[gob] - 1] if gob in inv else None
    H = M["Z"][M["NIV"][-1]]; W = sum(M["W_PISO"].values())
    R = dict(caso=nom, n=n, base=base, fk=fk, dir=dr, patron=pat, T=T, part=[[p[0], p[1]] for p in M["part"]], W=W, H=H,
             curva=cur.tolist(), der=der.tolist(), deform=dfm.tolist(), rot=M["rot"].tolist(), iu=iu, bil=b,
             gob=[str(x) for x in eg] if eg else None,
             resortes=M.get("SUELO_RES", {}))
    json.dump(R, open(f, "w"), default=float)
    print(nom, dr, pat, f"T1={T[0]:.3f} Vmax={b['Vmax']:.1f} Ke={b['Ke']:.0f} Vy={b['Vy']:.1f} du={b['du']:.3f} mu={b['mu']:.2f} ({causa}; {eg[4] if eg else ''} {eg[5] if eg else ''}) t={time.time()-t0:.0f}s", flush=True)
