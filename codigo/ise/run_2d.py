import warnings, sys, os, time, pickle; warnings.filterwarnings("ignore")
import edificio2d as E, pushover2d as P2, numpy as np
CASOS = []
for nom, n, base, fk in [("C1",2,"rigida",1.0),("C2",2,"ise",1.0),("C3",3,"rigida",1.0),("C4",3,"ise",1.0),
                         ("C2-LI",2,"ise",0.5),("C2-LS",2,"ise",2.0),("C4-LI",3,"ise",0.5),("C4-LS",3,"ise",2.0)]:
    for d in ("X","Y"): CASOS.append((nom,n,base,fk,d))
CASOS.sort(key=lambda c: (("-" in c[0]), -c[1]))   # primero los principales, 3N antes
w, nw = int(sys.argv[1]), int(sys.argv[2])
for i, (nom,n,base,fk,d) in enumerate(CASOS):
    if i % nw != w: continue
    f = f"res2d/{nom}_{d}.pkl"
    if os.path.exists(f): continue
    t0 = time.time()
    I = E.modelo(n, d, base, fk); E.modal(I); c = E.pushover(I)
    iu, causa = E.estado_ultimo(I); bl = P2.bilineal(c, iu=iu); bl["causa"] = causa
    keep = {k: I[k] for k in ("n_niv","dir","base","factor_k","Z","NIV","H","W","masa","T","phi","PF","alfa","m","curva","pisos","rot","base_u","base_u0","base_w0","base_y0",
                              "rotulas","dibujo","marcos","resortes","err_axial","XZ")}
    keep.update(caso=nom, iu=iu, bil=bl, MON={k: v for k, v in E.MON.items()})
    pickle.dump(keep, open(f, "wb"))
    print(nom, d, f"T1={I['T'][0]:.3f} Vmax={bl['Vmax']:.1f} Ke={bl['Ke']:.0f} Vy={bl['Vy']:.1f} du={bl['du']:.3f} mu={bl['mu']:.2f} {causa} {time.time()-t0:.0f}s", flush=True)
