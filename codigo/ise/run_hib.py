import warnings, sys, os, time, pickle; warnings.filterwarnings("ignore")
import edificio2d as E, pushover2d as P2, numpy as np
CASOS = [(nom, n, base, d) for nom, n, base in [("C3",3,"rigida"),("C4",3,"ise"),("C1",2,"rigida"),("C2",2,"ise")] for d in ("Y","X")]
w, nw = int(sys.argv[1]), int(sys.argv[2])
for i, (nom, n, base, d) in enumerate(CASOS):
    if i % nw != w: continue
    f = f"res2d_hib/{nom}_{d}.pkl"
    if os.path.exists(f): continue
    t0 = time.time()
    I = E.modelo(n, d, base, 1.0, tipo="hibrido"); E.modal(I); c = E.pushover(I)
    iu, causa = E.estado_ultimo(I); bl = P2.bilineal(c, iu=iu); bl["causa"] = causa
    keep = {k: I[k] for k in ("n_niv","dir","base","Z","NIV","H","W","masa","T","phi","PF","alfa","curva","pisos","rot","base_u",
                              "base_u0","base_w0","base_y0","rotulas","modelo")}
    keep.update(caso=nom, n=n, iu=iu, bil=bl, MON={k: v for k, v in E.MON.items()})
    pickle.dump(keep, open(f, "wb"))
    print(nom, d, f"T1={I['T'][0]:.3f} Vmax={bl['Vmax']:.1f} Ke={bl['Ke']:.0f} Vy={bl['Vy']:.1f} du={bl['du']:.3f} mu={bl['mu']:.2f} {causa} {time.time()-t0:.0f}s", flush=True)
