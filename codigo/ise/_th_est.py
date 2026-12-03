# Deriva de la estructura (sin traslación ni cabeceo rígido) para los tiempo-historia con la señal de comparación
import numpy as np, json, os, ise_dinamico as D
for nom, f in (("resortes", "th_resortes"), ("vacio_ffm", "th_ff3d_vacio_ffm"), ("relleno50_ffm", "th_ff3d_relleno50_ffm"),
               ("relleno50_fim", "th_ff3d_relleno50_fim"), ("relleno_ffm", "th_ff3d_relleno_ffm")):
    for n in (2, 3):
        p = f"res_ise/{f}_{n}N.npz"
        if not os.path.exists(p): print("falta", p); continue
        r = dict(np.load(p, allow_pickle=True)); tot, est = D.derivas(r)
        out = dict(T=float(np.atleast_1d(r["T"])[0]), u=float(abs(r["u"][:, -1]).max()), V=float(abs(r["V"]).max()), drift=[float(x) for x in tot], drift_est=[float(x) for x in est], ok=bool(r.get("ok", True)))
        json.dump(out, open(f"res_ise/th_est/{nom}_{n}N.json", "w")); print(nom, n, round(out["u"]*100, 1), [round(x*100, 2) for x in est])
