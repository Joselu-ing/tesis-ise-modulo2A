# -*- coding: utf-8 -*-
"""Reforzamiento del edificio de 3 niveles por encamisado de columnas y reevaluación con ISE (modelo 3D con relleno)."""
import os, sys, json, time, numpy as np
import ise_dinamico as D
D.DT = 0.01
import edificio2d as E, ise_freefem as F, ise_continuo as C, pushover2d as P2
RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "res_ise", "refuerzo"); os.makedirs(RES, exist_ok=True)
OPC = {"original": {}, "E1": dict(pisos=["Story1"], e=0.10, nb=12, barra="5/8"),
       "E12": dict(pisos=["Story1", "Story2"], e=0.10, nb=12, barra="5/8"),
       "E123": dict(pisos=["Story1", "Story2", "Story3"], e=0.10, nb=12, barra="5/8"),
       "E123g": dict(pisos=["Story1", "Story2", "Story3"], e=0.15, nb=16, barra="5/8")}
def poner(op): E.REFUERZO.clear(); E.REFUERZO.update(OPC[op])
def th(op, n, base, acc, U=1.0):
    poner(op)
    if base == "ff3d": F.activar("relleno50"); r = F.th_resortes3d(n, F.filtrar_fim(acc * U, D.DT_S)); F.desactivar()
    else: F.desactivar(); r = D.th_estructura(n, base, acc * U)
    tot, est = D.derivas(r); E.REFUERZO.clear()
    return dict(T=float(r["T"][0]), u=float(abs(r["u"][:, -1]).max()), V=float(abs(r["V"]).max()), drift=tot.tolist(), drift_est=est.tolist(), ok=bool(r["ok"]))
def po(op, n, base):
    poner(op)
    if base == "ff3d": F.activar("relleno50")
    I = E.modelo(n, "Y", "rigida" if base == "empotrado" else "ise"); E.modal(I); c = E.pushover(I); iu, causa = E.estado_ultimo(I)
    F.desactivar(); E.REFUERZO.clear(); c = np.array(c); V = c[:, 1]; Vm = V.max(); k = np.argmax(V >= 0.6 * Vm)
    return dict(curva=c.tolist(), iu=int(iu), causa=causa, Ke=float(V[k] / c[k, 0]), Vmax=float(Vm), du=float(c[iu, 0]), T=[float(x) for x in I["T"]])
if __name__ == "__main__":
    acc = np.load(os.path.join(D.RES, "sismo.npz"))["sup_fe"]
    for tarea in sys.argv[1].split(","):
        op, n, base, tipo = tarea.split(":"); n = int(n); f = os.path.join(RES, f"{tipo}_{op}_{base}_{n}N.json")
        if os.path.exists(f): continue
        t0 = time.time()
        r = po(op, n, base) if tipo == "po" else th(op, n, base, acc, 1.5 if tipo == "thN" else 1.0)
        json.dump(r, open(f, "w"), default=lambda o: np.asarray(o).tolist())
        print(tarea, {k: v for k, v in r.items() if k != "curva"}, f"{time.time()-t0:.0f}s", flush=True)
