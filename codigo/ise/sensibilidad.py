# -*- coding: utf-8 -*-
"""Sensibilidad de la respuesta con ISE (modelo 3D con relleno) a los parámetros inciertos del suelo.
Métrica: periodo y deriva del 1.er piso ante el sismo de diseño (registro artificial E.030 filtrado por la FIM)."""
import os, sys, json, time, numpy as np
import ise_dinamico as D
D.DT = 0.01
import ise_freefem as F, ise_continuo as C
RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "res_ise", "sensibilidad"); os.makedirs(RES, exist_ok=True)
# (nombre, etiqueta del parámetro, valor, caso de malla, KFAC, CFAC)
VAR = [("base", "caso base", "G_rel = 0.5G, H = 30 m, Vs = 175 m/s", "relleno50", 1.0, 1.0),
       ("Grel25", "rigidez del relleno", "G_rel = 0.25G", "relleno25", 1.0, 1.0),
       ("Grel100", "rigidez del relleno", "G_rel = G", "relleno", 1.0, 1.0),
       ("H15", "profundidad del estrato", "H = 15 m", "relleno50_H15", 1.0, 1.0),
       ("H45", "profundidad del estrato", "H = 45 m", "relleno50_H45", 1.0, 1.0),
       ("Vs-20", "Vs del suelo (G ~ Vs²)", "Vs − 20 %", "relleno50", 0.64, 1.0),
       ("Vs+20", "Vs del suelo (G ~ Vs²)", "Vs + 20 %", "relleno50", 1.44, 1.0),
       ("C0", "amortiguamiento de radiación", "sin amortiguadores", "relleno50", 1.0, 0.0),
       ("C2", "amortiguamiento de radiación", "NIST × 2", "relleno50", 1.0, 2.0)]
def correr(nombre, n):
    v = [x for x in VAR if x[0] == nombre][0]; out = os.path.join(RES, f"{nombre}_{n}N.json")
    if os.path.exists(out): return json.load(open(out))
    F.KFAC, F.CFAC = v[4], v[5]; F.activar(v[3])
    acc = F.filtrar_fim(np.load(os.path.join(D.RES, "sismo.npz"))["sup_fe"], D.DT_S); t0 = time.time()
    for dt_int in (0.01, 0.005, 0.0025):          # si no converge, se repite con un paso menor
        D.DT = dt_int; F.activar(v[3]); r = F.th_resortes3d(n, acc)
        if r["ok"]: break
    D.DT = 0.01; F.desactivar(); F.KFAC = F.CFAC = 1.0
    u = r["u"]; uu = np.c_[np.zeros(len(u)), u]; dr = np.abs(np.diff(uu, axis=1) / np.diff(r["H"])[None, :]).max(axis=0)
    tot, est = D.derivas(r)
    res = dict(nombre=nombre, param=v[1], valor=v[2], n=n, T=float(r["T"][0]), u=float(abs(u[:, -1]).max()), drift=[float(x) for x in dr],
               drift_est=[float(x) for x in est], ok=bool(r["ok"]), seg=round(time.time() - t0))
    json.dump(res, open(out, "w")); return res
if __name__ == "__main__":
    lista = sys.argv[2].split(",") if len(sys.argv) > 2 else [v[0] for v in VAR]
    for n in [int(x) for x in sys.argv[1].split(",")]:
        for nm in lista:
            r = correr(nm, n); print(nm, n, f"T={r['T']:.3f} u={r['u']*100:.1f} drift1={r['drift'][0]*100:.2f}% ({r['seg']} s)", flush=True)

# ------------------------------------------------------------------ versión estática no lineal: pushover + ATC-40
def po(nombre, n, refuerzo=None, base="ise"):
    """Pushover con la variante de suelo y punto de desempeño ATC-40 (SE, DE, ME). Métrica menos sensible al registro."""
    import edificio2d as E, pushover2d as P2, desempeno as DS
    tag = nombre + (f"_{refuerzo}" if refuerzo else "") + ("_emp" if base == "rigida" else "")
    out = os.path.join(RES, f"po_{tag}_{n}N.json")
    if os.path.exists(out): return json.load(open(out))
    if refuerzo:
        import refuerzo as RF; E.REFUERZO.clear(); E.REFUERZO.update(RF.OPC[refuerzo])
    if base == "ise" and nombre != "gazetas":
        v = [x for x in VAR if x[0] == nombre][0]; F.KFAC, F.CFAC = v[4], v[5]; F.activar(v[3])
    else: F.desactivar()
    t0 = time.time()
    I = E.modelo(n, "Y", base); E.modal(I); c = E.pushover(I)
    iu, causa = E.estado_ultimo(I); bl = P2.bilineal(c, iu=iu); bl["causa"] = causa
    R = {k: I[k] for k in ("Z", "NIV", "H", "W", "T", "PF", "alfa", "curva", "pisos", "rot", "base_u", "base_u0", "base_w0", "base_y0", "rotulas")}
    R.update(iu=iu, bil=bl, MON={k: v for k, v in E.MON.items()})
    ev = DS.evaluar(R)
    F.desactivar(); F.KFAC = F.CFAC = 1.0; E.REFUERZO.clear()
    res = dict(nombre=tag, n=n, T=float(I["T"][0]), Ke=float(bl["Ke"]), Vmax=float(bl["Vmax"]), du=float(bl["du"]), causa=causa, seg=round(time.time() - t0),
               niveles={s: dict(ok=e["ok"], droof=e.get("droof"), dmax=e.get("dmax"), derivas=[float(x) for x in e.get("derivas", [])],
                                nivel=e.get("nivel"), nivel_txt=e.get("nivel_txt"), beff=e.get("beff")) for s, e in ev.items()})
    json.dump(res, open(out, "w"), default=float); return res
