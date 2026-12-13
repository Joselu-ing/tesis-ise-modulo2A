# -*- coding: utf-8 -*-
"""Análisis tiempo-historia con el conjunto de registros escalados (E.030-2026, Arts. 47-49).

Como los modelos son planos (pórticos en Y), cada par se corre con sus dos componentes por separado y se toma la
mayor respuesta del par; el resultado de diseño es el promedio de los máximos de los 7 pares (Art. 49.1).
Niveles: DE (U = 1; desempeño ATC-40/ASCE 41) y NORMA (U = 1.5; verificación E.030, deriva <= 1.25 x 0.007).
Uso:  python th_registros.py trabajador k nk [carpeta_registros]   |   python th_registros.py resumen [carpeta]"""
import os, sys, json, time, numpy as np
import ise_dinamico as D
D.DT = 0.01                     # paso de integración = paso del registro (diferencia < 0.2 % frente a 0.005 s)
import ise_freefem as F

AQ = os.path.dirname(os.path.abspath(__file__))
# DE va primero: los trabajadores corren los casos en este orden.
# resortes-fim: resortes con el mismo filtro cinemático que ff3d; ff3d-vacio / ff3d-relleno: cimentación 3D sin relleno
# y con relleno de rigidez G (el caso base ff3d usa relleno 0.5G).
MODELOS = {"DE": ["empotrado", "resortes", "resortes-d60", "ff3d", "resortes-fim", "ff3d-vacio", "ff3d-relleno",
                  "ff3d_E12", "sens-Vs-20", "sens-Vs+20"],
           "NORMA": ["ff3d", "ff3d_E12", "ff3d_E1", "ff3d_E123"]}
U_NIVEL = {"DE": 1.0, "NORMA": 1.5}

def casos(carpeta):
    meta = json.load(open(os.path.join(carpeta, "procesados.json")))
    out = []
    for niv, mods in MODELOS.items():
        for mod in mods:
            for n in (3, 2):
                for r in meta["registros"]:
                    for j in (1, 2): out.append((niv, mod, n, r["id"], j))
    return out

def salida(carpeta, c):
    d = os.path.join(carpeta, "res"); os.makedirs(d, exist_ok=True)
    return os.path.join(d, "{}_{}_{}N_{}_{}.json".format(*c))

def correr(carpeta, c):
    niv, mod, n, rid, j = c
    acc = np.load(os.path.join(carpeta, "procesados.npz"))[f"{rid}_{j}"] * U_NIVEL[niv]
    t0 = time.time()
    import edificio2d as E, refuerzo as RF
    E.REFUERZO.clear()
    variante = None
    if mod.startswith("sens-"):                      # variante de sensibilidad del suelo (sensibilidad.VAR): solo 3 niveles
        if n != 3: return None
        import sensibilidad as S
        variante = [x for x in S.VAR if x[0] == mod[5:]][0]; mod = "ff3d"
    variante3d, fim = "relleno50", True
    if mod in ("ff3d-vacio", "ff3d-relleno"):
        variante3d = mod.split("-")[1]; mod = "ff3d"
    import pushover2d as _P2
    d_lat0 = _P2.SUELO.get("d_lateral", 0.0)
    if mod == "resortes-d60":                         # resortes ASCE 41-23 con contacto lateral d = 0.60 m (sin FIM)
        mod = "resortes"; _P2.SUELO["d_lateral"] = 0.60
    if mod == "resortes-fim":
        mod = "resortes"; fim_resortes = True
    else:
        fim_resortes = False
    if "_" in mod:                                   # opción de reforzamiento (p. ej. ff3d_E1): solo para 3 niveles
        if n != 3: return None
        mod, op = mod.split("_"); E.REFUERZO.update(RF.OPC[op])
    for dt_int in (0.01, 0.005, 0.0025):            # si no converge, se repite con un paso de integración menor
        D.DT = dt_int
        if mod == "ff3d":
            if variante: F.KFAC, F.CFAC = variante[4], variante[5]; F.activar(variante[3])
            else: F.activar(variante3d)
            r = F.th_resortes3d(n, F.filtrar_fim(acc, D.DT_S)); F.desactivar(); F.KFAC = F.CFAC = 1.0
        else:
            F.desactivar(); r = D.th_estructura(n, mod, F.filtrar_fim(acc, D.DT_S) if fim_resortes else acc)
        if r["ok"]: break
    D.DT = 0.01; _P2.SUELO["d_lateral"] = d_lat0
    E.REFUERZO.clear()
    u = r["u"]; dr, de = D.derivas(r)
    res = dict(caso=list(c), ok=bool(r["ok"]), T=[float(x) for x in r["T"]], u=float(abs(u[:, -1]).max()),
               V=float(abs(r["V"]).max()), drift=[float(x) for x in dr], drift_est=[float(x) for x in de], u_res=float(abs(u[-1, -1])),
               seg=round(time.time() - t0), dt_int=dt_int, techo=u[::5, -1].astype(float).tolist())
    json.dump(res, open(salida(carpeta, c), "w"))
    return res

def resumen(carpeta):
    meta = json.load(open(os.path.join(carpeta, "procesados.json"))); ids = [r["id"] for r in meta["registros"]]
    out = {}
    for niv, mods in MODELOS.items():
        for mod in mods:
            for n in (2, 3):
                filas = []
                for rid in ids:
                    rs = [json.load(open(salida(carpeta, (niv, mod, n, rid, j)))) for j in (1, 2) if os.path.exists(salida(carpeta, (niv, mod, n, rid, j)))]
                    if len(rs) < 2: continue
                    filas.append(dict(id=rid, u=max(x["u"] for x in rs), V=max(x["V"] for x in rs),
                                      drift=np.max([x["drift"] for x in rs], axis=0).tolist(),
                                      drift_est=np.max([x["drift_est"] for x in rs], axis=0).tolist(), ok=all(x["ok"] for x in rs)))
                if not filas: continue
                dr = np.array([f["drift"] for f in filas]); de = np.array([f["drift_est"] for f in filas])
                out[f"{niv}_{mod}_{n}N"] = dict(n_pares=len(filas), u_prom=float(np.mean([f["u"] for f in filas])),
                    V_prom=float(np.mean([f["V"] for f in filas])), drift_prom=dr.mean(axis=0).tolist(), drift_std=dr.std(axis=0, ddof=1).tolist() if len(filas) > 1 else None,
                    drift1_max=float(dr[:, 0].max()), drift1_min=float(dr[:, 0].min()),
                    drift_est_prom=de.mean(axis=0).tolist(), n_noconv=sum(not f["ok"] for f in filas), pares=filas)
    json.dump(out, open(os.path.join(carpeta, "resumen_th.json"), "w"), indent=1)
    return out

if __name__ == "__main__":
    if sys.argv[1] == "trabajador":
        k, nk = int(sys.argv[2]), int(sys.argv[3]); carpeta = sys.argv[4] if len(sys.argv) > 4 else os.path.join(AQ, "registros")
        cs = casos(carpeta)
        for i, c in enumerate(cs):
            if i % nk != k or os.path.exists(salida(carpeta, c)): continue
            r = correr(carpeta, c)
            if r is None: continue
            print(c, f"u={r['u']*100:.1f} cm drift1={r['drift'][0]*100:.2f}% ok={r['ok']} {r['seg']} s", flush=True)
    elif sys.argv[1] == "uno":
        carpeta = sys.argv[2]; c = (sys.argv[3], sys.argv[4], int(sys.argv[5]), sys.argv[6], int(sys.argv[7])); print(correr(carpeta, c)["u"])
    else:
        carpeta = sys.argv[2] if len(sys.argv) > 2 else os.path.join(AQ, "registros"); r = resumen(carpeta)
        for k, v in r.items(): print(k, v["n_pares"], f"u={v['u_prom']*100:.1f} cm", "deriva prom.", np.round(np.array(v["drift_prom"]) * 100, 2))
