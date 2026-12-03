"""Paso 2. Verificación por cortante de vigas y columnas (sección «Verificación por cortante» del cap. III).
Demanda: cortante máximo de cada elemento hasta el punto de desempeño ATC-40 (registrado en pushovers.py).
Capacidad: columnas, ASCE/SEI 41-17 ec. 10-3 (k_nl = 1 y 0.7); vigas, E.060 (Vc + Vs). Propiedades
nominales para la verificación y esperadas para Vy/Vo. Requiere resultados/pushover.pkl.
Salidas: resultados/cortante.json y resultados/tabla_cortante.tex."""
import math, json, pickle, numpy as np
import comun
from sismo_ise import entrada
from etiquetas import etiqueta
KN = 9.80665                     # kN por tf

AB = {"3/8": 0.71e-4, "1/2": 1.29e-4}       # m²

def vc_col(fc_mpa, Nu_kN, Ag, d, MVd, knl):
    MVd = min(max(MVd, 2.0), 4.0)
    raiz = math.sqrt(max(1 + Nu_kN / (0.5 * math.sqrt(fc_mpa) * Ag * 1e3), 0.0))
    return knl * 0.5 * math.sqrt(fc_mpa) / MVd * raiz * 0.8 * Ag * 1e3          # kN

def alma(rects, dr, n=301):
    """Alma que resiste el cortante en la dirección dr: franjas de la sección con la mayor extensión en esa dirección."""
    i_t, i_p = (0, 1) if dr == "Y" else (1, 0)          # coordenada transversal y paralela a la fuerza
    lo = min(r[i_t] for r in rects); hi = max(r[i_t + 2] for r in rects); xs = np.linspace(lo, hi, n); dx = xs[1] - xs[0]
    prof = []
    for x in xs:
        segs = sorted((r[i_p], r[i_p + 2]) for r in rects if r[i_t] - 1e-9 <= x <= r[i_t + 2] + 1e-9)
        tot, cur = 0.0, None
        for a_, b_ in segs:
            if cur is None or a_ > cur[1] + 1e-9:
                if cur: tot += cur[1] - cur[0]
                cur = [a_, b_]
            else: cur[1] = max(cur[1], b_)
        if cur: tot += cur[1] - cur[0]
        prof.append(tot)
    prof = np.array(prof); h = prof.max(); bw = (np.abs(prof - h) < 1e-6).sum() * dx
    return float(h), round(bw * 20) / 20

def capacidad(d, R, r, Lc, esperada):
    nl = d["NL"]; fc = d["FC"] * (nl["K_FC"] if esperada else 1.0) * 0.0980665          # MPa
    fyh = nl["FYH"] * (nl["K_FY"] if esperada else 1.0) * 0.0980665
    if r["tipo"] == "COL":
        nom_sec = next(cc[3] for cc in d["COLUMNAS"] if cc[1] == r["punto"] and cc[2] == r["piso"])
        a = entrada.armado_columna(d, nom_sec, r["piso"]); assert a, nom_sec
        h, bw = alma(r["rects"], R["dir"]); dd = 0.8 * h; Ag = h * bw
        Av = 2 * AB[a["estribo"]]; s = a["s"]
        Vs = Av * fyh * 1e3 * dd / s                                     # kN
        Nu = max(r["N"], 0.0) * KN
        out = {}
        for knl in (1.0, 0.7):
            out[knl] = knl * Vs + vc_col(fc, Nu, Ag, dd, Lc / (2 * dd), knl)
        return dict(V1=out[1.0], V07=out[0.7], bw=bw, h=h, d=dd, s=s, Vs=Vs)
    nom_sec = next(v[4] for v in d["VIGAS"] if v[0] == r["nombre"] and v[3] == r["piso"])
    a = entrada.armado_viga(d, r["nombre"], nom_sec, r["piso"]); assert a, r["nombre"]
    b, h = r["b"], r["h"]; dd = h - 0.06; s = a["s"]; Av = 2 * AB[a["estribo"]]
    Vs = Av * fyh * 1e3 * dd / s; Vc = 0.17 * math.sqrt(fc) * b * dd * 1e3
    return dict(V1=Vc + Vs, V07=Vs, bw=b, h=h, d=dd, s=s, Vs=Vs)     # V07: sin Vc (zona de rótula con demanda alta)

def pares(R):
    """Longitud libre de cada elemento: distancia entre las posiciones de sus rótulas i y j."""
    g = {}
    for k, r in enumerate(R["rotulas"]):
        g.setdefault((r["tipo"], r["nombre"], r["piso"], r.get("punto"), r["x0"], r.get("portico")), {})[r["extremo"]] = k
    L = {}
    for key, e in g.items():
        if "i" in e and "j" in e:
            pa, pb = R["rotulas"][e["i"]]["pos"], R["rotulas"][e["j"]]["pos"]
            Lc = math.hypot(pb[0] - pa[0], pb[1] - pa[1])
            L[e["i"]] = Lc; L[e["j"]] = Lc
    return L


if __name__ == "__main__":
    P = pickle.load(open(comun.SAL / "pushover.pkl", "rb")); res = {}; filas_tex = []
    for n in ("2N", "3N"):
        d = entrada.leer_excel(comun.excel(n)); NIV = [p for p, _ in d["PISOS"]]
        for dr in "XY":
            for b in ("rigida", "ise"):
                v = P[(n, dr, b)]; R, E, H = v["R"], v["E"], v["V"]
                L = pares(R); filas = []
                pasos = {s: E[s]["ATC-40"]["paso"] for s in ("DE", "ME")}
                for k, r in enumerate(R["rotulas"]):
                    Lc = L.get(k, 3.0)
                    cE = capacidad(d, R, r, Lc, True); cN = capacidad(d, R, r, Lc, False)
                    rot = R["rot"][:, k, 0]; ey = R["mat"]["ey"]
                    iy = next((i for i in range(len(rot)) if abs(rot[i]) >= ey), None)
                    Vy = (H[iy, k] if iy is not None else H[:, k].max()) * KN
                    el, pos = etiqueta(d, r)
                    f = dict(elem=el, pos=pos, tipo=r["tipo"], nivel=NIV.index(r["piso"]) + 1, Lc=Lc, Vy=Vy,
                             fluye=iy is not None, VoE1=cE["V1"], VoE07=cE["V07"], VnN1=cN["V1"], VnN07=cN["V07"],
                             bw=cE["bw"], h=cE["h"], d=cE["d"], s=cE["s"])
                    for s, i in pasos.items(): f[f"V_{s}"] = H[: i + 1, k].max() * KN
                    filas.append(f)
                res[f"{n}_{dr}_{b}"] = dict(filas=filas, pasos=pasos)
                col = [x for x in filas if x["tipo"] == "COL" and x["fluye"]]
                rr = [x["Vy"] / x["VoE1"] for x in col]
                for s in ("DE", "ME"):
                    c = max([x for x in filas if x["tipo"] == "COL"], key=lambda x: x[f"V_{s}"] / x["VnN1"])
                    g = max([x for x in filas if x["tipo"] == "VIGA"], key=lambda x: x[f"V_{s}"] / x["VnN1"])
                    t = lambda x: f"{x['elem']} & {x[f'V_{s}']/KN:.1f} / {x['VnN1']/KN:.1f} & {x[f'V_{s}']/x['VnN1']:.2f}"
                    filas_tex.append(f"{n} & {dr} & {'Rígida' if b == 'rigida' else 'ISE'} & {s} & {t(c)} & {t(g)} \\\\")
                print(f"{n} {dr} {b}: D/C máx DE {max(x['V_DE']/x['VnN1'] for x in filas):.2f}, "
                      f"ME {max(x['V_ME']/x['VnN1'] for x in filas):.2f}; Vy/Vo medio {np.mean(rr):.2f} "
                      f"({min(rr):.2f}-{max(rr):.2f})", flush=True)
    json.dump(res, open(comun.SAL / "cortante.json", "w"), indent=1)
    open(comun.SAL / "tabla_cortante.tex", "w", encoding="utf-8").write("\n".join(filas_tex) + "\n")
    print("guardado", comun.SAL / "cortante.json")
