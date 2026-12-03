"""Convergencia de malla 3D (zapata aislada) y corrección de la malla del modelo de grupo."""
import numpy as np, os, sys, json
AQ = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(AQ))
import pushover2d as P2
def diag(m): return np.diag(np.loadtxt(os.path.join(AQ, f"m3d/K_{m}.txt")))
def richardson(hs, ks):
    """K(h) = Kinf + c h^p con los tres valores más finos."""
    (h1, h2, h3), (k1, k2, k3) = hs[-3:], ks[-3:]
    from scipy.optimize import brentq
    g = lambda p: (k1 - k2) / (k2 - k3) - (h1 ** p - h2 ** p) / (h2 ** p - h3 ** p)
    try: p = brentq(g, 0.3, 4.0)
    except ValueError: p = 1.0
    c = (k2 - k3) / (h2 ** p - h3 ** p); return k3 - c * h3 ** p, p
def resultados():
    out = {}
    for D, hs in ((0.0, [0.30, 0.20, 0.14, 0.10]), (2.3, [0.60, 0.50, 0.40, 0.30, 0.20, 0.14, 0.10])):
        Ks = np.array([diag(f"aislada_D{int(D*10):02d}_h{int(h*100):03d}") for h in hs])
        inf = []; ps = []
        for c in range(6):
            k, p = richardson(hs, Ks[:, c]); inf.append(k); ps.append(p)
        out[D] = dict(h=hs, K=Ks.tolist(), Kinf=inf, p=ps)
    # Gazetas / Pais-Kausel superficial y con excavación para Z-1 (Bx = 1.9 en x, By = 1.6 en y)
    rX = P2.resortes_zapata(1.9, 1.6, "X"); rY = P2.resortes_zapata(1.9, 1.6, "Y")
    G = rY["G"]; L, B = 1.9, 1.6; r = L / B; nu = 0.3
    sup = [G * B / (2 - nu) * (3.4 * r ** 0.65 + 1.2), G * B / (2 - nu) * (3.4 * r ** 0.65 + 0.4 * r + 0.8), rY["Kz_sur"],
           G * B ** 3 / (1 - nu) * (0.4 * r + 0.1), G * B ** 3 / (1 - nu) * (0.47 * r ** 2.4 + 0.034)]
    emb = [rX["kh"], rY["kh"], rY["kv"], rY["kr"], rX["kr"]]
    out["gazetas"] = dict(sup=sup, emb=emb)
    # factores de corrección de malla del modelo de grupo (por GDL) para h = 0.5 y 0.6
    out["corr"] = {h: (np.array(out[2.3]["Kinf"]) / np.array(out[2.3]["K"][out[2.3]["h"].index(h)])).tolist() for h in (0.5, 0.6)}
    return out
if __name__ == "__main__":
    R = resultados(); g = R["gazetas"]
    nom = ["UX", "UY", "UZ", "RX", "RY", "RZ"]
    for D in (0.0, 2.3):
        print("D =", D, "Kinf:", np.round(R[D]["Kinf"]), "p:", np.round(R[D]["p"], 2))
    print("Gazetas sup:", np.round(g["sup"]), " FE/Gaz:", np.round(np.array(R[0.0]["Kinf"][:5]) / g["sup"], 3))
    print("Gazetas emb:", np.round(g["emb"]), " FE/Gaz:", np.round(np.array(R[2.3]["Kinf"][:5]) / g["emb"], 3))
    print("FE emb/sup:", np.round(np.array(R[2.3]["Kinf"]) / np.array(R[0.0]["Kinf"]), 3), " Gaz emb/sup:", np.round(np.array(g["emb"]) / g["sup"], 3))
    print("corr h0.5:", np.round(R["corr"][0.5], 3), " h0.6:", np.round(R["corr"][0.6], 3))
    json.dump({str(k): v for k, v in R.items()}, open(os.path.join(AQ, "conv3d.json"), "w"), indent=1)
