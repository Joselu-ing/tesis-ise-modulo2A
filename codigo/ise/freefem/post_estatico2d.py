import numpy as np, json, os
AQ = os.path.dirname(os.path.abspath(__file__))
def leer(ruta=os.path.join(AQ, "estatico2d_conv.txt")):
    filas = []
    for l in open(ruta):
        v = l.split(); it, nv, nd = int(v[0]), int(v[1]), int(v[2]); K = np.array(v[3:], float).reshape(9, 9)
        filas.append((it, nv, nd, 0.5 * (K + K.T)))
    return filas
def derivadas(K):
    F = np.linalg.inv(K); out = []
    for c, nom in ((1, "kv"), (0, "kh"), (2, "kr")):
        ind = [1.0 / F[3 * k + c, 3 * k + c] for k in range(3)]
        e = np.zeros(9); e[c::3] = 1.0; d = F @ e
        gr = [1.0 / d[3 * k + c] for k in range(3)]
        out.append((nom, ind, gr))
    return {nom: dict(ind=ind, gr=gr) for nom, ind, gr in out}
if __name__ == "__main__":
    cal = json.load(open(os.path.join(os.path.dirname(AQ), "ise_calibracion_Y.json"))); t = cal["t_eq"]
    for it, nv, nd, K in leer():
        D = derivadas(K); print(it, nd, {k: [round(x) for x in v["ind"]] for k, v in D.items()})
    print("OpenSees ind:", {k: [round(f[k + '_fe'] / t) for f in cal["filas"]] for k in ("kv", "kh", "kr")})
    print("FreeFEM gr :", {k: [round(x) for x in v["gr"]] for k, v in D.items()})
    print("OpenSees gr:", {k: [round(f[k + '_gr'] / t) for f in cal["filas"]] for k in ("kv", "kh", "kr")})
    np.set_printoptions(precision=0, suppress=True, linewidth=200); print(leer()[-1][3])
