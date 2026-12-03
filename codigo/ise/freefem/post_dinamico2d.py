"""Impedancias dinámicas y cinemática de FreeFEM 2D: lectura y magnitudes derivadas."""
import numpy as np, os, sys, json
AQ = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(AQ))
def leer(pref):
    D = np.loadtxt(os.path.join(AQ, f"{pref}_frec.txt"))
    f = D[:, 0]; uff = D[:, 1] + 1j * D[:, 2]; wff = D[:, 3] + 1j * D[:, 4]
    K = (D[:, 5:5 + 162:2] + 1j * D[:, 6:6 + 162:2]).reshape(-1, 9, 9)
    R = D[:, 167::2] + 1j * D[:, 168::2]
    return dict(f=f, uff=uff, wff=wff, K=K, R=R)
def rigideces(d):
    """k~ individual (fila sola, las demás libres) y de grupo (todas cargadas igual) para v, h, r."""
    out = {n: dict(ind=[], gr=[]) for n in ("kv", "kh", "kr")}
    for K in d["K"]:
        F = np.linalg.inv(0.5 * (K + K.T))
        for c, n in ((1, "kv"), (0, "kh"), (2, "kr")):
            out[n]["ind"].append([1 / F[3 * k + c, 3 * k + c] for k in range(3)])
            e = np.zeros(9); e[c::3] = 1; dd = F @ e
            out[n]["gr"].append([1 / dd[3 * k + c] for k in range(3)])
    for n in out:
        for t in out[n]: out[n][t] = np.array(out[n][t])
    return out
def cinematica(d):
    """Movimiento de las zapatas sin masa: d = -K^-1 R (u, w, theta por fila)."""
    return np.array([-np.linalg.solve(0.5 * (K + K.T), R) for K, R in zip(d["K"], d["R"])])
if __name__ == "__main__":
    import ise_teoria as T
    for p in ("din_per", "din_lys"):
        d = leer(p); r = rigideces(d)
        print(p, len(d["f"]))
        for i in range(0, len(d["f"]), 6):
            print(f"{d['f'][i]:5.2f}", "kv1 %.0f%+.0fi" % (r["kv"]["ind"][i, 0].real, r["kv"]["ind"][i, 0].imag),
                  "kh1 %.0f%+.0fi" % (r["kh"]["ind"][i, 0].real, r["kh"]["ind"][i, 0].imag),
                  "kr1 %.0f%+.0fi" % (r["kr"]["ind"][i, 0].real, r["kr"]["ind"][i, 0].imag))
        if p == "din_per":
            c = cinematica(d); tf = T.tf_analitica(d["f"])
            for i in range(0, len(d["f"]), 4):
                print(f"{d['f'][i]:5.2f} |uff|={abs(d['uff'][i]):.3f} analit={tf[i]:.3f} |u1/uff|={abs(c[i,0]/d['uff'][i]):.3f} |u3/uff|={abs(c[i,6]/d['uff'][i]):.3f} th1*B/u={abs(c[i,2]*1.643/d['uff'][i]):.3f}")
