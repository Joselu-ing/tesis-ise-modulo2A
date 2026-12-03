"""Genera el archivo de parámetros/geometría 2D (deformación plana) para FreeFEM a partir del modelo OpenSees."""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import ise_continuo as C

def geometria(dir_p="Y", ancho=75.0, h_zap=0.10, h_lejos=4.0, s=C.SUELO_C):
    P = C.props(s); filas = C.filas_zapatas(dir_p)
    smin = min(f["s"] - f["Bmax"] / 2 for f in filas) - 1.0
    smax = max(f["s"] + f["Bmax"] / 2 for f in filas) + 1.0
    xs_os, _ = C.malla(filas, s)                       # mismo dominio que la malla de OpenSees
    xL, xR, H, Df = float(xs_os[0]), float(xs_os[-1]), s["H"], s["Df"]
    # polilínea antihoraria: base, lado derecho, superficie con excavaciones (de derecha a izquierda), lado izquierdo
    pts = []          # (x, y, etiqueta del tramo que sale de este punto, n puntos)
    def seg(x0, y0, x1, y1, lab, h0, h1=None):
        L = math.hypot(x1 - x0, y1 - y0); h = min(h0, h1 or h0) if h1 else h0
        pts.append((x0, y0, lab, max(2, int(math.ceil(L / h)))))
    nlat = int(math.ceil(H / 1.0))
    pts.append((xL, -H, 1, int(math.ceil((xR - xL) / h_lejos))))
    pts.append((xR, -H, 2, nlat))
    x = xR
    for k, f in sorted(enumerate(filas), key=lambda kf: -kf[1]["s"]):
        a, b = f["s"] + f["B"] / 2, f["s"] - f["B"] / 2
        L = x - a; pts.append((x, 0.0, 3, max(2, int(math.ceil(L / (h_lejos if L > 20 else 0.5))))))
        pts.append((a, 0.0, 20 + k, int(math.ceil(Df / 0.2))))
        pts.append((a, -Df, 10 + k, int(math.ceil(f["B"] / h_zap))))
        pts.append((b, -Df, 20 + k, int(math.ceil(Df / 0.2))))
        x = b
    pts.append((x, 0.0, 3, int(math.ceil((x - xL) / h_lejos))))
    pts.append((xL, 0.0, 4, nlat))
    return dict(P=P, s=s, filas=filas, xL=xL, xR=xR, pts=pts)

def escribir_idp(G, ruta, extra=None):
    P, s, pts, filas = G["P"], G["s"], G["pts"], G["filas"]
    L = []
    L.append(f"real Ey = {P['E']:.6f}, nu = {s['nu']}, rho = {P['rho']:.6f};")
    L.append(f"real Vs = {P['Vs']:.6f}, Vp = {P['Vp']:.6f}, xi = {s['xi']};")
    L.append(f"real rhor = {P['rho_r']:.6f}, Vsr = {s['Vs_r']}, Vpr = {P['Vp_r']:.6f};")
    L.append(f"real H = {s['H']}, Df = {s['Df']}, xL = {G['xL']:.6f}, xR = {G['xR']:.6f};")
    L.append(f"int nf = {len(filas)};")
    L.append("real[int] sF = [" + ", ".join(f"{f['s']:.6f}" for f in filas) + "];")
    L.append("real[int] BF = [" + ", ".join(f"{f['B']:.6f}" for f in filas) + "];")
    n = len(pts); L.append(f"int ns = {n};")
    L.append("real[int] PX = [" + ", ".join(f"{p[0]:.6f}" for p in pts) + "];")
    L.append("real[int] PY = [" + ", ".join(f"{p[1]:.6f}" for p in pts) + "];")
    L.append("int[int] LB = [" + ", ".join(str(p[2]) for p in pts) + "];")
    L.append("int[int] NN = [" + ", ".join(str(p[3]) for p in pts) + "];")
    for k, v in (extra or {}).items(): L.append(f"{v[0]} {k} = {v[1]};")
    open(ruta, "w").write("\n".join(L) + "\n")

if __name__ == "__main__":
    G = geometria(); escribir_idp(G, "param2d.idp"); print(open("param2d.idp").read())
