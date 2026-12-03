"""Rigidez 3D (FreeFEM) de las 16 zapatas: individuales, de grupo y comparación con Gazetas (ASCE 41 / Pais-Kausel)."""
import numpy as np, json, os, sys
AQ = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(AQ))
import ise_continuo as C, pushover2d as P2
GDL = ["UX", "UY", "UZ", "RX", "RY", "RZ"]
def leer(malla="m3d/estrato_h050"):
    info = json.load(open(os.path.join(AQ, malla + ".json")))
    K = np.loadtxt(os.path.join(AQ, malla.replace("estrato", "K3d") + ".txt")); K = 0.5 * (K + K.T)
    return info, K
def punto_de(z):
    return min(C.PUNTOS, key=lambda p: (C.PUNTOS[p][0] - z["x"]) ** 2 + (C.PUNTOS[p][1] - z["y"]) ** 2)
def analizar(info, K):
    Z = info["zap"]; n = len(Z); F = np.linalg.inv(K)
    ind = np.array([[1 / F[6 * k + c, 6 * k + c] for c in range(6)] for k in range(n)])
    # aisladas (sin vecinas en el modelo): rigidez diagonal con las demás zapatas FIJAS = cota superior; con las demás libres = ind
    diag = np.array([[K[6 * k + c, 6 * k + c] for c in range(6)] for k in range(n)])
    # resortes efectivos de grupo para los pórticos en Y
    def resp(carga):
        return F @ carga
    e = np.zeros(6 * n); e[1::6] = 1.0; d = resp(e); kh_g = 1 / d[1::6]
    e = np.zeros(6 * n); e[3::6] = 1.0; d = resp(e); kr_g = 1 / d[3::6]
    e = np.zeros(6 * n); e[2::6] = 1.0; d = resp(e); kv_unif = 1 / d[2::6]
    # vuelco: en cada pórtico (eje en x) cargas verticales proporcionales a (y - y_medio)
    p = np.zeros(n); ejes = {}
    for k, z in enumerate(Z): ejes.setdefault(round(z["x"] / 1.0) if abs(z["x"] - 0.4) > 1 else 0, []).append(k)
    # agrupar por eje de columnas (A..G): x de la columna
    ejes = {}
    for k, z in enumerate(Z):
        px = C.PUNTOS[punto_de(z)][0]; ejes.setdefault(px, []).append(k)
    for ks in ejes.values():
        ym = np.mean([Z[k]["y"] for k in ks])
        for k in ks: p[k] = Z[k]["y"] - ym
    e = np.zeros(6 * n); e[2::6] = p; d = resp(e)
    kv_g = np.where(np.abs(p) > 1.0, p / np.where(np.abs(d[2::6]) > 0, d[2::6], 1e-30), ind[:, 2])
    gaz = []
    for z in Z:
        rY = P2.resortes_zapata(z["Bx"], z["By"], "Y"); rX = P2.resortes_zapata(z["Bx"], z["By"], "X")
        gaz.append([rX["kh"], rY["kh"], rY["kv"], rY["kr"], rX["kr"]])
    gaz = np.array(gaz)
    return dict(ind=ind, diag=diag, kh_g=kh_g, kr_g=kr_g, kv_g=kv_g, kv_unif=kv_unif, p_vuelco=p, gaz=gaz,
                puntos=[punto_de(z) for z in Z])
if __name__ == "__main__":
    for m in sys.argv[1:] or ["m3d/estrato_h060"]:
        info, K = leer(m); A = analizar(info, K)
        print(m, info["nodos"], info["tets"])
        print(" id   p   | ind UY  UZ  RX  | Gaz UY UZ RX | grupo kh kv kr")
        for k, z in enumerate(info["zap"]):
            print(f"{z['id']:3s} {A['puntos'][k]:>3s} | {A['ind'][k,1]:7.0f} {A['ind'][k,2]:7.0f} {A['ind'][k,3]:7.0f} | "
                  f"{A['gaz'][k,1]:7.0f} {A['gaz'][k,2]:7.0f} {A['gaz'][k,3]:7.0f} | {A['kh_g'][k]:7.0f} {A['kv_g'][k]:7.0f} {A['kr_g'][k]:7.0f}")
        r = lambda a, b: np.mean(a / b)
        print("ratio ind/Gaz UY UZ RX:", r(A['ind'][:,1], A['gaz'][:,1]), r(A['ind'][:,2], A['gaz'][:,2]), r(A['ind'][:,3], A['gaz'][:,3]))
        print("ratio grupo/Gaz kh kv kr:", r(A['kh_g'], A['gaz'][:,1]), r(A['kv_g'], A['gaz'][:,2]), r(A['kr_g'], A['gaz'][:,3]))

def corregido(malla, h):
    """K de grupo corregido por malla: K_c = S K S, S = diag(sqrt(K_inf/K_h)) de la zapata aislada (conv3d.json)."""
    info, K = leer(malla)
    c = np.array(json.load(open(os.path.join(AQ, "conv3d.json")))["corr"][str(h)])
    s = np.sqrt(np.tile(c, len(info["zap"])))
    return info, K * np.outer(s, s)

def resortes_acoplados(info, K, prof_ref):
    """Resortes efectivos de grupo para los pórticos en Y con acoplamiento horizontal-giro exacto:
    K_eff,i (2x2 en UY, RX) = inv(sum_j F[i, j]) (todas las zapatas con el mismo V y M) -> resorte diagonal en el
    punto a profundidad d = prof_ref + k_hr/k_h bajo la base de la columna, con k_r* = k_r - k_h (k_hr/k_h)^2.
    Vertical: patrón de vuelco por pórtico (como analizar)."""
    Z = info["zap"]; n = len(Z); F = np.linalg.inv(K); A = analizar(info, K); out = []
    for i in range(n):
        Fe = np.zeros((2, 2))
        for a, ia in enumerate((1, 3)):
            for b, ib in enumerate((1, 3)):
                Fe[a, b] = sum(F[6 * i + ia, 6 * j + ib] for j in range(n))
        Ke = np.linalg.inv(Fe); kh, khr, kr = Ke[0, 0], 0.5 * (Ke[0, 1] + Ke[1, 0]), Ke[1, 1]
        dd = khr / kh
        out.append(dict(p=A["puntos"][i], id=Z[i]["id"], kh=kh, kv=A["kv_g"][i], kr=kr - kh * dd ** 2, d=prof_ref + dd,
                        kr_ref=kr, khr=khr))
    return out

def corregido_gen(malla, serie, h, n_zap):
    """Corrección de malla general (6 GDL + acoplamientos UY-RX y UX-RY) con la serie aislada `serie`."""
    import conv3d as CV
    hs = [0.60, 0.50, 0.40, 0.30, 0.20, 0.14]
    Ks = [np.loadtxt(os.path.join(AQ, f"m3d/K_{serie}_h{int(x*100):03d}.txt")) for x in hs]
    c = np.array([CV.richardson(hs, [Kk[j, j] for Kk in Ks])[0] for j in range(6)]) / np.diag(Ks[hs.index(h)])
    info = json.load(open(os.path.join(AQ, malla + ".json")))
    K = np.loadtxt(os.path.join(AQ, malla.replace("m3d/", "m3d/K3d_") + ".txt")); K = 0.5 * (K + K.T)
    s = np.sqrt(np.tile(c, n_zap)); return info, K * np.outer(s, s), c
