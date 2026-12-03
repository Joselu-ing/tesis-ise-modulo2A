import numpy as np, ise_post as PO, json, sys
def resumen(c, n):
    r = PO.cargar(c, n)
    if r is None: return None
    u = r["u"] - (r["uff"][:, None] if c == "continuo" else 0.0); H = r["H"]
    uu = np.c_[np.zeros(len(u)), u]; dr = np.abs(np.diff(uu, axis=1) / np.diff(H)[None, :]).max(axis=0)
    out = dict(u=float(abs(u[:, -1]).max()), V=float(abs(r["V"]).max()), drift=[float(v) for v in dr], T=[float(v) for v in r["T"]])
    if c != "continuo":      # deriva de la estructura (sin traslación ni cabeceo rígido de la base), la que usa la tesis
        import ise_dinamico as D
        out["drift_est"] = [float(v) for v in D.derivas(r)[1]]
    return out
if __name__ == "__main__":
    out = {}
    for n in (2, 3):
        for c in ("empotrado", "resortes", "continuo", "ff3d_vacio_ffm", "ff3d_relleno50_ffm", "ff3d_relleno50_fim", "ff3d_relleno_ffm"):
            s = resumen(c, n)
            if s: out[f"{c}_{n}N"] = s; print(n, f"{c:20s} u={s['u']*100:5.1f} cm V={s['V']:4.0f} tf deriva={np.round(np.array(s['drift'])*100,2)} T={s['T'][0]:.3f}")
    json.dump(out, open("res_ise/ff_resumen_th.json", "w"), indent=1)
