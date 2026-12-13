"""Regenera las mallas 3D y corre FreeFEM con Df = 2.40 m (lee Df de zapatas_modulo2A.csv).
Uso: python3 ff24.py mallas | python3 ff24.py correr <grupo>"""
import os, sys, json, subprocess, time
AQ = os.path.dirname(os.path.abspath(__file__)); os.chdir(AQ); sys.path.insert(0, os.path.dirname(AQ))
import ise_continuo as C

def mallas():
    import malla3d as M, malla3d_aislada as MA, malla3d_relleno as MR
    print(M.malla(hz=0.5, hmax=7.0, margen=30.0, nombre="m3d/estrato_h050.msh")["nodos"], flush=True)
    print(MR.malla(0.5, nombre="m3d/rellenoZ_h050.msh", zona_relleno=True), flush=True)
    print(MR.malla(0.5, nombre="m3d/rellenoZ25_h050.msh", zona_relleno=True), flush=True)
    print(MR.malla(0.5, H=15.0, nombre="m3d/rellenoZ_H15_h050.msh", zona_relleno=True), flush=True)
    print(MR.malla(0.5, H=45.0, nombre="m3d/rellenoZ_H45_h050.msh", zona_relleno=True), flush=True)
    print(MR.malla(0.5, nombre="m3d/relleno_h050.msh"), flush=True)
    z1 = [z for z in M.zapatas() if z["id"] == "B1"][0]
    for h in (0.6, 0.5, 0.4, 0.3, 0.2, 0.14):
        print(MR.malla(h, margen=34, Z=[z1], nombre=f"m3d/rellenoZ_aislada_h{int(h*100):03d}.msh", zona_relleno=True), flush=True)
        print(MR.malla(h, margen=34, Z=[z1], nombre=f"m3d/relleno_aislada_h{int(h*100):03d}.msh"), flush=True)
    D = z1["Df"]
    for h in (0.60, 0.50, 0.40, 0.30, 0.20, 0.14, 0.10):
        print(MA.malla(D, h), flush=True)

def correr(malla, salida, rG=1.0, edp="estatico3d.edp", fz=None, timeout=3000):
    if os.path.exists(salida) and os.path.getsize(salida) > 0: print("ya:", salida); return
    info = json.load(open(malla.replace(".msh", ".json"))); Z = info["zap"]; P = C.props()
    labs = ", ".join(str(100 + k) for k in range(len(Z)))
    idp = (f'string archivo = "{malla}"; string salida = "{salida}";\n'
           f'real Ey = {P["E"]:.6f}, nu = {C.SUELO_C["nu"]}, Df = {info["Df"]};\nint nz = {len(Z)};\n'
           f'real[int] XC = [{", ".join(str(z["x"]) for z in Z)}];\nreal[int] YC = [{", ".join(str(z["y"]) for z in Z)}];\n'
           f'int[int] LZ = [{labs}];\nreal rG = {rG};\n')
    tag = os.path.basename(salida).replace(".txt", "")
    open(f"_r_{tag}.idp", "w").write(idp)
    src = open(edp).read().replace('include "_run3d.idp"', f'include "_r_{tag}.idp"')
    src = src.replace("on(LZ, u=0, v=0, w=0)", "on(" + labs + ", u=0, v=0, w=0)")
    if fz:
        src = src.replace("Ph0 fr = (region == 2) ? rG : 1.0;", f"Ph0 fz = {fz};\nPh0 fr = ((region == 2) ? rG : 1.0) * fz;")
    src = src.replace("plot(", "//plot(")
    open(f"_e_{tag}.edp", "w").write(src)
    t0 = time.time()
    r = subprocess.run(["FreeFem++-nw", "-v", "0", f"_e_{tag}.edp"], capture_output=True, text=True, timeout=timeout)
    ok = os.path.exists(salida)
    print(f"{'OK' if ok else 'FALLO'} {salida} {time.time()-t0:.0f}s", flush=True)
    if not ok: print(r.stdout[-800:], r.stderr[-800:])

ESTR = "(z > -0.3) ? (173./196.)^2 : ((z > -5.9) ? 1.0 : (479./196.)^2)"
GRUPOS = {
    "grupo": [("m3d/rellenoZ_h050.msh", "m3d/K3d_rellenoZ_h050.txt", 0.5, None),
              ("m3d/estrato_h050.msh", "m3d/K3d_h050.txt", 1.0, None),
              ("m3d/relleno_h050.msh", "m3d/K3d_relleno_h050.txt", 1.0, None),
              ("m3d/rellenoZ25_h050.msh", "m3d/K3d_rellenoZ25_h050.txt", 0.25, None),
              ("m3d/rellenoZ_H15_h050.msh", "m3d/K3d_rellenoZ_H15_h050.txt", 0.5, None),
              ("m3d/rellenoZ_H45_h050.msh", "m3d/K3d_rellenoZ_H45_h050.txt", 0.5, None),
              ("m3d/rellenoZ_h050.msh", "m3d/K3d_rellenoZ_estratos_h050.txt", 0.5, ESTR),
              ("m3d/rellenoZ_h050.msh", "m3d/K3d_rellenoZ_unif_h050.txt", 0.5, "1.0")],
    "aisladas": ([(f"m3d/rellenoZ_aislada_h{h:03d}.msh", f"m3d/K_rellenoZ_aislada_h{h:03d}.txt", 0.5, None) for h in (60, 50, 40, 30, 20, 14)]
                 + [(f"m3d/rellenoZ_aislada_h{h:03d}.msh", f"m3d/K_rellenoZ25_aislada_h{h:03d}.txt", 0.25, None) for h in (60, 50, 40, 30, 20, 14)]
                 + [(f"m3d/relleno_aislada_h{h:03d}.msh", f"m3d/K_relleno_aislada_h{h:03d}.txt", 1.0, None) for h in (60, 50, 40, 30, 20, 14)]),
}

if __name__ == "__main__":
    if sys.argv[1] == "mallas": mallas()
    elif sys.argv[1] == "correr":
        for m, s, rG, fz in GRUPOS[sys.argv[2]]: correr(m, s, rG, fz=fz)
    elif sys.argv[1] == "D":
        D = float(sys.argv[2]); tag = f"D{int(round(D*10)):02d}"
        for h in (60, 50, 40, 30, 20, 14, 10):
            correr(f"m3d/aislada_{tag}_h{h:03d}.msh", f"m3d/K_aislada_{tag}_h{h:03d}.txt", 1.0)
