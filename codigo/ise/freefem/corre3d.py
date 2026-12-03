import subprocess, os, sys, json
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import ise_continuo as C
AQ = os.path.dirname(os.path.abspath(__file__))
def correr(malla, salida, timeout=5000, rG=1.0):
    info = json.load(open(os.path.join(AQ, malla.replace(".msh", ".json")))); Z = info["zap"]; P = C.props()
    labs = ", ".join(str(100 + k) for k in range(len(Z)))
    idp = (f'string archivo = "{malla}"; string salida = "{salida}";\n'
           f'real Ey = {P["E"]:.6f}, nu = {C.SUELO_C["nu"]}, Df = {info["Df"]};\nint nz = {len(Z)};\n'
           f'real[int] XC = [{", ".join(str(z["x"]) for z in Z)}];\nreal[int] YC = [{", ".join(str(z["y"]) for z in Z)}];\n'
           f'int[int] LZ = [{labs}];\nreal rG = {rG};\n')
    open(os.path.join(AQ, "_run3d.idp"), "w").write(idp)
    src = open(os.path.join(AQ, "estatico3d.edp")).read().replace("on(LZ, u=0, v=0, w=0)", "on(" + labs + ", u=0, v=0, w=0)")
    open(os.path.join(AQ, "_est3d.edp"), "w").write(src)
    r = subprocess.run(["FreeFem++", "-nw", "-v", "0", "_est3d.edp"], cwd=AQ, capture_output=True, text=True, timeout=timeout)
    print(r.stdout[-2000:], r.stderr[-2000:])
if __name__ == "__main__":
    correr(sys.argv[1], sys.argv[2], rG=float(sys.argv[3]) if len(sys.argv) > 3 else 1.0)
