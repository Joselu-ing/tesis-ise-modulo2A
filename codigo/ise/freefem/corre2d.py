import subprocess, os, sys
AQ = os.path.dirname(os.path.abspath(__file__))
def correr(lat, fr, fcampo, pref, timeout=3000):
    src = open(os.path.join(AQ, "dinamico2d.edp")).read()
    if lat == 0: src = src.replace("/*PERIODICO*/", ", periodic=[[2, y], [4, y]]")
    src = src.replace('include "run2d.idp"', f'include "_run_{pref}.idp"')
    ed = os.path.join(AQ, f"_din_{pref}.edp"); open(ed, "w").write(src)
    fmt = lambda v: "[" + ", ".join(f"{x:.6f}" for x in v) + "]"
    open(os.path.join(AQ, f"_run_{pref}.idp"), "w").write(
        f'int lat = {lat}; int nfr = {len(fr)}; real[int] fr = {fmt(fr)}; int nfc = {len(fcampo)}; '
        f'real[int] fcampo = {fmt(fcampo) if fcampo else "[0.0]"}; string pref = "{pref}";\n')
    r = subprocess.run(["FreeFem++", "-nw", "-v", "0", ed], cwd=AQ, capture_output=True, text=True, timeout=timeout)
    print(r.stdout[-1500:], r.stderr[-1500:])
if __name__ == "__main__":
    import numpy as np
    fr = list(np.r_[0.1, np.arange(0.25, 10.01, 0.25)])
    lat = int(sys.argv[1]); fr = fr if len(sys.argv) < 3 else [float(v) for v in sys.argv[2].split(",")]
    correr(lat, fr, [1.5, 2.0, 5.0] if lat == 0 else [], ("din_per" if lat == 0 else "din_lys") + ("" if len(sys.argv) < 3 else "_t"))
