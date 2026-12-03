import warnings, time, sys; warnings.filterwarnings("ignore")
import edificio2d as E, numpy as np, pushover2d as P2, rotulas_etabs as RE
n, d, b = int(sys.argv[1]), sys.argv[2], sys.argv[3]
t0=time.time(); I = E.modelo(n, d, b, tipo="rotulas"); E.modal(I); print("errN", round(I["err_axial"],3), "T", np.round(I["T"],3), round(time.time()-t0), flush=True)
c = E.pushover(I, du=0.002); iu, causa = E.estado_ultimo(I); bl = P2.bilineal(c, iu=iu)
print("pasos", len(c), "Vmax %.1f Ke %.0f Vy %.1f du %.3f mu %.2f" % (bl["Vmax"], bl["Ke"], bl["Vy"], bl["du"], bl["mu"]), causa, round(time.time()-t0))
from collections import Counter
des, cur, thp = RE.estados_etabs(I, I["rot"][iu]); print(Counter(des), Counter(cur))
