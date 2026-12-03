import ise_dinamico as D, refuerzo as RF, numpy as np, json
D.DT = 0.005
acc = np.load("res_ise/sismo.npz")["sup_fe"]; r = RF.th("E123", 3, "ff3d", acc, 1.5)
json.dump(r, open("res_ise/refuerzo/thN_E123_ff3d_3N.json", "w")); print(r)
