"""Nombre de cada elemento (columna o viga) según los ejes del pabellón."""
import comun  # noqa: F401
LX = {0.0: "A", 4.2: "B", 8.4: "C", 12.6: "D", 16.8: "E", 21.0: "F", 23.0: "16"}
LY = {3.0: "1", 7.1: "2", 11.2: "3", 0.0: "0"}

def etiqueta(d, r):
    P = d["PUNTOS"]
    if r["tipo"] == "COL":
        x, y = P[r["punto"]]; lab = "16" if r["punto"] == "16" else f"{LX[round(x,1)]}-{LY[round(y,1)]}"
        return f"Columna {lab}", "base" if r["extremo"] == "i" else "cabeza"
    v = next(v for v in d["VIGAS"] if v[0] == r["nombre"] and v[3] == r["piso"])
    (x1, y1), (x2, y2) = P[v[1]], P[v[2]]
    if abs(y1 - y2) < 1e-6:
        a, b = sorted([x1, x2]); ext = LX[round(a,1)] if r["extremo"] == "i" else LX[round(b,1)]
        return f"Viga eje {LY[round(y1,1)]}, tramo {LX[round(a,1)]}–{LX[round(b,1)]}", f"apoyo {ext}"
    a, b = sorted([y1, y2]); ext = LY[round(a,1)] if r["extremo"] == "i" else LY[round(b,1)]
    return f"Viga eje {LX[round(x1,1)]}, tramo {LY[round(a,1)]}–{LY[round(b,1)]}", f"apoyo {ext}"
