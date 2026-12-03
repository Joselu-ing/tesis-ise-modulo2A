"""Malla 3D (gmsh/OCC) del estrato con las 16 excavaciones de zapata (fondo a Df = 2.30 m, sin contacto lateral)."""
import gmsh, csv, os, sys, json
AQ = os.path.dirname(os.path.abspath(__file__))
def zapatas():
    out = []
    for r in csv.DictReader(open(os.path.join(os.path.dirname(AQ), "zapatas_modulo2A.csv"))):
        out.append(dict(tipo=r["Tipo"], id=r["Ubicacion"], Bx=float(r["Bx (m)"]), By=float(r["By (m)"]),
                        x=float(r["Xc (m)"]), y=float(r["Yc (m)"]), Df=float(r["Df (m)"])))
    return out
def malla(hz=0.30, hmax=6.0, margen=40.0, H=30.0, nombre="m3d/estrato.msh", orden=1):
    Z = zapatas(); Df = Z[0]["Df"]
    x0 = min(z["x"] - z["Bx"] / 2 for z in Z) - margen; x1 = max(z["x"] + z["Bx"] / 2 for z in Z) + margen
    y0 = min(z["y"] - z["By"] / 2 for z in Z) - margen; y1 = max(z["y"] + z["By"] / 2 for z in Z) + margen
    gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0); gmsh.model.add("estrato")
    occ = gmsh.model.occ
    caja = occ.addBox(x0, y0, -H, x1 - x0, y1 - y0, H)
    hoyos = [occ.addBox(z["x"] - z["Bx"] / 2, z["y"] - z["By"] / 2, -Df, z["Bx"], z["By"], Df + 1.0) for z in Z]
    vol, _ = occ.cut([(3, caja)], [(3, h) for h in hoyos]); occ.synchronize()
    v = vol[0][1]
    sup = gmsh.model.getBoundary(vol, oriented=False)
    eti = {"base": [], "ladox": [], "ladoy": [], "libre": [], "paredes": []}; fondo = {}
    for (d, s) in sup:
        xmn, ymn, zmn, xmx, ymx, zmx = gmsh.model.getBoundingBox(2, s)
        if abs(zmx + H) < 1e-6 and abs(zmn + H) < 1e-6: eti["base"].append(s)
        elif abs(xmx - xmn) < 1e-6 and (abs(xmn - x0) < 1e-6 or abs(xmn - x1) < 1e-6): eti["ladox"].append(s)
        elif abs(ymx - ymn) < 1e-6 and (abs(ymn - y0) < 1e-6 or abs(ymn - y1) < 1e-6): eti["ladoy"].append(s)
        elif abs(zmx) < 1e-6 and abs(zmn) < 1e-6: eti["libre"].append(s)
        elif abs(zmx + Df) < 1e-6 and abs(zmn + Df) < 1e-6:
            xc, yc = (xmn + xmx) / 2, (ymn + ymx) / 2
            k = min(range(len(Z)), key=lambda i: (Z[i]["x"] - xc) ** 2 + (Z[i]["y"] - yc) ** 2); fondo[k] = s
        else: eti["paredes"].append(s)
    assert len(fondo) == len(Z), fondo
    gmsh.model.addPhysicalGroup(3, [v], 1)
    for nom, lab in (("base", 1), ("ladox", 2), ("ladoy", 4), ("libre", 3), ("paredes", 200)):
        gmsh.model.addPhysicalGroup(2, eti[nom], lab)
    for k, s in fondo.items(): gmsh.model.addPhysicalGroup(2, [s], 100 + k)
    # campo de tamaño: distancia a fondos y paredes de las excavaciones
    f1 = gmsh.model.mesh.field.add("Distance")
    gmsh.model.mesh.field.setNumbers(f1, "SurfacesList", list(fondo.values()) + eti["paredes"])
    gmsh.model.mesh.field.setNumber(f1, "Sampling", 30)
    f2 = gmsh.model.mesh.field.add("MathEval")
    gmsh.model.mesh.field.setString(f2, "F", f"Min({hz} + 0.22*F{f1}, {hmax})")
    gmsh.model.mesh.field.setAsBackgroundMesh(f2)
    for o in ("Mesh.MeshSizeExtendFromBoundary", "Mesh.MeshSizeFromPoints", "Mesh.MeshSizeFromCurvature"):
        gmsh.option.setNumber(o, 0)
    gmsh.option.setNumber("Mesh.Algorithm3D", 10); gmsh.option.setNumber("Mesh.Optimize", 1)
    gmsh.model.mesh.generate(3)
    gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
    gmsh.write(os.path.join(AQ, nombre))
    nn = len(gmsh.model.mesh.getNodes()[0]); _, et, _ = gmsh.model.mesh.getElements(3)
    gmsh.finalize()
    info = dict(x0=x0, x1=x1, y0=y0, y1=y1, H=H, Df=Df, hz=hz, hmax=hmax, nodos=nn, tets=len(et[0]), zap=Z)
    json.dump(info, open(os.path.join(AQ, nombre.replace(".msh", ".json")), "w"), indent=1)
    return info
if __name__ == "__main__":
    hz = float(sys.argv[1]) if len(sys.argv) > 1 else 0.30
    i = malla(hz=hz, nombre=f"m3d/estrato_h{int(hz*100):03d}.msh"); print({k: i[k] for k in ("nodos", "tets", "x0", "x1", "y0", "y1")})
