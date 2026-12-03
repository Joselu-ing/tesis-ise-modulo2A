"""Zapata aislada Z-1 (1.9 x 1.6 m) para validar FreeFEM 3D: superficial (D = 0) y en excavación (D = 2.3 m)."""
import gmsh, os, sys, json
AQ = os.path.dirname(os.path.abspath(__file__))
def malla(D, hz=0.2, hmax=6.0, Bx=1.9, By=1.6, margen=35.0, H=30.0, nombre=None):
    gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0); gmsh.model.add("a"); occ = gmsh.model.occ
    caja = occ.addBox(-margen, -margen, -H, 2 * margen, 2 * margen, H)
    if D > 0:
        h = occ.addBox(-Bx / 2, -By / 2, -D, Bx, By, D + 1); vol, _ = occ.cut([(3, caja)], [(3, h)])
    else:
        r = occ.addRectangle(-Bx / 2, -By / 2, 0, Bx, By); vol, _ = occ.fragment([(3, caja)], [(2, r)])
        vol = [v for v in vol if v[0] == 3]
    occ.synchronize()
    sup = gmsh.model.getBoundary(vol, oriented=False); lab = {1: [], 2: [], 4: [], 3: [], 100: [], 200: []}
    for (d, s) in sup:
        a, b, c, e, f, g = gmsh.model.getBoundingBox(2, s)
        if abs(c + H) < 1e-6 and abs(g + H) < 1e-6: lab[1].append(s)
        elif abs(e - a) < 1e-6 and abs(abs(a) - margen) < 1e-6: lab[2].append(s)
        elif abs(f - b) < 1e-6 and abs(abs(b) - margen) < 1e-6: lab[4].append(s)
        elif abs(c + D) < 1e-6 and abs(g + D) < 1e-6 and e - a < Bx + 1e-6 and f - b < By + 1e-6: lab[100].append(s)
        elif abs(c) < 1e-6 and abs(g) < 1e-6: lab[3].append(s)
        else: lab[200].append(s)
    gmsh.model.addPhysicalGroup(3, [v[1] for v in vol], 1)
    for k, v in lab.items():
        if v: gmsh.model.addPhysicalGroup(2, v, k)
    f1 = gmsh.model.mesh.field.add("Distance"); gmsh.model.mesh.field.setNumbers(f1, "SurfacesList", lab[100] + lab[200])
    f2 = gmsh.model.mesh.field.add("MathEval"); gmsh.model.mesh.field.setString(f2, "F", f"Min({hz} + 0.25*F{f1}, {hmax})")
    gmsh.model.mesh.field.setAsBackgroundMesh(f2)
    for o in ("Mesh.MeshSizeExtendFromBoundary", "Mesh.MeshSizeFromPoints", "Mesh.MeshSizeFromCurvature"): gmsh.option.setNumber(o, 0)
    gmsh.option.setNumber("Mesh.Algorithm3D", 10); gmsh.model.mesh.generate(3); gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
    nombre = nombre or f"m3d/aislada_D{int(D*10):02d}_h{int(hz*100):03d}.msh"; gmsh.write(os.path.join(AQ, nombre))
    nn = len(gmsh.model.mesh.getNodes()[0]); gmsh.finalize()
    info = dict(Df=D, nodos=nn, zap=[dict(id="Z1", tipo="Z-1", Bx=Bx, By=By, x=0.0, y=0.0, Df=D)])
    json.dump(info, open(os.path.join(AQ, nombre.replace(".msh", ".json")), "w")); return nombre, nn
if __name__ == "__main__":
    for D in (0.0, 2.3):
        for hz in (0.30, 0.20, 0.14): print(malla(D, hz))
