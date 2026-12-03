"""Malla 3D con excavación RELLENADA: la zapata (Bx x By x 0.60) y el pedestal (0.60 x 0.60, hasta z = 0) forman un sólido
rígido embebido en suelo (relleno compactado con las propiedades del suelo natural, contacto pleno)."""
import gmsh, os, sys, json
AQ = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(AQ))
import ise_continuo as C
from malla3d import zapatas
from post_estatico3d import punto_de
BP = 0.60; HZ = 0.60; AE = 0.30     # AE: sobreancho de excavación a cada lado de la zapata
def cuerpos(Z):
    out = []
    for z in Z:
        p = punto_de(z); xp, yp = C.PUNTOS[p]
        out.append(dict(z, p=p, xp=xp, yp=yp))
    return out
def malla(hz=0.5, hmax=7.0, margen=30.0, H=30.0, nombre=None, Z=None, aislada=False, zona_relleno=False):
    Z = cuerpos(Z or zapatas()); Df = Z[0]["Df"]
    x0 = min(z["x"] - z["Bx"] / 2 for z in Z) - margen; x1 = max(z["x"] + z["Bx"] / 2 for z in Z) + margen
    y0 = min(z["y"] - z["By"] / 2 for z in Z) - margen; y1 = max(z["y"] + z["By"] / 2 for z in Z) + margen
    gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0); gmsh.model.add("r"); occ = gmsh.model.occ
    caja = occ.addBox(x0, y0, -H, x1 - x0, y1 - y0, H); tools = []
    for z in Z:
        a = occ.addBox(z["x"] - z["Bx"] / 2, z["y"] - z["By"] / 2, -Df, z["Bx"], z["By"], HZ)
        b = occ.addBox(z["xp"] - BP / 2, z["yp"] - BP / 2, -Df + HZ - 1e-3, BP, BP, Df - HZ + 1.0 + 1e-3)
        u, _ = occ.fuse([(3, a)], [(3, b)]); tools += u
    vol, _ = occ.cut([(3, caja)], tools, removeTool=not zona_relleno)
    rel_vols = []
    if zona_relleno:         # volumen del relleno: planta de la zapata, de -Df a la superficie, menos el sólido rígido
        pits = []
        for z, t in zip(Z, tools):
            pb = occ.addBox(z["x"] - z["Bx"] / 2 - AE, z["y"] - z["By"] / 2 - AE, -Df, z["Bx"] + 2 * AE, z["By"] + 2 * AE, Df)
            pc, _ = occ.cut([(3, pb)], [t], removeTool=True); pits += pc
        fr, mp = occ.fragment(vol, pits)
        occ.synchronize()
        vol = [v for v in fr if v[0] == 3]
        for (d, v) in vol:
            a, b, c, e, f, g_ = gmsh.model.getBoundingBox(3, v)
            if c > -Df - 1e-6 and g_ < 1e-6 and any(a > z["x"] - z["Bx"] / 2 - AE - 1e-6 and e < z["x"] + z["Bx"] / 2 + AE + 1e-6 and
                                                   b > z["y"] - z["By"] / 2 - AE - 1e-6 and f < z["y"] + z["By"] / 2 + AE + 1e-6 for z in Z):
                rel_vols.append(v)
    occ.synchronize()
    sup = gmsh.model.getBoundary(vol, combined=True, oriented=False); lab = {1: [], 2: [], 4: [], 3: []}; cuer = {}
    for (d, s) in sup:
        a, b, c, e, f, g_ = gmsh.model.getBoundingBox(2, s)
        if abs(c + H) < 1e-6 and abs(g_ + H) < 1e-6: lab[1].append(s); continue
        if abs(e - a) < 1e-6 and (abs(a - x0) < 1e-6 or abs(a - x1) < 1e-6): lab[2].append(s); continue
        if abs(f - b) < 1e-6 and (abs(b - y0) < 1e-6 or abs(b - y1) < 1e-6): lab[4].append(s); continue
        if abs(c) < 1e-6 and abs(g_) < 1e-6: lab[3].append(s); continue
        xc, yc = (a + e) / 2, (b + f) / 2
        k = min(range(len(Z)), key=lambda i: min((Z[i]["x"] - xc) ** 2 + (Z[i]["y"] - yc) ** 2, (Z[i]["xp"] - xc) ** 2 + (Z[i]["yp"] - yc) ** 2))
        cuer.setdefault(k, []).append(s)
    assert len(cuer) == len(Z)
    gmsh.model.addPhysicalGroup(3, [v[1] for v in vol if v[1] not in rel_vols], 1)
    if rel_vols: gmsh.model.addPhysicalGroup(3, rel_vols, 2)
    for k, v in lab.items():
        if v: gmsh.model.addPhysicalGroup(2, v, k)
    for k, v in cuer.items(): gmsh.model.addPhysicalGroup(2, v, 100 + k)
    todas = [s for v in cuer.values() for s in v]
    f1 = gmsh.model.mesh.field.add("Distance"); gmsh.model.mesh.field.setNumbers(f1, "SurfacesList", todas)
    gmsh.model.mesh.field.setNumber(f1, "Sampling", 30)
    f2 = gmsh.model.mesh.field.add("MathEval"); gmsh.model.mesh.field.setString(f2, "F", f"Min({hz} + 0.22*F{f1}, {hmax})")
    gmsh.model.mesh.field.setAsBackgroundMesh(f2)
    for o in ("Mesh.MeshSizeExtendFromBoundary", "Mesh.MeshSizeFromPoints", "Mesh.MeshSizeFromCurvature"): gmsh.option.setNumber(o, 0)
    gmsh.option.setNumber("Mesh.Algorithm3D", 10); gmsh.option.setNumber("Mesh.Optimize", 1)
    gmsh.model.mesh.generate(3); gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
    nombre = nombre or f"m3d/relleno_h{int(hz*100):03d}.msh"; gmsh.write(os.path.join(AQ, nombre))
    nn = len(gmsh.model.mesh.getNodes()[0]); _, et, _ = gmsh.model.mesh.getElements(3); gmsh.finalize()
    # referencia de los modos rígidos: base de la columna (xp, yp, 0)
    zref = [dict(z, x=z["xp"], y=z["yp"], Df=0.0, xf=z["x"], yf=z["y"]) for z in Z]
    info = dict(x0=x0, x1=x1, y0=y0, y1=y1, H=H, Df=0.0, hz=hz, nodos=nn, tets=len(et[0]), zap=zref, relleno=True,
                zona_relleno=bool(rel_vols), n_vol_relleno=len(rel_vols))
    json.dump(info, open(os.path.join(AQ, nombre.replace(".msh", ".json")), "w"), indent=1)
    return nombre, nn, len(et[0])
if __name__ == "__main__" and len(sys.argv) > 1 and sys.argv[1] == "zona":
    print(malla(0.5, nombre="m3d/rellenoZ_h050.msh", zona_relleno=True))
    z1 = [z for z in zapatas() if z["id"] == "B1"][0]
    for h in (0.6, 0.5, 0.4, 0.3, 0.2, 0.14):
        print(malla(h, margen=34, Z=[z1], nombre=f"m3d/rellenoZ_aislada_h{int(h*100):03d}.msh", zona_relleno=True))
elif __name__ == "__main__":
    for h in (0.6, 0.5): print(malla(h))
    z1 = [z for z in zapatas() if z["id"] == "B1"][0]
    for h in (0.6, 0.5, 0.4, 0.3, 0.2, 0.14):
        print(malla(h, margen=34, Z=[z1], nombre=f"m3d/relleno_aislada_h{int(h*100):03d}.msh"))
