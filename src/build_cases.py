"""Build 2D (one-cell-thick) OpenFOAM cases from designs_ABC.json.
Planar channels: channel width = diameter from the layout script. Flow per unit depth is set so that
the mean terminal velocity is ~1 m/s (Re_w ~ 1.7e4, fully turbulent -> kOmegaSST + wall functions)."""
import json, os, re, subprocess, sys, shutil
import numpy as np
from shapely.geometry import LineString, box
from shapely.ops import unary_union
import gmsh

NU, RHO = 4.75e-7, 983.0        # water ~60 C
VT = 1.0                         # target mean terminal velocity, m/s
ENV = "export FOAM_ETC=/usr/share/openfoam/etc; export WM_PROJECT_DIR=/usr/share/openfoam;"


def polygon(design, widths=None, jsonfile="data/designs_ABC.json"):
    D = json.load(open(jsonfile))[design]
    parts = []
    for i, s in enumerate(D["segments"]):
        a, b = D["nodes"][s["a"]], D["nodes"][s["b"]]
        w = (widths[i] if widths else s["d"]) * 1e-3
        parts.append(LineString([(a[0] * 1e-3, a[1] * 1e-3), (b[0] * 1e-3, b[1] * 1e-3)])
                     .buffer(w / 2, cap_style=1, quad_segs=8))
    g = unary_union(parts).intersection(box(0, 0, 1.0, 0.5)).simplify(2e-4, preserve_topology=True)
    assert g.geom_type == "Polygon", g.geom_type
    return g, D


def mesh(poly, h, out, dz=1e-3):
    gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("m"); geo = gmsh.model.geo

    def loop(coords):
        c = list(coords)[:-1]
        pts = [geo.addPoint(x, y, 0, h) for x, y in c]
        return geo.addCurveLoop([geo.addLine(pts[i], pts[(i + 1) % len(pts)]) for i in range(len(pts))])
    loops = [loop(poly.exterior.coords)] + [loop(r.coords) for r in poly.interiors]
    s = geo.addPlaneSurface(loops)
    ex = geo.extrude([(2, s)], 0, 0, dz, [1], [], recombine=True)
    geo.synchronize()
    vol = [t for d, t in ex if d == 3][0]
    grp = {"inlet": [], "outlet": [], "walls": [], "frontAndBack": []}
    for d, t in gmsh.model.getEntities(2):
        x0, y0, z0, x1, y1, z1 = gmsh.model.getBoundingBox(d, t)
        if abs(z1 - z0) < 1e-6: grp["frontAndBack"].append(t)
        elif x1 < 1e-4: grp["inlet"].append(t)
        elif x0 > 1 - 1e-4: grp["outlet"].append(t)
        else: grp["walls"].append(t)
    for k, v in grp.items(): gmsh.model.addPhysicalGroup(2, v, name=k)
    gmsh.model.addPhysicalGroup(3, [vol], name="fluid")
    gmsh.option.setNumber("Mesh.MshFileVersion", 2.2)
    gmsh.option.setNumber("Mesh.Algorithm", 6)
    gmsh.model.mesh.generate(3)
    n = len(gmsh.model.mesh.getElementsByType(6)[0])
    gmsh.write(out); gmsh.finalize()
    return n


HDR = "FoamFile { version 2.0; format ascii; class %s; object %s; }\n"


def w(path, cls, obj, body):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    open(path, "w").write(HDR % (cls, obj) + body)


def make_case(case, design, h, widths=None, endtime=3000):
    poly, D = polygon(design, widths)
    shutil.rmtree(case, ignore_errors=True); os.makedirs(case)
    n = mesh(poly, h, f"{case}/m.msh")
    sh = lambda c: subprocess.run(ENV + f"cd {case}; " + c, shell=True, capture_output=True, text=True)
    # inlet width and velocity
    inl = [s for s in D["segments"] if s["a"] == "IN"][0]
    wt = [s for s in D["segments"] if s["tag"] == "terminal"][0]["d"] * 1e-3
    win = (widths[D["segments"].index(inl)] if widths else inl["d"]) * 1e-3
    uin = 8 * wt * VT / win
    k = 1.5 * (0.05 * uin) ** 2
    om = np.sqrt(k) / (0.5477 * 0.07 * win)
    w(f"{case}/constant/transportProperties", "dictionary", "transportProperties",
      f"transportModel Newtonian; nu [0 2 -1 0 0 0 0] {NU};\n")
    w(f"{case}/constant/turbulenceProperties", "dictionary", "turbulenceProperties",
      "simulationType RAS; RAS { RASModel kOmegaSST; turbulence on; printCoeffs off; }\n")
    w(f"{case}/system/controlDict", "dictionary", "controlDict",
      f"application simpleFoam; startFrom latestTime; startTime 0; stopAt endTime; endTime {endtime}; deltaT 1;\n"
      "writeControl timeStep; writeInterval 100; purgeWrite 6; writeFormat ascii; writePrecision 8;\n"
      "timeFormat general; timePrecision 6; runTimeModifiable false;\n")
    w(f"{case}/system/fvSchemes", "dictionary", "fvSchemes",
      "ddtSchemes { default steadyState; }\n"
      "gradSchemes { default Gauss linear; limited cellLimited Gauss linear 1; grad(U) $limited; grad(k) $limited; grad(omega) $limited; }\n"
      "divSchemes { default none; div(phi,U) bounded Gauss linearUpwind limited; turbulence bounded Gauss limitedLinear 1;\n"
      " div(phi,k) $turbulence; div(phi,omega) $turbulence; div((nuEff*dev2(T(grad(U))))) Gauss linear; }\n"
      "laplacianSchemes { default Gauss linear corrected; }\ninterpolationSchemes { default linear; }\n"
      "snGradSchemes { default corrected; }\nwallDist { method meshWave; }\n")
    w(f"{case}/system/fvSolution", "dictionary", "fvSolution",
      "solvers { p { solver GAMG; smoother GaussSeidel; tolerance 1e-9; relTol 0.05; }\n"
      " \"(U|k|omega)\" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-9; relTol 0.1; } }\n"
      "SIMPLE { nNonOrthogonalCorrectors 1; consistent yes; residualControl { p 1e-5; U 1e-6; \"(k|omega)\" 1e-6; } }\n"
      "relaxationFactors { equations { U 0.9; \".*\" 0.9; } }\n")
    sh("gmshToFoam m.msh > log.gmshToFoam 2>&1")
    b = open(f"{case}/constant/polyMesh/boundary").read()
    b = re.sub(r"(walls\s*\{\s*type\s+)patch", r"\1wall", b)
    b = re.sub(r"(frontAndBack\s*\{\s*type\s+)patch", r"\1empty", b)
    open(f"{case}/constant/polyMesh/boundary", "w").write(b)
    emp = "frontAndBack { type empty; }\n"
    w(f"{case}/0/U", "volVectorField", "U",
      f"dimensions [0 1 -1 0 0 0 0]; internalField uniform ({uin*0.3} 0 0);\nboundaryField {{\n"
      f" inlet {{ type fixedValue; value uniform ({uin} 0 0); }}\n outlet {{ type zeroGradient; }}\n"
      f" walls {{ type noSlip; }}\n {emp}}}\n")
    w(f"{case}/0/p", "volScalarField", "p",
      "dimensions [0 2 -2 0 0 0 0]; internalField uniform 0;\nboundaryField {\n inlet { type zeroGradient; }\n"
      f" outlet {{ type fixedValue; value uniform 0; }}\n walls {{ type zeroGradient; }}\n {emp}}}\n")
    w(f"{case}/0/k", "volScalarField", "k",
      f"dimensions [0 2 -2 0 0 0 0]; internalField uniform {k};\nboundaryField {{\n inlet {{ type fixedValue; value uniform {k}; }}\n"
      f" outlet {{ type zeroGradient; }}\n walls {{ type kqRWallFunction; value uniform {k}; }}\n {emp}}}\n")
    w(f"{case}/0/omega", "volScalarField", "omega",
      f"dimensions [0 0 -1 0 0 0 0]; internalField uniform {om};\nboundaryField {{\n inlet {{ type fixedValue; value uniform {om}; }}\n"
      f" outlet {{ type zeroGradient; }}\n walls {{ type omegaWallFunction; value uniform {om}; }}\n {emp}}}\n")
    w(f"{case}/0/nut", "volScalarField", "nut",
      "dimensions [0 2 -1 0 0 0 0]; internalField uniform 0;\nboundaryField {\n inlet { type calculated; value uniform 0; }\n"
      " outlet { type calculated; value uniform 0; }\n walls { type nutkWallFunction; value uniform 0; }\n " + emp + "}\n")
    json.dump(dict(design=design, h=h, cells=n, uin=uin, win=win, wt=wt, Qprime=uin * win),
              open(f"{case}/info.json", "w"))
    chk = sh("checkMesh 2>&1 | tail -12")
    return n, chk.stdout


if __name__ == "__main__":
    design, h, case = sys.argv[1], float(sys.argv[2]), sys.argv[3]
    n, chk = make_case(case, design, h)
    print(design, "cells", n); print(chk)
