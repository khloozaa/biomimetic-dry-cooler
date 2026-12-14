"""Minimal OpenFOAM ASCII reader + post-processing for the 2D (one-cell-thick prism) cases."""
import re, os, json
import numpy as np

NUM = re.compile(r"[-+0-9.eE]+")


def _body(path):
    s = open(path).read()
    return re.sub(r"/\*.*?\*/", "", s, flags=re.S)


def read_list(path, kind="scalar"):
    s = _body(path)
    m = re.search(r"internalField\s+nonuniform\s+List<(\w+)>\s*(\d+)\s*\(", s)
    if not m:
        raise ValueError("uniform field " + path)
    n = int(m.group(2)); i = m.end()
    if kind == "scalar":
        j = s.index("\n)", i)
        return np.array(s[i:j].split(), float)
    j = s.index("\n)\n", i)
    return np.array(NUM.findall(s[i:j].replace("(", " ").replace(")", " ")), float).reshape(n, 3)


def mesh(case):
    d = f"{case}/constant/polyMesh/"
    P = read_vec_list(d + "points")
    faces = []
    for ln in _body(d + "faces").split("\n"):
        m = re.match(r"\s*\d+\(([\d ]+)\)", ln)
        if m: faces.append([int(x) for x in m.group(1).split()])
    own = np.array(_ints(d + "owner")); nei = np.array(_ints(d + "neighbour"))
    nc = own.max() + 1
    pts = [set() for _ in range(nc)]
    for f, c in enumerate(own):
        pts[c].update(faces[f])
    for f, c in enumerate(nei):
        pts[c].update(faces[f])
    cen = np.zeros((nc, 2)); vol = np.zeros(nc)
    for c in range(nc):
        q = P[list(pts[c])]
        cen[c] = q[:, :2].mean(0)
        xy = np.unique(np.round(q[:, :2], 9), axis=0)
        dz = q[:, 2].max() - q[:, 2].min()
        a, b, cc = xy[0], xy[1], xy[2]
        vol[c] = 0.5 * abs((b[0] - a[0]) * (cc[1] - a[1]) - (b[1] - a[1]) * (cc[0] - a[0])) * dz
    patches = {}
    s = _body(d + "boundary")
    for m in re.finditer(r"(\w+)\s*\{[^}]*?nFaces\s+(\d+);\s*startFace\s+(\d+);", s):
        patches[m.group(1)] = (int(m.group(3)), int(m.group(2)))
    return dict(P=P, faces=faces, own=own, cen=cen, vol=vol, patches=patches, dz=dz)


def _ints(path):
    s = _body(path)
    m = re.search(r"\n(\d+)\s*\n\(", s); i = m.end()
    j = s.index("\n)", i)
    return [int(x) for x in s[i:j].split()]


def read_vec_list(path):
    s = _body(path); m = re.search(r"\n(\d+)\s*\n\(", s); i = m.end()
    j = s.index("\n)", i)
    return np.array(NUM.findall(s[i:j].replace("(", " ").replace(")", " ")), float).reshape(-1, 3)


def patch_stats(M, name):
    st, n = M["patches"][name]
    own = M["own"][st:st + n]
    L = []
    for f in range(st, st + n):
        q = M["P"][M["faces"][f]]
        xy = np.unique(np.round(q[:, :2], 9), axis=0)
        L.append(np.linalg.norm(xy[0] - xy[1]))
    return own, np.array(L)


def results(case, t=None, rho=983.0, nterm=8):
    info = json.load(open(f"{case}/info.json"))
    ts = sorted([d for d in os.listdir(case) if re.fullmatch(r"\d+", d) and d != "0"], key=int)
    t = t or ts[-1]
    M = mesh(case)
    p = read_list(f"{case}/{t}/p"); U = read_vec_list_field(f"{case}/{t}/U")
    own_o, L_o = patch_stats(M, "outlet"); own_i, L_i = patch_stats(M, "inlet")
    Uo = U[own_o]; phi_o = np.abs(Uo[:, 0]) * L_o
    pt_out = (((p[own_o] + 0.5 * (Uo ** 2).sum(1)) * phi_o).sum() / phi_o.sum())
    pt_in = ((p[own_i] * L_i).sum() / L_i.sum()) + 0.5 * info["uin"] ** 2
    dP = (pt_in - pt_out) * rho                                   # Pa, total-pressure drop
    # terminal flow split: slab around x=0.5 m
    xs, dx = 0.5, 0.01
    sel = np.abs(M["cen"][:, 0] - xs) < dx
    y = M["cen"][sel, 1]; q = U[sel, 0] * M["vol"][sel] / M["dz"] / (2 * dx) * 1.0
    # cell area / slab thickness ~ dy per cell; integrate u dy
    Qs = []
    ys = np.sort(np.array([0.5 * (k + 0.5) / nterm for k in range(nterm)]))
    edges = np.concatenate([[0], 0.5 * (ys[:-1] + ys[1:]), [0.5]])
    for k in range(nterm):
        m = (y >= edges[k]) & (y < edges[k + 1])
        Qs.append(q[m].sum())
    Qs = np.array(Qs)
    Qin = info["Qprime"]
    return dict(t=t, dP_Pa=float(dP), Q_total_slab=float(Qs.sum()), Q_inlet=float(Qin),
                slab_closure=float(Qs.sum() / Qin), flow_fraction=(Qs / Qs.sum()).tolist(),
                maldist_max_min_mean=float((Qs.max() - Qs.min()) / Qs.mean()),
                cv=float(Qs.std() / Qs.mean()), cells=int(len(p)), M=M, p=p, U=U)


def read_vec_list_field(path):
    s = _body(path)
    m = re.search(r"internalField\s+nonuniform\s+List<vector>\s*(\d+)\s*\(", s)
    n = int(m.group(1)); i = m.end(); j = s.index("\n)\n", i)
    return np.array(NUM.findall(s[i:j].replace("(", " ").replace(")", " ")), float).reshape(n, 3)
