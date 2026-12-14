"""
Dry-cooler plate layouts: A (header + 8 parallel), B (Murray binary tree), C (pinnate leaf-vein).
2D centerlines in mm on a 1000 x 500 plate; flow goes left (inlet) -> right (outlet).
All three share: 8 identical terminal channels in the same "active zone" [xa0, L - xa0].
Includes a quick 1D hydraulic check (Darcy-Weisbach, no junction losses) to preview flow split.
This is a pre-CFD sanity tool, NOT a result: junction losses, 3D effects and heat transfer are ignored.

Usage: python branching_geometry.py --alpha 2.3333 --theta 45 --phi 45 --dt 8 --xa0 350 --mdot 0.4
"""
import argparse, json, math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

L, H, NT = 1000.0, 500.0, 8
YT = [H * (k + 0.5) / NT for k in range(NT)]          # terminal y positions


class Net:
    def __init__(self, name):
        self.name, self.nodes, self.segs = name, {}, []

    def node(self, key, x, y):
        self.nodes[key] = (x, y)
        return key

    def seg(self, a, b, d, tag):
        self.segs.append(dict(a=a, b=b, d=d, tag=tag))


def mirror(net):
    """Add the outlet-side copy (suffix 'o'), flow direction kept positive toward OUT."""
    for k, (x, y) in list(net.nodes.items()):
        if k.startswith("T"):
            net.nodes[k + "o"] = (L - x, y)
        elif k == "IN":
            net.nodes["INo"] = (L - x, y)
        else:
            net.nodes[k + "o"] = (L - x, y)
    for s in list(net.segs):
        if s["tag"] in ("terminal",):
            continue
        net.seg(s["b"] + "o", s["a"] + "o", s["d"], s["tag"] + "_out")
    for k in range(NT):
        net.seg(f"T{k}", f"T{k}o", None, "terminal")   # d filled by caller


def design_A(dt, alpha, xa0, dh=None):
    d0 = dt * 2 ** (3 / alpha)
    dh = dh or dt * math.sqrt(NT)                      # header area = sum of terminal areas
    n = Net("A_conventional")
    n.node("IN", 0, H / 2); n.node("HC", xa0, H / 2)
    for k in range(NT): n.node(f"T{k}", xa0, YT[k])
    n.seg("IN", "HC", d0, "inlet")
    n.seg("HC", "T3", dh, "header"); n.seg("HC", "T4", dh, "header")
    for k in (3, 2, 1): n.seg(f"T{k}", f"T{k-1}", dh, "header")
    for k in (4, 5, 6): n.seg(f"T{k}", f"T{k+1}", dh, "header")
    mirror(n)
    for s in n.segs:
        if s["tag"] == "terminal": s["d"] = dt
    return n


def design_B(dt, alpha, xa0, theta, run=30.0):
    """Binary tree 1->2->4->8. Each bifurcation is a symmetric Y: daughters leave at +/-theta from the
    PARENT axis (horizontal), then run straight for `run` mm before the next Y. d_child = d_parent*2^(-1/alpha)."""
    tan = math.tan(math.radians(theta))
    dys = [H / 4, H / 8, H / 16]
    dxs = [dy / tan for dy in dys]
    x0 = xa0 - sum(dxs) - 2 * run
    if x0 < 0: raise ValueError("tree too long for plate: increase theta, reduce run or increase xa0")
    n = Net("B_murray_tree")
    n.node("IN", 0, H / 2); n.node("N0", x0, H / 2)
    n.seg("IN", "N0", dt * 2 ** (3 / alpha), "inlet")
    frontier, x = [("N0", H / 2)], x0
    for lvl in range(3):
        x += dxs[lvl]
        d = dt * 2 ** ((2 - lvl) / alpha)
        new = []
        for key, y in frontier:
            for sgn, tag in ((-1, "a"), (1, "b")):
                ny = y + sgn * dys[lvl]
                k = key.replace("N", "").replace("L", "") + tag
                if lvl == 2:
                    idx = YT.index(min(YT, key=lambda v: abs(v - ny)))
                    nk = f"T{idx}"
                    n.node(nk, x, ny); n.seg(key, nk, d, f"level{lvl+1}")
                else:
                    leg, nk = f"L{k}", f"N{k}"
                    n.node(leg, x, ny); n.seg(key, leg, d, f"level{lvl+1}")
                    n.node(nk, x + run, ny); n.seg(leg, nk, d, f"level{lvl+1}run")
                    new.append((nk, ny))
        if lvl < 2: x += run
        frontier = new
    mirror(n)
    for s in n.segs:
        if s["tag"] == "terminal": s["d"] = dt
    return n


def design_C(dt, alpha, xa0, phi):
    """Pinnate: midrib along the axis, 4 lateral pairs at angle phi to the axis, d^alpha splits by flow."""
    tan = math.tan(math.radians(phi))
    dys = [abs(YT[k] - H / 2) for k in (0, 1, 2, 3)]                      # 218.75,156.25,93.75,31.25
    xs = [xa0 - dy / tan for dy in dys]
    if xs[0] < 0: raise ValueError("lateral too long: increase phi or xa0")
    n = Net("C_pinnate_leaf")
    n.node("IN", 0, H / 2)
    for i, x in enumerate(xs): n.node(f"M{i}", x, H / 2)
    n.seg("IN", "M0", dt * 8 ** (1 / alpha), "midrib")
    for i, nflow in zip((0, 1, 2), (6, 4, 2)):
        n.seg(f"M{i}", f"M{i+1}", dt * nflow ** (1 / alpha), "midrib")
    for i in range(4):
        lo, hi = i, NT - 1 - i
        n.node(f"T{lo}", xa0, YT[lo]); n.node(f"T{hi}", xa0, YT[hi])
        n.seg(f"M{i}", f"T{lo}", dt, "lateral"); n.seg(f"M{i}", f"T{hi}", dt, "lateral")
    mirror(n)
    for s in n.segs:
        if s["tag"] == "terminal": s["d"] = dt
    return n


def seglen(n, s):
    (x0, y0), (x1, y1) = n.nodes[s["a"]], n.nodes[s["b"]]
    return math.hypot(x1 - x0, y1 - y0)


def geometry_metrics(n):
    Ls = np.array([seglen(n, s) for s in n.segs]); ds = np.array([s["d"] for s in n.segs])
    return dict(length_mm=float(Ls.sum()), volume_cm3=float((math.pi / 4 * ds**2 * Ls).sum() / 1e3),
                wetted_area_cm2=float((math.pi * ds * Ls).sum() / 1e2))


def hydraulics(n, mdot=0.4, rho=983.0, mu=4.67e-4, iters=500):
    """Picard iteration on nodal pressures. Water ~60C placeholders. Smooth-wall f=max(64/Re, Blasius)."""
    keys = list(n.nodes); ix = {k: i for i, k in enumerate(keys)}
    Q = mdot / rho
    Ls = np.array([seglen(n, s) for s in n.segs]) * 1e-3
    ds = np.array([s["d"] for s in n.segs]) * 1e-3
    a = np.array([ix[s["a"]] for s in n.segs]); b = np.array([ix[s["b"]] for s in n.segs])
    q = np.full(len(Ls), Q / NT)
    out = ix["INo"]
    for _ in range(iters):
        Re = 4 * rho * np.abs(q) / (math.pi * mu * ds) + 1e-9
        f = np.maximum(64 / Re, 0.3164 * Re ** -0.25)
        R = 8 * f * Ls * rho * np.maximum(np.abs(q), 1e-12) / (math.pi**2 * ds**5)
        G = 1 / R
        A = np.zeros((len(keys), len(keys)))
        for i in range(len(G)):
            A[a[i], a[i]] += G[i]; A[b[i], b[i]] += G[i]; A[a[i], b[i]] -= G[i]; A[b[i], a[i]] -= G[i]
        rhs = np.zeros(len(keys)); rhs[ix["IN"]] = Q; rhs[out] = -Q
        keep = [i for i in range(len(keys)) if i != out]
        p = np.zeros(len(keys)); p[keep] = np.linalg.solve(A[np.ix_(keep, keep)], rhs[keep])
        qn = (p[a] - p[b]) * G
        if np.max(np.abs(qn - q)) < 1e-10 * Q: q = qn; break
        q = 0.5 * q + 0.5 * qn
    tq = np.array([q[i] for i, s in enumerate(n.segs) if s["tag"] == "terminal"])
    td = [s["d"] for s in n.segs if s["tag"] == "terminal"][0] * 1e-3
    return dict(dp_Pa=float(p[ix["IN"]]), hydraulic_power_W=float(p[ix["IN"]] * Q),
                terminal_flow_fraction=(tq / tq.sum()).round(4).tolist(),
                maldistribution_max_min_over_mean=float((tq.max() - tq.min()) / tq.mean()),
                cv_std_over_mean=float(tq.std() / tq.mean()),
                terminal_Re=float(4 * rho * tq.mean() / (math.pi * mu * td)))


def plot(nets, fn):
    fig, axs = plt.subplots(len(nets), 1, figsize=(10, 4.2 * len(nets)))
    for ax, n in zip(axs, nets):
        for s in n.segs:
            (x0, y0), (x1, y1) = n.nodes[s["a"]], n.nodes[s["b"]]
            ax.plot([x0, x1], [y0, y1], lw=s["d"] * 0.9, color="tab:blue", solid_capstyle="round")
        ax.add_patch(plt.Rectangle((0, 0), L, H, fill=False, ec="k", lw=1))
        ax.axvspan(*[n.nodes["T0"][0], n.nodes["T0o"][0]], color="orange", alpha=0.08)
        ax.set_title(n.name + "  (line width ~ diameter; shaded = identical active zone)")
        ax.set_aspect("equal"); ax.set_xlim(-20, L + 20); ax.set_ylim(-20, H + 20)
    fig.tight_layout(); fig.savefig(fn, dpi=130)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--alpha", type=float, default=7/3, help="Murray exponent (3 laminar, ~7/3 turbulent)")
    ap.add_argument("--theta", type=float, default=45.0, help="B branch half-angle from parent axis, deg")
    ap.add_argument("--phi", type=float, default=45.0, help="C lateral-vein angle from midrib, deg")
    ap.add_argument("--dt", type=float, default=8.0, help="terminal channel diameter, mm (all designs)")
    ap.add_argument("--xa0", type=float, default=350.0, help="active zone starts here, mm")
    ap.add_argument("--mdot", type=float, default=0.4, help="coolant mass flow, kg/s (placeholder)")
    a = ap.parse_args()
    nets = [design_A(a.dt, a.alpha, a.xa0), design_B(a.dt, a.alpha, a.xa0, a.theta),
            design_C(a.dt, a.alpha, a.xa0, a.phi)]
    report = {}
    for n in nets:
        report[n.name] = dict(geometry=geometry_metrics(n), hydraulics_1D=hydraulics(n, a.mdot),
                              nodes=n.nodes, segments=n.segs)
        g, h = report[n.name]["geometry"], report[n.name]["hydraulics_1D"]
        print(f"{n.name:16s} L={g['length_mm']:.0f}mm V={g['volume_cm3']:.0f}cm3 A={g['wetted_area_cm2']:.0f}cm2 "
              f"dP={h['dp_Pa']:.0f}Pa maldist={h['maldistribution_max_min_over_mean']:.3f} Re_t={h['terminal_Re']:.0f}")
    json.dump(report, open("data/designs_ABC.json", "w"), indent=1)
    plot(nets, "docs/images/designs_ABC.png")
