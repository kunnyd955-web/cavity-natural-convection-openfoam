#!/usr/bin/env python3
"""Quantitative post-processing for the square-cavity natural-convection sweep.

Reads each solved case in ../cases (manifest.json + converged OpenFOAM solution),
extracts the De Vahl Davis benchmark quantities, writes results_cavity.csv and
the five README sec.7 figures into ../results.

Run with the FoamAgent conda env (has pyvista, numpy, scipy, matplotlib):
    /home/kunny/.local/miniconda3/envs/FoamAgent/bin/python postprocess/postprocess.py
"""
import csv
import glob
import json
import os
from pathlib import Path

import numpy as np
import pyvista as pv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.integrate import cumulative_trapezoid

ROOT = Path(__file__).resolve().parent.parent
CASES = ROOT / "cases"
RESULTS = ROOT / "results"
ZMID = 0.05            # mid-thickness plane (slab is 0..0.1 in z)

# De Vahl Davis 1983 reference: Ra -> (Nu, umax, y/L, vmax, x/L, Psi_max)
REF = {
    1e3: (1.118,  3.649, 0.813,   3.697, 0.178,  1.174),
    1e4: (2.243, 16.178, 0.823,  19.617, 0.119,  5.071),
    1e5: (4.519, 34.73,  0.855,  68.59,  0.066,  9.111),
    1e6: (8.800, 64.63,  0.850, 219.36,  0.038, 16.750),
}


def latest_time_dir(case):
    times = [p.name for p in case.iterdir()
             if p.is_dir() and p.name.replace(".", "").isdigit()]
    return max(times, key=float) if times else None


def load_mesh(case):
    """Return the full 3D internal mesh (latest time) with point data U, T.

    The slab has finite z-thickness (0..0.1), so probe points at z=ZMID land
    inside cells -> robust line/grid sampling (sampling a zero-thickness slice
    misses points and returns zeros)."""
    foam = case / f"{case.name}.foam"
    foam.touch()
    reader = pv.OpenFOAMReader(str(foam))
    reader.set_active_time_value(reader.time_values[-1])
    try:
        reader.cell_to_point_creation = True
    except Exception:
        pass
    multi = reader.read()
    mesh = multi["internalMesh"] if "internalMesh" in multi.keys() else multi[0]
    if "T" not in mesh.point_data and "T" in mesh.cell_data:
        mesh = mesh.cell_data_to_point_data()
    return mesh


def sample_line(mesh, p0, p1, n=400):
    line = pv.Line(p0, p1, resolution=n - 1)
    return line.sample(mesh)


def nu_avg_from_whf(case, lam, dT, L):
    f = sorted(glob.glob(str(case / "postProcessing/wallHeatFlux/*/wallHeatFlux.dat")))
    if not f:
        return None
    rows = [ln.split() for ln in open(f[0]) if ln and not ln.startswith("#")]
    tmax = max((r[0] for r in rows), key=float)
    qs = {r[1]: float(r[5]) for r in rows if r[0] == tmax}   # area-avg q [W/m^2]
    q = np.mean([abs(qs[w]) for w in ("leftWall", "rightWall") if w in qs])
    return q * L / (lam * dT)


def metrics(case, man):
    L, alpha, lam, dT = man["L"], man["alpha"], man["lam"], man["dT"]
    out = {"name": man["name"], "Ra": man["Ra"], "N": man["N"]}

    out["Nu"] = nu_avg_from_whf(case, lam, dT, L)

    mesh = load_mesh(case)
    arr = "U"
    # vertical centerline x=0.5 -> max horizontal velocity Ux(y)
    v = sample_line(mesh, (0.5, 0, ZMID), (0.5, 1, ZMID))
    y = v.points[:, 1]
    Ux = v[arr][:, 0]
    i = np.argmax(np.abs(Ux))
    out["umax"] = abs(Ux[i]) * L / alpha
    out["umax_y"] = y[i] / L
    # horizontal centerline y=0.5 -> max vertical velocity Uy(x)
    h = sample_line(mesh, (0, 0.5, ZMID), (1, 0.5, ZMID))
    x = h.points[:, 0]
    Uy = h[arr][:, 1]
    j = np.argmax(np.abs(Uy))
    out["vmax"] = abs(Uy[j]) * L / alpha
    out["vmax_x"] = x[j] / L

    # stream function on a regular grid: psi(x,y) = int_0^y Ux dy'
    ng = max(64, man["N"])
    gx = np.linspace(0, 1, ng)
    gy = np.linspace(0, 1, ng)
    grid = pv.ImageData(
        dimensions=(ng, ng, 1),
        spacing=(1.0 / (ng - 1), 1.0 / (ng - 1), 1.0),
        origin=(0, 0, ZMID),
    )
    s = grid.sample(mesh)
    U = s[arr].reshape(ng, ng, 3)         # [y, x, comp] (z fastest? -> row=y)
    Uxg = U[:, :, 0]
    psi = cumulative_trapezoid(Uxg, gy, axis=0, initial=0.0)   # along y per column
    out["psimax"] = np.max(np.abs(psi)) / alpha
    out["_mesh"] = mesh                    # cached for figures
    return out


def fmt(v, d=3):
    return "" if v is None else f"{v:.{d}f}"


def main():
    RESULTS.mkdir(exist_ok=True)
    cases = sorted([p for p in CASES.iterdir()
                    if (p / "manifest.json").exists() and latest_time_dir(p)],
                   key=lambda p: (json.load(open(p / "manifest.json"))["Ra"],
                                  json.load(open(p / "manifest.json"))["N"]))
    res = []
    for c in cases:
        man = json.load(open(c / "manifest.json"))
        try:
            res.append(metrics(c, man))
            r = res[-1]
            print(f"{r['name']:8s} Ra={r['Ra']:.0e} N={r['N']:3d}  "
                  f"Nu={fmt(r['Nu'])}  umax={fmt(r['umax'],2)}({fmt(r['umax_y'],3)})  "
                  f"vmax={fmt(r['vmax'],2)}({fmt(r['vmax_x'],3)})  "
                  f"psi={fmt(r['psimax'],3)}")
        except Exception as e:
            print(f"  ! {man['name']} failed: {e}")

    # ---- results_cavity.csv (main benchmark cases) ----------------------
    main_cases = [r for r in res if r["name"].startswith("Ra")]
    with open(RESULTS / "results_cavity.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["Ra", "N", "Nu_avg", "Nu_ref", "Nu_err%",
                    "umax*", "umax_ref", "vmax*", "vmax_ref",
                    "Psimax*", "Psi_ref"])
        for r in main_cases:
            ref = REF.get(r["Ra"])
            err = "" if not (ref and r["Nu"]) else f"{abs(r['Nu']-ref[0])/ref[0]*100:.2f}"
            w.writerow([f"{r['Ra']:.0e}", r["N"], fmt(r["Nu"]),
                        ref[0] if ref else "", err,
                        fmt(r["umax"], 2), ref[1] if ref else "",
                        fmt(r["vmax"], 2), ref[3] if ref else "",
                        fmt(r["psimax"], 3), ref[5] if ref else ""])
    print(f"\nwrote {RESULTS/'results_cavity.csv'}")

    make_figures(main_cases, res)


def make_figures(main_cases, allres):
    # 1. Nu-Ra log plot + De Vahl Davis + power-law fit -------------------
    Ra = np.array([r["Ra"] for r in main_cases])
    Nu = np.array([r["Nu"] for r in main_cases])
    fig, ax = plt.subplots(figsize=(5, 4))
    ax.loglog(Ra, Nu, "o-", label="present", zorder=3)
    rRa = np.array(sorted(REF)); rNu = np.array([REF[k][0] for k in rRa])
    ax.loglog(rRa, rNu, "s", mfc="none", label="De Vahl Davis 1983")
    rr = np.logspace(3, 6, 50)
    ax.loglog(rr, 0.18 * rr ** 0.286, "--", color="0.5",
              label=r"$0.18\,Ra^{0.286}$")
    ax.set_xlabel("Ra"); ax.set_ylabel(r"$\overline{Nu}$")
    ax.legend(); ax.grid(True, which="both", alpha=0.3)
    fig.tight_layout(); fig.savefig(RESULTS / "fig1_Nu_Ra.png", dpi=160)
    plt.close(fig)

    # case used for field figures: highest-Ra main case available
    top = main_cases[-1]
    mesh = top["_mesh"]

    # 2. isotherms at top Ra ---------------------------------------------
    fig, ax = plt.subplots(figsize=(4.4, 4))
    sl = mesh.slice(normal="z", origin=(0.5, 0.5, ZMID))
    pts = sl.points; T = np.asarray(sl.point_data["T"])
    tri = ax.tricontour(pts[:, 0], pts[:, 1], T, levels=20, linewidths=0.7)
    ax.set_aspect("equal"); ax.set_title(f"Isotherms  Ra={top['Ra']:.0e}")
    ax.set_xlabel("x/L"); ax.set_ylabel("y/L")
    fig.tight_layout(); fig.savefig(RESULTS / "fig2_isotherms.png", dpi=160)
    plt.close(fig)

    # 3. midline velocity profiles at top Ra + De Vahl Davis peak markers --
    alpha = json.load(open(CASES / top["name"] / "manifest.json"))["alpha"]
    vline = pv.Line((0.5, 0, ZMID), (0.5, 1, ZMID), resolution=400).sample(mesh)
    hline = pv.Line((0, 0.5, ZMID), (1, 0.5, ZMID), resolution=400).sample(mesh)
    ref = REF.get(top["Ra"])
    fig, axs = plt.subplots(1, 2, figsize=(8, 4))
    axs[0].plot(vline["U"][:, 0] / alpha, vline.points[:, 1], label="present")
    axs[0].plot(top["umax"], top["umax_y"], "b^", ms=7,
                label=fr"present peak $u^*$={top['umax']:.1f}")
    if ref:
        axs[0].plot(ref[1], ref[2], "rs", mfc="none", ms=9,
                    label=fr"De Vahl Davis $u^*$={ref[1]:.1f}")
    axs[0].set_xlabel(r"$u^* = uL/\alpha$"); axs[0].set_ylabel("y/L")
    axs[0].set_title(f"vertical mid-line (x=0.5), Ra={top['Ra']:.0e}")
    axs[0].legend(fontsize=8, loc="lower left")
    axs[1].plot(hline.points[:, 0], hline["U"][:, 1] / alpha, label="present")
    axs[1].plot(top["vmax_x"], top["vmax"], "b^", ms=7,
                label=fr"present peak $v^*$={top['vmax']:.1f}")
    if ref:
        axs[1].plot(ref[4], ref[3], "rs", mfc="none", ms=9,
                    label=fr"De Vahl Davis $v^*$={ref[3]:.1f}")
    axs[1].set_xlabel("x/L"); axs[1].set_ylabel(r"$v^* = vL/\alpha$")
    axs[1].set_title("horizontal mid-line (y=0.5)")
    axs[1].legend(fontsize=8, loc="upper right")
    for a in axs:
        a.grid(alpha=0.3)
    fig.tight_layout(); fig.savefig(RESULTS / "fig3_midline_velocity.png", dpi=160)
    plt.close(fig)

    # 4. local Nu(y) on hot wall at top Ra (from near-wall T gradient) -----
    man = json.load(open(CASES / top["name"] / "manifest.json"))
    L, dT, N = man["L"], man["dT"], man["N"]
    dx = 0.5 / N                          # sample one cell-width inside the wall
    wall = pv.Line((0.0, 0, ZMID), (0.0, 1, ZMID), resolution=300).sample(mesh)
    near = pv.Line((dx, 0, ZMID), (dx, 1, ZMID), resolution=300).sample(mesh)
    yv = wall.points[:, 1]
    nuloc = -(near["T"] - wall["T"]) / dx * L / dT
    fig, ax = plt.subplots(figsize=(4.4, 4))
    ax.plot(yv / L, nuloc)
    ax.set_xlabel("y/L"); ax.set_ylabel(r"$Nu_{local}$")
    ax.set_title(f"local Nu on hot wall, Ra={top['Ra']:.0e}")
    ax.grid(alpha=0.3)
    fig.tight_layout(); fig.savefig(RESULTS / "fig4_local_Nu.png", dpi=160)
    plt.close(fig)

    # 5. grid convergence at Ra=1e6 --------------------------------------
    gci = sorted([r for r in allres if r["Ra"] == 1e6 and r["Nu"]],
                 key=lambda r: r["N"])
    if len(gci) >= 3:
        Nn = np.array([r["N"] for r in gci], float)
        Nug = np.array([r["Nu"] for r in gci])
        fig, ax = plt.subplots(figsize=(5, 4))
        ax.plot(1.0 / Nn ** 2, Nug, "o-")
        # Richardson extrapolation from two finest grids (r=2, p=2)
        if len(gci) >= 2:
            Nu_ext = Nug[-1] + (Nug[-1] - Nug[-2]) / (2 ** 2 - 1)
            ax.axhline(Nu_ext, ls="--", color="0.5",
                       label=f"Richardson extrap = {Nu_ext:.4f}")
            ax.legend()
        ax.set_xlabel(r"$1/N^2$"); ax.set_ylabel(r"$\overline{Nu}$")
        ax.set_title("grid convergence, Ra=1e6")
        ax.grid(alpha=0.3)
        fig.tight_layout(); fig.savefig(RESULTS / "fig5_grid_convergence.png", dpi=160)
        plt.close(fig)
    print(f"wrote 5 figures to {RESULTS}")


if __name__ == "__main__":
    main()
