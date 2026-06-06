#!/usr/bin/env python3
"""Grid Convergence Index at Ra=1e6 (Celik et al. 2008), phi = Nu_avg.

Uses the three finest grids of the GCI set (h ~ 1/N, refinement ratio r=2) and
reports the apparent order p, Richardson extrapolation and GCI_fine. Reads Nu
straight from each case's wallHeatFlux.dat (no pyvista needed).

    python3 postprocess/gci.py
"""
import glob
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
CASES = ROOT / "cases"
FS = 1.25                     # safety factor (Celik, 3+ grids)

# grids at Ra=1e6, finest -> coarsest
GRID_CASES = ["G4_512", "Ra1e6", "G2_128", "G1_64"]


def nu_of(case):
    man = json.load(open(case / "manifest.json"))
    lam, dT, L = man["lam"], man["dT"], man["L"]
    f = sorted(glob.glob(str(case / "postProcessing/wallHeatFlux/*/wallHeatFlux.dat")))
    if not f:
        return None, man["N"]
    rows = [ln.split() for ln in open(f[0]) if ln and not ln.startswith("#")]
    tmax = max((r[0] for r in rows), key=float)
    qs = {r[1]: float(r[5]) for r in rows if r[0] == tmax}
    q = sum(abs(qs[w]) for w in ("leftWall", "rightWall")) / 2
    return q * L / (lam * dT), man["N"]


def main():
    grids = []
    for name in GRID_CASES:
        c = CASES / name
        if not (c / "manifest.json").exists():
            continue
        nu, N = nu_of(c)
        if nu is not None:
            grids.append((N, nu, name))
    grids.sort(key=lambda t: -t[0])        # finest first
    if len(grids) < 3:
        print(f"need >=3 grids, have {len(grids)}: {[g[2] for g in grids]}")
        return

    (N1, f1, n1), (N2, f2, n2), (N3, f3, n3) = grids[:3]
    h1, h2, h3 = 1.0 / N1, 1.0 / N2, 1.0 / N3
    r21, r32 = h2 / h1, h3 / h2
    e21, e32 = f2 - f1, f3 - f2
    s = math.copysign(1.0, e32 / e21)

    # fixed-point iteration for apparent order p (q(p)=0 when r21==r32)
    p = math.log(abs(e32 / e21)) / math.log(r21)
    for _ in range(50):
        q = math.log((r21 ** p - s) / (r32 ** p - s))
        p = abs(math.log(abs(e32 / e21)) + q) / math.log(r21)

    f_ext = (r21 ** p * f1 - f2) / (r21 ** p - 1)
    e_a = abs((f1 - f2) / f1)               # approximate relative error
    e_ext = abs((f_ext - f1) / f_ext)
    gci_fine = FS * e_a / (r21 ** p - 1)

    print(f"Ra=1e6 grid-convergence (Celik 2008), phi = Nu_avg\n")
    print(f"  grids (finest->coarsest): "
          f"{n1}(N={N1}) Nu={f1:.4f} | {n2}(N={N2}) Nu={f2:.4f} | "
          f"{n3}(N={N3}) Nu={f3:.4f}")
    print(f"  refinement ratio r21={r21:.2f}, r32={r32:.2f}")
    print(f"  apparent order        p        = {p:.3f}   (theoretical 2 for 2nd-order)")
    print(f"  Richardson extrap     Nu_ext   = {f_ext:.4f}")
    print(f"  approx. rel. error    e_a^21   = {e_a*100:.3f} %")
    print(f"  extrapolated rel err  e_ext^21 = {e_ext*100:.3f} %")
    print(f"  GCI_fine^21 (Fs={FS})         = {gci_fine*100:.3f} %"
          f"   {'< 0.5% target OK' if gci_fine*100 < 0.5 else '(> 0.5%)'}")

    out = ROOT / "results" / "gci.txt"
    out.parent.mkdir(exist_ok=True)
    with open(out, "w") as fh:
        fh.write(f"Ra=1e6 GCI (Celik 2008)\n")
        fh.write(f"grids: {n1} N={N1} Nu={f1:.5f}; {n2} N={N2} Nu={f2:.5f}; "
                 f"{n3} N={N3} Nu={f3:.5f}\n")
        fh.write(f"p={p:.4f}  Nu_ext={f_ext:.5f}  GCI_fine={gci_fine*100:.4f}%\n")
    print(f"\nwrote {out}")
    return gci_fine * 100


if __name__ == "__main__":
    main()
