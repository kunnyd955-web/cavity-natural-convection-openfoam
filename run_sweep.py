#!/usr/bin/env python3
"""Parameter-sweep driver for the 2D square-cavity natural-convection benchmark
(De Vahl Davis 1983), Foundation OpenFOAM v10 / buoyantFoam.

Builds cases from ./template_case by substituting @KEY@ placeholders, runs each
to steady state, and warm-starts higher Ra from the previous solution (mapFields).

Similarity scaling
------------------
De Vahl Davis is defined purely by (Ra, Pr). To keep the enthalpy field
numerically healthy we hold Pr = 0.711 (air) and a moderate dT = 10 K
(dT/T0 = 3.3% << 10%, Boussinesq valid), and set the viscosity per case so the
target Ra is realised exactly:

    nu = sqrt(g*beta*dT*L^3*Pr/Ra),  mu = rho0*nu,  alpha = nu/Pr.

(The prose spec fixed real-air mu and shrank dT to ~1e-5 K, which buries the
 Cp*dT signal under round-off and diverges. The nondimensional Nu/u*/v*/Psi*
 are identical under this rescaling.)

Usage
-----
    python3 run_sweep.py                 # full benchmark chain + GCI grids
    python3 run_sweep.py --only Ra1e6
    python3 run_sweep.py --gci            # only the Ra=1e6 grid-convergence set
    python3 run_sweep.py --np 6           # cores for parallel (N>=128) cases
"""
import argparse
import json
import math
import os
import shutil
import subprocess
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
TEMPLATE = ROOT / "template_case"
CASES = ROOT / "cases"
OF_BASHRC = "/opt/openfoam10/etc/bashrc"

# ---- fixed Boussinesq constants (air) -------------------------------------
RHO0 = 1.177      # kg/m^3
PR = 0.711
BETA = 3.33e-3    # 1/K
G = 9.81          # m/s^2
L = 1.0           # m
DT = 10.0         # K  (TH=305, TC=295)
T0 = 300.0        # K
CP = 1005.0       # J/(kg K)
TH = T0 + DT / 2
TC = T0 - DT / 2

# default steady under-relaxation (README sec.4, Ra <= 1e6)
RELAX = dict(p=0.3, U=0.7, h=0.7)


def nu_of(Ra):
    return math.sqrt(G * BETA * DT * L ** 3 * PR / Ra)


def case_props(Ra):
    nu = nu_of(Ra)
    alpha = nu / PR
    return dict(nu=nu, mu=RHO0 * nu, alpha=alpha, lam=alpha * RHO0 * CP)


def grading(E):
    """blockMesh simpleGrading entry for one direction: two-sided clustering."""
    if E == 1:
        return "1"
    return f"( (0.5 0.5 {E}) (0.5 0.5 {1.0 / E:g}) )"


# ---- case definitions ------------------------------------------------------
# Main benchmark chain (each warm-started from the previous Ra).
MAIN = [
    dict(name="Ra1e3", Ra=1e3, N=32,  E=1, iters=6000),
    dict(name="Ra1e4", Ra=1e4, N=64,  E=1, iters=8000,  warm="Ra1e3"),
    dict(name="Ra1e5", Ra=1e5, N=128, E=2, iters=15000, warm="Ra1e4"),
    dict(name="Ra1e6", Ra=1e6, N=256, E=4, iters=30000, warm="Ra1e5"),
]
# Grid-convergence (GCI) set, all at Ra=1e6, warm-started from the 256^2 solution.
# The 256^2 grid is the main Ra1e6 case (reused as G3 by the postprocessor).
GCI = [
    dict(name="G1_64",  Ra=1e6, N=64,  E=4, iters=25000, warm="Ra1e6"),
    dict(name="G2_128", Ra=1e6, N=128, E=4, iters=30000, warm="Ra1e6"),
    dict(name="G4_512", Ra=1e6, N=512, E=4, iters=50000, warm="Ra1e6"),
]


def of(cmd, cwd, log):
    """Run an OpenFOAM command with the v10 environment sourced; tee to log."""
    full = f"source {OF_BASHRC} >/dev/null 2>&1; cd '{cwd}'; {cmd}"
    with open(Path(cwd) / log, "w") as fh:
        r = subprocess.run(["bash", "-c", full], stdout=fh,
                            stderr=subprocess.STDOUT)
    return r.returncode


def fill(case_dir, mapping):
    files = [
        "0/T", "constant/physicalProperties", "system/blockMeshDict",
        "system/controlDict", "system/fvSolution", "system/decomposeParDict",
    ]
    for rel in files:
        p = case_dir / rel
        s = p.read_text()
        for k, v in mapping.items():
            s = s.replace(f"@{k}@", str(v))
        p.write_text(s)


def build_case(spec, np):
    name = spec["name"]
    dst = CASES / name
    if dst.exists():
        shutil.rmtree(dst)
    shutil.copytree(TEMPLATE, dst)

    pr = case_props(spec["Ra"])
    nprocs = np if spec["N"] >= 128 else 1
    relax = spec.get("relax", RELAX)
    mapping = {
        "N": spec["N"],
        "GR": grading(spec["E"]),
        "ITERS": spec["iters"],
        "WRITEINT": spec["iters"],
        "NPROCS": nprocs,
        "RELAXP": relax["p"],
        "RELAXU": relax["U"],
        "RELAXH": relax["h"],
        "MU": repr(pr["mu"]),
        "TH": repr(TH),
        "TC": repr(TC),
    }
    fill(dst, mapping)
    os.chmod(dst / "Allrun", 0o755)

    manifest = dict(name=name, Ra=spec["Ra"], N=spec["N"], E=spec["E"],
                    nprocs=nprocs, TH=TH, TC=TC, dT=DT, L=L, Pr=PR,
                    rho0=RHO0, Cp=CP, **pr)
    (dst / "manifest.json").write_text(json.dumps(manifest, indent=2))
    return dst, nprocs


def run_case(spec, np):
    name = spec["name"]
    dst, nprocs = build_case(spec, np)
    print(f"\n=== {name}  Ra={spec['Ra']:.0e}  N={spec['N']}^2  "
          f"E={spec['E']}  procs={nprocs}"
          f"{'  warm<-' + spec['warm'] if 'warm' in spec else '  cold'} ===")
    t0 = time.time()

    if of("blockMesh", dst, "log.blockMesh"):
        print(f"  ! blockMesh failed; see {dst}/log.blockMesh")
        return False

    if "warm" in spec:
        src = CASES / spec["warm"]
        if of(f"mapFields '{src}' -consistent -sourceTime latestTime",
              dst, "log.mapFields"):
            print(f"  ! mapFields failed; see {dst}/log.mapFields")
            return False

    if nprocs > 1:
        if of("decomposePar -force", dst, "log.decomposePar"):
            print("  ! decomposePar failed"); return False
        of(f"mpirun -np {nprocs} buoyantFoam -parallel", dst, "log.buoyantFoam")
        of("reconstructPar -latestTime", dst, "log.reconstructPar")
    else:
        of("buoyantFoam", dst, "log.buoyantFoam")

    # Nu comes from the in-run wallHeatFlux functionObject (controlDict), which
    # writes postProcessing/wallHeatFlux/*/wallHeatFlux.dat at the final time.
    # Standalone `postProcess -func wallHeatFlux` aborts in OF10 post-mode
    # ("compressible turbulence model not found"), so it is not used.

    log = (dst / "log.buoyantFoam").read_text()
    conv = "PIMPLE solution converged" in log
    dt = time.time() - t0
    print(f"  {'CONVERGED' if conv else 'reached iter cap (check residuals)'}"
          f"  wall={dt:.0f}s")
    return True


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--np", type=int, default=6, help="cores for N>=128 cases")
    ap.add_argument("--only", help="run a single case by name")
    ap.add_argument("--gci", action="store_true", help="only the GCI grid set")
    ap.add_argument("--main", action="store_true", help="only the main chain")
    args = ap.parse_args()

    CASES.mkdir(exist_ok=True)
    if args.gci:
        plan = GCI
    elif args.main:
        plan = MAIN
    else:
        plan = MAIN + GCI

    if args.only:
        plan = [s for s in (MAIN + GCI) if s["name"] == args.only]
        if not plan:
            raise SystemExit(f"unknown case: {args.only}")

    ok = 0
    for spec in plan:
        # warm-start dependency must exist
        if "warm" in spec and not (CASES / spec["warm"]).exists() \
                and spec["warm"] not in [s["name"] for s in plan[:plan.index(spec)]]:
            print(f"  ! {spec['name']} needs {spec['warm']} first; run it.")
            continue
        ok += run_case(spec, args.np)
    print(f"\nDone: {ok}/{len(plan)} cases.")


if __name__ == "__main__":
    main()
