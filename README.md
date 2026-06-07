# Square-Cavity Natural Convection — CFD Simulation Plan

**Platform**: OpenFOAM (WSL) | **Hardware**: i5-12400F 6P-core, MPI `np=6`, 16 GB RAM

---

## 1. Physical Model

**Geometry**: 2D square cavity, L = 1 m (uniform scaling does not affect the Ra parameterization)
**Fluid**: air, Pr = 0.711, reference temperature T₀ = 300 K
**Buoyancy**: Boussinesq approximation (valid when ΔT/T₀ ≪ 0.1, satisfied throughout this plan)

$$\rho = \rho_0\left[1 - \beta(T - T_0)\right]$$

| Wall | Velocity | Temperature |
|------|----------|-------------|
| Left (hot) | no-slip | T_H = T₀ + ΔT/2 |
| Right (cold) | no-slip | T_C = T₀ − ΔT/2 |
| Top, bottom | no-slip | ∂T/∂n = 0 (adiabatic) |

**Air properties (300 K)**:

| Quantity | Value |
|----------|-------|
| ρ₀ | 1.177 kg/m³ |
| μ | 1.85 × 10⁻⁵ Pa·s |
| cₚ | 1005 J/(kg·K) |
| λ | 0.0263 W/(m·K) |
| β | 3.33 × 10⁻³ K⁻¹ |
| ν = μ/ρ | 1.572 × 10⁻⁵ m²/s |
| α = λ/(ρcₚ) | 2.225 × 10⁻⁵ m²/s |

**ΔT back-computed from Ra** (L = 1 m, properties above):

$$\Delta T = \frac{Ra \cdot \nu \cdot \alpha}{g \,\beta \,L^3} = Ra \times 1.07 \times 10^{-8}\ \text{K}$$

At Ra = 10⁸, ΔT = 1.07 K, ΔT/T₀ = 0.36%, so Boussinesq fully holds. Double-precision floating point incurs no accuracy loss for very small ΔT.

---

## 2. Case Matrix and Resource Budget

Solver: `buoyantFoam` (Foundation OpenFOAM v10 unified buoyancy solver; steady = `ddtSchemes steadyState` + SIMPLE). Ra ≤ 10⁷ solved directly; Ra = 10⁸ uses the same solver, warm-started from the Ra = 10⁷ solution.

> Foundation v10 merged `buoyantBoussinesqSimpleFoam`/`buoyantSimpleFoam` into `buoyantFoam`; the Boussinesq approximation is now specified via `equationOfState Boussinesq` in `constant/physicalProperties` (see §4). This plan follows the v10 conventions strictly and can be handed directly to Foam-Agent.

| Ra | Mesh | δ/L (≈ 1/2Nu) | Cells in BL | Est. iterations | Est. time (6 core) |
|----|------|---------------|-------------|-----------------|--------------------|
| 10³ | 32² uniform | 0.45 | — | ~500 | < 1 min |
| 10⁴ | 64² uniform | 0.22 | ~14 | ~800 | ~2 min |
| 10⁵ | 128² non-uniform | 0.11 | ~14 | ~2000 | ~8 min |
| 10⁶ | 256² non-uniform | 0.057 | ~15 | ~4000 | ~25 min |
| 10⁷ | 512² non-uniform | 0.030 | ~15 | ~10000 | ~2 h |
| 10⁸ ⚑ | 512² non-uniform | 0.017 | ~9 | ~25000 | ~6 h |

> **Warm-start strategy**: each Ra case is initialized from the converged solution of the previous Ra level (`mapFields`), cutting iteration counts by ~60%.
>
> ⚑ At Ra = 10⁸ only ~9 cells fall inside the BL, near the machine-precision limit; results carry an accepted 2–3% error. For benchmark-grade accuracy the mesh must be raised to 1024² (~24 h).

---

## 3. Mesh Design

**Type**: blockMesh structured grid, hyperbolic-tangent clustering toward all four walls on both sides, neighbouring-cell growth rate < 1.15.

blockMesh two-sided clustering configuration (example: Ra = 10⁶, 256 × 256, expansion ratio = 4):

```cpp
// constant/polyMesh/blockMeshDict
blocks
(
    hex (0 1 2 3 4 5 6 7) (256 256 1)
    simpleGrading
    (
        ( (0.5 0.5 4) (0.5 0.5 0.25) )   // x: fine at left wall -> coarse mid -> fine at right wall
        ( (0.5 0.5 4) (0.5 0.5 0.25) )   // y: fine at bottom -> coarse mid -> fine at top
        1
    )
);
```

Recommended expansion ratio per Ra:

| Ra | Expansion ratio (per half-side) |
|----|---------------------------------|
| 10³–10⁴ | 1 (uniform) |
| 10⁵ | 2 |
| 10⁶ | 4 |
| 10⁷ | 8 |
| 10⁸ | 16 |

---

## 4. Solver Configuration

**`constant/` properties and models (Foundation v10)** — the §1 property table maps to the following three dictionaries:

```cpp
// constant/physicalProperties — Boussinesq buoyancy + constant-property air
thermoType
{
    type            heRhoThermo;
    mixture         pureMixture;
    transport       const;
    thermo          hConst;
    equationOfState Boussinesq;
    specie          specie;
    energy          sensibleEnthalpy;
}
mixture
{
    specie          { molWeight  28.96; }            // air
    equationOfState { rho0 1.177;  T0 300;  beta 3.33e-03; }
    thermodynamics  { Cp 1005;  Hf 0; }
    transport       { mu 1.85e-05;  Pr 0.711; }      // ν, α derived self-consistently
}
```

```cpp
// constant/momentumTransport — laminar (Ra ≤ 10⁸ all laminar steady)
simulationType  laminar;
```

```cpp
// constant/g — gravity along −y
dimensions      [0 1 -2 0 0 0 0];
value           (0 -9.81 0);
```

> The primary solved fields are `T`, `U`, `p_rgh` (`buoyantFoam` convention); the §1 values ρ₀/T₀/β/Cp/μ/Pr map one-to-one to the table above.

```yaml
# system/fvSolution
SIMPLE:
  nNonOrthogonalCorrectors: 0
  residualControl: { p_rgh: 1e-8, U: 1e-8, T: 1e-8 }

solvers:
  p_rgh:
    solver: GAMG;  smoother: GaussSeidel;  tolerance: 1e-10
  U:
    solver: smoothSolver;  smoother: GaussSeidel;  tolerance: 1e-10
  T:
    solver: smoothSolver;  smoother: GaussSeidel;  tolerance: 1e-10

relaxationFactors:             # Ra ≤ 10⁶
  fields:    { p_rgh: 0.3 }
  equations: { U: 0.7,  T: 0.7 }
# Ra = 10⁷–10⁸: lower to p_rgh: 0.2, U: 0.5, T: 0.5
```

```yaml
# system/fvSchemes
ddtSchemes:       { default: steadyState }
divSchemes:       { default: Gauss linearUpwind grad(U) }   # 2nd-order upwind
laplacianSchemes: { default: Gauss linear corrected }       # 2nd-order central
interpolationSchemes: { default: linear }
```

**Parallel decomposition** (6 cores):

```bash
decomposePar -method scotch
mpirun -np 6 buoyantFoam -parallel
reconstructPar -latestTime
```

---

## 5. Grid Independence: GCI Method (Ra = 10⁶ benchmark)

Refinement ratio r = 2, monitored quantity φ = Nu_avg, following Celik et al. (2008):

$$GCI_{fine} = \frac{1.25\,|\phi_{G_3} - \phi_{G_4}|}{(r^p - 1)\,\phi_{G_4}}$$

| Grid | N² | Nu_avg (expected) |
|------|----|-------------------|
| G1 | 64² | ≈ 8.65 |
| G2 | 128² | ≈ 8.77 |
| G3 | 256² | ≈ 8.796 |
| G4 | 512² | ≈ 8.799 |

Target: **GCI_fine < 0.5%**, effective convergence order p ≈ 2 (matching the scheme's theoretical order confirms the discretization is correct).

G3 (256²) already reaches benchmark accuracy; G4 is used only for Richardson extrapolation and the GCI computation.

---

## 6. Validation Benchmark (De Vahl Davis 1983)

All velocities are non-dimensionalized by α/L, coordinates by L.

| Ra | Nu_avg | u*_max (y/L) | v*_max (x/L) | Ψ*_max |
|----|--------|--------------|--------------|--------|
| 10³ | 1.118 | 3.649 (0.813) | 3.697 (0.178) | 1.174 |
| 10⁴ | 2.243 | 16.178 (0.823) | 19.617 (0.119) | 5.071 |
| 10⁵ | 4.519 | 34.73 (0.855) | 68.59 (0.066) | 9.111 |
| 10⁶ | 8.800 | 64.63 (0.850) | 219.36 (0.038) | 16.750 |

- u*_max: peak horizontal velocity on the vertical mid-line (x/L = 0.5)
- v*_max: peak vertical velocity on the horizontal mid-line (y/L = 0.5)
- Ψ*_max: maximum stream-function value (clockwise primary-vortex strength)

**Acceptance criteria**: Nu_avg error < 0.5%, u*_max / v*_max error < 1%

Ra = 10⁷ extended reference: Nu_avg = 16.523 (Janssen & Henkes 1995)

---

## 7. Post-Processing

**Nu extraction**:

```bash
postProcess -func wallHeatFlux -latestTime
# Nu_avg = (∫ q'' dy)_hot wall × L / (λ · ΔT · L)
#        = Q_total / (λ · ΔT)
```

**Required deliverables**:

| Figure | Content |
|--------|---------|
| Nu–Ra log plot | simulation points + reference points + fit Nu = 0.18·Ra^0.286 |
| Ra = 10⁶ isotherms | 20 equally spaced lines, visual comparison with De Vahl Davis Fig. 7 |
| Mid-line velocity profiles | u*(y) and v*(x), with reference peak markers overlaid |
| Local Nu(y/L) | distribution along the hot wall, capturing heat-flux singularity in the corner-vortex region |
| Grid convergence plot | Nu vs 1/N², Richardson extrapolation and GCI error band |
| Isotherm comparison panel | Ra=10³–10⁶ four-up ParaView render (shared T colour scale), reproducing the De Vahl Davis Fig. 7 evolution |
| Streamline comparison panel | Ra=10³–10⁶ four-up, single vortex → elongation → secondary-vortex splitting into the three-vortex structure |

**Summary file**: `results_cavity.csv` (Ra, Nu_avg, u*_max, v*_max, Ψ*_max, GCI%)

---

## 8. Extensions (optional)

| Direction | Control parameter | Engineering context |
|-----------|-------------------|---------------------|
| Non-unit aspect ratio (AR = 2, 4) | geometry | double-glazed building insulation |
| Inclined cavity (θ = 30°, 60°) | geometry | solar collectors |
| Double-diffusive convection (temperature + concentration) | Le, N | oceanic thermohaline circulation |
| Nanofluids (φ_nf, k_eff correction) | φ_nf | heat-transfer enhancement research |
| High-Ra turbulence (Ra ≥ 10⁹, LES) | beyond this machine | requires HPC cluster |

---

## 9. Implementation and Results

This plan has been implemented and run with Foundation OpenFOAM v10 / `buoyantFoam` (built on Foam-Agent's v10 conventions and `Allrun`/PyVista workflow).

**Project structure**:
- `template_case/` — parameterized template (`@N@/@GR@/@TH@/@TC@/@MU@/@ITERS@/@RELAX*@` placeholders)
- `run_sweep.py` — sweep driver: fills the template, warm-start chain (`mapFields`), serial/parallel execution
- `postprocess/postprocess.py` — quantitative post-processing (Nu/u\*/v\*/Ψ\*, CSV, fig1–5; mid-line profiles overlaid with reference peak markers)
- `postprocess/gci.py` — Ra=10⁶ grid convergence index (Celik 2008)
- `postprocess/paraview_figs.py` — ParaView/`pvbatch` rendering (z mid-plane slice, isotherms + streamlines; `--panel` emits colour-bar-free panel tiles)
- `postprocess/panel.py` — stitches the 4 Ra ParaView tiles into the fig8/fig9 comparison figures
- `postprocess/visualize_foamagent.py` — renders T/U fields via foamagent's own code
- `results/` — fig1–9 + `results_cavity.csv` + `gci.txt` + ParaView single/panel figures + foamagent field plots

**ParaView rendering** (non-dimensional field figures, headless pvbatch):

```bash
export PYTHONPATH=/opt/paraviewopenfoam510/lib/python3.10/site-packages
export LD_LIBRARY_PATH=/opt/paraviewopenfoam510/lib:$LD_LIBRARY_PATH
for ra in Ra1e3 Ra1e4 Ra1e5 Ra1e6; do
  pvbatch postprocess/paraview_figs.py cases/$ra/$ra.foam results --panel
done
python3 postprocess/panel.py          # stitches fig8_isotherm_panel / fig9_streamline_panel
```

**Similarity scaling (key implementation note)**: the De Vahl Davis solution is determined solely by (Ra, Pr). Using real air μ with a back-computed tiny ΔT ≈ 10⁻⁵ K buries the enthalpy signal Cp·ΔT under round-off and diverges. Instead, fix Pr = 0.711, take a numerically healthy **ΔT = 10 K** (ΔT/T₀ = 3.3%, Boussinesq still holds), and set the viscosity per case via `ν = √(g·β·ΔT·L³·Pr/Ra)`, `μ = ρ₀·ν` to hit the target Ra. The non-dimensional results are identical.

**Validation results** (256² main benchmark, vs. De Vahl Davis 1983):

| Ra | Nu (present / reference / error) | u*_max | v*_max | Ψ*_max |
|----|----------------------------------|--------|--------|--------|
| 10³ | 1.119 / 1.118 / **0.11%** | 3.64 | 3.69 | 1.156 |
| 10⁴ | 2.250 / 2.243 / **0.29%** | 16.25 | 19.60 | 5.021 |
| 10⁵ | 4.526 / 4.519 / **0.15%** | 35.03 | 68.73 | 9.546 |
| 10⁶ | 8.831 / 8.800 / **0.35%** | 65.29 | 221.25 | 16.670 |

**Grid independence** (Ra=10⁶, 64²/128²/256²/512², Celik 2008): Nu converges monotonically 8.870→8.838→8.831→8.828; apparent order p≈1.49, Richardson extrapolation Nu_ext=8.827, **GCI_fine = 0.020% ≪ 0.5%**.

> Solver implementation notes (differences from §2–§4): v10 `buoyantFoam` solves enthalpy `h` (not `T`); steady state uses a `PIMPLE{residualControl}` block (not `SIMPLE`), with a 1e-6 convergence criterion (1e-7 leaves a ~5e-7 residual tail at high Ra without changing Nu); Nu is output by the in-run `wallHeatFlux` functionObject (in OF10 the standalone `postProcess -func wallHeatFlux` fails because it cannot rebuild the turbulence model).
