# 方腔自然对流数值仿真方案

**平台**：OpenFOAM（WSL）｜**硬件**：i5-12400F 6P-core，MPI `np=6`，16 GB RAM

---

## 1. 物理模型

**几何**：2D 正方形腔，L = 1 m（等比缩放不影响 Ra 参数化）  
**流体**：空气，Pr = 0.711，参考温度 T₀ = 300 K  
**浮力**：Boussinesq 近似（ΔT/T₀ ≪ 0.1 时成立，本方案全程满足）

$$\rho = \rho_0\left[1 - \beta(T - T_0)\right]$$

| 壁面 | 速度 | 温度 |
|------|------|------|
| 左壁（热） | no-slip | T_H = T₀ + ΔT/2 |
| 右壁（冷） | no-slip | T_C = T₀ − ΔT/2 |
| 上、下壁 | no-slip | ∂T/∂n = 0（绝热） |

**空气物性（300 K）**：

| 量 | 值 |
|----|----|
| ρ₀ | 1.177 kg/m³ |
| μ | 1.85 × 10⁻⁵ Pa·s |
| cₚ | 1005 J/(kg·K) |
| λ | 0.0263 W/(m·K) |
| β | 3.33 × 10⁻³ K⁻¹ |
| ν = μ/ρ | 1.572 × 10⁻⁵ m²/s |
| α = λ/(ρcₚ) | 2.225 × 10⁻⁵ m²/s |

**ΔT 由 Ra 反算**（L = 1 m，上表物性）：

$$\Delta T = \frac{Ra \cdot \nu \cdot \alpha}{g \,\beta \,L^3} = Ra \times 1.07 \times 10^{-8}\ \text{K}$$

Ra = 10⁸ 时 ΔT = 1.07 K，ΔT/T₀ = 0.36%，Boussinesq 完全成立。双精度浮点对极小 ΔT 无精度损失。

---

## 2. 工况矩阵与资源预算

求解器：`buoyantFoam`（Foundation OpenFOAM v10 统一浮力求解器；定常 = `ddtSchemes steadyState` + SIMPLE）。Ra ≤ 10⁷ 直接求解；Ra = 10⁸ 同求解器，从 Ra = 10⁷ 解热启动。

> Foundation v10 已将 `buoyantBoussinesqSimpleFoam`/`buoyantSimpleFoam` 合并为 `buoyantFoam`，Boussinesq 近似改由 `constant/physicalProperties` 的 `equationOfState Boussinesq` 指定（见 §4）。本方案严格按 v10 约定编写，可直接交 Foam-Agent 执行。

| Ra | 网格 | δ/L（≈ 1/2Nu） | BL 内格数 | 预估迭代 | 估计时间（6 core） |
|----|------|----------------|-----------|----------|--------------------|
| 10³ | 32² 均匀 | 0.45 | — | ~500 | < 1 min |
| 10⁴ | 64² 均匀 | 0.22 | ~14 | ~800 | ~2 min |
| 10⁵ | 128² 非均匀 | 0.11 | ~14 | ~2000 | ~8 min |
| 10⁶ | 256² 非均匀 | 0.057 | ~15 | ~4000 | ~25 min |
| 10⁷ | 512² 非均匀 | 0.030 | ~15 | ~10000 | ~2 h |
| 10⁸ ⚑ | 512² 非均匀 | 0.017 | ~9 | ~25000 | ~6 h |

> **热启动策略**：每个 Ra 工况以前一级 Ra 的收敛解作为初始场（`mapFields`），迭代数减少约 60%。
>
> ⚑ Ra = 10⁸ BL 内仅 9 格，属机器精度下限，结果接受 2–3% 误差；如需基准级精度须升至 1024²（约 24 h）。

---

## 3. 网格设计

**类型**：blockMesh 结构网格，四壁双侧双曲正切聚集，相邻格宽度比（growth rate）< 1.15。

blockMesh 双侧聚集配置（以 Ra = 10⁶，256 × 256 为例，扩展比 = 4）：

```cpp
// constant/polyMesh/blockMeshDict
blocks
(
    hex (0 1 2 3 4 5 6 7) (256 256 1)
    simpleGrading
    (
        ( (0.5 0.5 4) (0.5 0.5 0.25) )   // x：左壁细→中粗→右壁细
        ( (0.5 0.5 4) (0.5 0.5 0.25) )   // y：下壁细→中粗→上壁细
        1
    )
);
```

各 Ra 推荐扩展比：

| Ra | 扩展比（每半侧） |
|----|-----------------|
| 10³–10⁴ | 1（均匀） |
| 10⁵ | 2 |
| 10⁶ | 4 |
| 10⁷ | 8 |
| 10⁸ | 16 |

---

## 4. 求解器配置

**`constant/` 物性与模型（Foundation v10）**——§1 物性表落地为以下三个字典：

```cpp
// constant/physicalProperties —— Boussinesq 浮力 + 常物性空气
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
    specie          { molWeight  28.96; }            // 空气
    equationOfState { rho0 1.177;  T0 300;  beta 3.33e-03; }
    thermodynamics  { Cp 1005;  Hf 0; }
    transport       { mu 1.85e-05;  Pr 0.711; }      // ν、α 由此自洽导出
}
```

```cpp
// constant/momentumTransport —— 层流（Ra ≤ 10⁸ 均为层流定常）
simulationType  laminar;
```

```cpp
// constant/g —— 重力沿 −y
dimensions      [0 1 -2 0 0 0 0];
value           (0 -9.81 0);
```

> 主求解场为 `T`、`U`、`p_rgh`（`buoyantFoam` 约定）；§1 的 ρ₀/T₀/β/Cp/μ/Pr 与上表一一对应。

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
# Ra = 10⁷–10⁸：降为 p_rgh: 0.2, U: 0.5, T: 0.5
```

```yaml
# system/fvSchemes
ddtSchemes:       { default: steadyState }
divSchemes:       { default: Gauss linearUpwind grad(U) }   # 二阶迎风
laplacianSchemes: { default: Gauss linear corrected }       # 二阶中心
interpolationSchemes: { default: linear }
```

**并行分解**（6 核）：

```bash
decomposePar -method scotch
mpirun -np 6 buoyantFoam -parallel
reconstructPar -latestTime
```

---

## 5. 网格无关性：GCI 法（Ra = 10⁶ 基准）

加密比 r = 2，监测量 φ = Nu_avg，按 Celik et al. (2008) 规程：

$$GCI_{fine} = \frac{1.25\,|\phi_{G_3} - \phi_{G_4}|}{(r^p - 1)\,\phi_{G_4}}$$

| 网格 | N² | Nu_avg（预期） |
|------|----|----------------|
| G1 | 64² | ≈ 8.65 |
| G2 | 128² | ≈ 8.77 |
| G3 | 256² | ≈ 8.796 |
| G4 | 512² | ≈ 8.799 |

目标：**GCI_fine < 0.5%**，有效收敛阶 p ≈ 2（与格式理论阶数一致则格式正确）。

G3（256²）即可达 benchmark 精度，G4 仅用于 Richardson 外推与 GCI 计算。

---

## 6. 验证基准（De Vahl Davis 1983）

所有速度以 α/L 无量纲化，坐标以 L 无量纲化。

| Ra | Nu_avg | u*_max（y/L） | v*_max（x/L） | Ψ*_max |
|----|--------|---------------|---------------|--------|
| 10³ | 1.118 | 3.649（0.813） | 3.697（0.178） | 1.174 |
| 10⁴ | 2.243 | 16.178（0.823） | 19.617（0.119） | 5.071 |
| 10⁵ | 4.519 | 34.73（0.855） | 68.59（0.066） | 9.111 |
| 10⁶ | 8.800 | 64.63（0.850） | 219.36（0.038） | 16.750 |

- u*_max：水平中线（y/L = 0.5）上的水平速度极值
- v*_max：垂直中线（x/L = 0.5）上的垂直速度极值
- Ψ*_max：流函数最大值（顺时针主涡强度）

**验收标准**：Nu_avg < 0.5%，u*_max / v*_max < 1%

Ra = 10⁷ 扩展参考：Nu_avg = 16.523（Janssen & Henkes 1995）

---

## 7. 后处理

**Nu 提取**：

```bash
postProcess -func wallHeatFlux -latestTime
# Nu_avg = (∫ q'' dy)_热壁 × L / (λ · ΔT · L)
#        = Q_total / (λ · ΔT)
```

**必出成果**：

| 图表 | 内容 |
|------|------|
| Nu–Ra 对数图 | 仿真点 + 文献点 + 拟合 Nu = 0.18·Ra^0.286 |
| Ra = 10⁶ 等温线 | 20 条等间距，与 De Vahl Davis Fig. 7 目视对比 |
| 中线速度剖面 | u*(y) 与 v*(x)，叠加文献极值标注 |
| 局部 Nu(y/L) | 热壁沿高度分布，捕捉角涡区热流奇异性 |
| 网格收敛图 | Nu vs 1/N²，Richardson 外推值与 GCI 误差带 |

**汇总文件**：`results_cavity.csv`（Ra, Nu_avg, u*_max, v*_max, Ψ*_max, GCI%）

---

## 8. 延伸方向（可选）

| 方向 | 控制参数 | 工程背景 |
|------|----------|----------|
| 非等比宽高比（AR = 2, 4） | 几何 | 建筑双层玻璃隔热 |
| 倾斜腔（θ = 30°, 60°） | 几何 | 太阳能集热器 |
| 双扩散对流（温度+浓度） | Le, N | 海洋热盐环流 |
| 纳米流体（φ_nf，k_eff 修正） | φ_nf | 强化传热研究 |
| 高 Ra 湍流（Ra ≥ 10⁹，LES） | 超出本机 | 需 HPC 集群 |

---

## 9. 实现与结果

本方案已用 Foundation OpenFOAM v10 / `buoyantFoam` 实现并跑通（基于 Foam-Agent 的 v10 约定与 `Allrun`/PyVista 流程）。

**项目结构**：
- `template_case/` — 参数化模板（`@N@/@GR@/@TH@/@TC@/@MU@/@ITERS@/@RELAX*@` 占位符）
- `run_sweep.py` — 扫描驱动：填充模板、warm-start 链（`mapFields`）、串/并行执行
- `postprocess/{postprocess.py,gci.py,visualize_foamagent.py}` — 定量后处理、GCI、场图
- `results/` — 5 张图 + `results_cavity.csv` + `gci.txt` + foamagent 渲染的 T/U 场图

**相似性标度（关键实现说明）**：De Vahl Davis 解仅由 (Ra, Pr) 决定。直接用真实空气 μ + 反算极小 ΔT≈10⁻⁵ K 会使焓信号 Cp·ΔT 淹没于舍入误差而发散；故固定 Pr=0.711、取数值健康的 **ΔT=10 K**（ΔT/T₀=3.3%，Boussinesq 仍成立），按 `ν=√(g·β·ΔT·L³·Pr/Ra)`、`μ=ρ₀·ν` 逐工况设黏度命中目标 Ra。无量纲结果完全一致。

**验证结果**（256² 主基准，对照 De Vahl Davis 1983）：

| Ra | Nu（本文 / 文献 / 误差） | u*_max | v*_max | Ψ*_max |
|----|--------------------------|--------|--------|--------|
| 10³ | 1.119 / 1.118 / **0.11%** | 3.64 | 3.69 | 1.156 |
| 10⁴ | 2.250 / 2.243 / **0.29%** | 16.25 | 19.60 | 5.021 |
| 10⁵ | 4.526 / 4.519 / **0.15%** | 35.03 | 68.73 | 9.546 |
| 10⁶ | 8.831 / 8.800 / **0.35%** | 65.29 | 221.25 | 16.670 |

**网格无关性**（Ra=10⁶，64²/128²/256²/512²，Celik 2008）：Nu 单调收敛 8.870→8.838→8.831→8.828；表观阶 p≈1.49，Richardson 外推 Nu_ext=8.827，**GCI_fine = 0.020% ≪ 0.5%**。

> 求解器实现要点（与 §2–§4 的差异）：v10 `buoyantFoam` 求解焓 `h`（非 `T`），稳态用 `PIMPLE{residualControl}` 块（非 `SIMPLE`），收敛判据取 1e-6（1e-7 在高 Ra 出现 ~5e-7 残差长尾且不改变 Nu）；Nu 由随算例运行的 `wallHeatFlux` functionObject 输出（OF10 中独立 `postProcess -func wallHeatFlux` 无法重建湍流模型而报错）。