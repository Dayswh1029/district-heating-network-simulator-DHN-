# DHN-Sim: District Heating Network Hydraulic & Thermal Simulator

[![MATLAB](https://img.shields.io/badge/MATLAB-R2020b+-blue.svg)](https://www.mathworks.com/products/matlab.html)
[![License](https://img.shields.io/badge/license-MIT-green.svg)](./LICENSE)

A robust, high-performance steady-state simulator for District Heating Networks (DHN). Designed to evaluate hydraulic performance, thermal decay, and system-level energy efficiency across varying topologies (tree vs. meshed/loop) and part-load operating conditions.

##  Project Motivation
In modern district heating systems, transitioning from traditional tree-shaped topologies to meshed (looped) networks improves reliability but complicates hydraulic balancing. This project provides a lightweight, dependency-free simulation engine to:
1. **Size infrastructure** based on strict engineering constraints (velocity limits, pressure bounds, cavitation prevention).
2. **Evaluate topological upgrades** (e.g., adding redundancy loops) and quantify their impact on pumping power and operational costs.
3. **Profile annual energy consumption** using parametric weather-driven demand models.

##  Key Engineering Features

##  Numerical Method: SIMPLE with Exact Momentum Update

The meshed network yields a nonlinear system coupling mass conservation (KCL)
and a quadratic momentum law (KVL):

    A·G = q                      mass conservation at nodes
    Δp_b = F_b·G_b·|G_b|         momentum (Darcy–Weisbach + minor losses)

It is solved with a SIMPLE-type pressure-correction scheme, accelerated by an
exact analytical momentum update:

1. **Momentum (exact)**      G* = sign(Aᵀ·P)·√(|Aᵀ·P|/F);   G ← aG·G* + (1−aG)·G
2. **Mass residual**         r = A·G − q
3. **Pressure correction**   solve H·P′ = −r,   H = A·diag(1/R)·Aᵀ,   R = F·|G|
4. **Flow correction**       G′ = (1/R)·(Aᵀ·P′)
5. **Under-relaxed update**  P ← P + ap·P′ ;   G ← G + aG·G′
6. **Convergence test**      max|G′|, max|P′| < tol  and  max|r| < 1e-7

```text
 init G,P ─> momentum exact update ─> mass residual r
      ^                                     │
      │           converged? <── update P,G (under-relax) <── solve H·P' = -r
      └───────── no ─────────┘
```
**Design choices worth noting:**
* The closed-form momentum update replaces the classical inner iteration,
  removing a marginally-convergent fixed-point loop and making **full
  relaxation (ap = aG = 1) stable** for this network.
* A **divergence guard** aborts blown-up runs immediately (fail-fast), so the
  solver never silently returns non-physical results.
* The under-relaxation sensitivity study (`analysis/relaxation_study.m`) shows
  every factor pair converges to the **same fixed point** (pump head 2.908 bar,
  max|ΔG| ≤ 1e-10) — relaxation affects only the convergence rate, which acts
  as a built-in robustness verification of the solver.

### 1. High-Performance Solvers
* **Graph-Theory-Free Tree Solver**: Solves tree-shaped networks using pure linear algebra (A·G = q and Aᵀ·P = Δp). Bypasses complex graph traversal (BFS/DFS), achieving O(N) solve times for radial networks.
* **Robust SIMPLE Algorithm for Meshed Networks**: Implements the Semi-Implicit Method for Pressure-Linked Equations to handle redundant paths and flow reversals.
  * *Algorithmic Optimization*: Features an **exact analytical momentum update** (G = sign(ΔP)·√(|ΔP|/F)) that eliminates inner-loop iterations, drastically reducing computational overhead and ensuring unconditional stability.

### 2. Constraint-Based Pipe Sizing Engine
Automatically selects optimal commercial pipe diameters based on:
* Maximum velocity constraints (v ≤ 1.5 m/s) to minimize erosion and noise.
* Minimum nodal pressure constraints (p ≥ 2.5 bar) to prevent water flash-boiling/cavitation at high temperatures (115 °C).
* Substation pressure drop requirements (Δp_user ≥ 2.0 bar) for control valve authority.

### 3. Thermal Decay & Mixing Model
Simulates temperature distribution using exponential heat-loss models coupled with mass-weighted nodal mixing. Naturally handles flow reversals and multi-source mixing in looped configurations without explicit path-tracking:
* T_out = T_gnd + (T_in − T_gnd)·exp(−U·L/(ṁ·c_p))

### 4. System-Level Energy Profiling
Parametrizes thermal demand against external temperature profiles (e.g., sinusoidal annual weather models) to generate **Annual Duration Curves**, enabling the calculation of equivalent full-load hours and overall system thermal losses.

##  Key Results & Business Impact (Case Study)
Based on a 14-user, 29-branch network with a design load of **114 MW**:
* **Topology Optimization**: Introducing 3 redundancy loops (meshed network) reduced the required pump head from **3.50 bar to 2.91 bar**, yielding a **~16% reduction in hydraulic pumping power** (direct operational electricity savings).
* **Part-Load Affinity**: Verified the square-law at 25% part-load; friction losses drop exactly by a factor of 0.25² = 0.0625.
* **Thermal Integrity**: Validated that even at 25% part-load (low velocity, high residence time), the supply temperature at the most disadvantaged node remains above 99 °C, well within operational safety margins.
* **Solver Robustness**: Mass and momentum residuals converge to ~1e-11 / ~1e-10; a dedicated under-relaxation sensitivity study confirms the fixed point is independent of relaxation factors.

##  Repository Structure
```text
├── src/
│   ├── scenario1_tree.m            # Linear algebra solver for radial networks
│   ├── scenario23_loop.m           # SIMPLE solver for meshed networks
│   ├── temperature_scenario23.m    # Coupled thermal-hydraulic model
│   └── annual_duration_curve.m     # Weather-parametrized energy profiling
├── analysis/
│   ├── relaxation_study.m          # Numerical robustness & tuning study
│   └── make_report_figures.m       # Publication-grade data visualization
├── validation/
│   ├── verify_scenario1.m          # Mass/energy balance assertions
│   ├── verify_scenario23.m         # Convergence & constraint assertions
│   └── compare_pressure.m          # Topological impact analysis
├── .gitattributes                  # Force GitHub language = MATLAB
├── .gitignore                      # Exclude *.mat, *.png, *.asv
├── LICENSE
└── README.md
```

```

##  Future Roadmap
* [ ] **Transient Solver**: Method of Characteristics (MOC) for water-hammer and pump-trip analysis.
* [ ] **Pump Curve Integration**: Real pump affinity laws + VFD control logic.
* [ ] **Optimization Module**: GA / PSO multi-objective pipe sizing (CAPEX vs. OPEX).
* [ ] **Real-World Data**: ERA5 meteorological ingestion for hourly demand profiling.

##  License
Distributed under the MIT License.