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

### 1. High-Performance Solvers
* **Graph-Theory-Free Tree Solver**: Solves tree-shaped networks using pure linear algebra ($A \mathbf{G} = \mathbf{q}$ and $A^T \mathbf{P} = \Delta \mathbf{p}$). Bypasses complex graph traversal (BFS/DFS), achieving $O(N)$ solve times for radial networks.
* **Robust SIMPLE Algorithm for Meshed Networks**: Implements the Semi-Implicit Method for Pressure-Linked Equations to handle redundant paths and flow reversals. 
  * *Algorithmic Optimization*: Features an **exact analytical momentum update** ($G = \text{sign}(\Delta P)\sqrt{|\Delta P|/F}$) that eliminates inner-loop iterations, drastically reducing computational overhead and ensuring unconditional stability.

### 2. Constraint-Based Pipe Sizing Engine
Automatically selects optimal commercial pipe diameters based on:
* Maximum velocity constraints ($v \le 1.5$ m/s) to minimize erosion and noise.
* Minimum nodal pressure constraints ($p \ge 2.5$ bar) to prevent water flash-boiling/cavitation at high temperatures ($115^\circ$C).
* Substation pressure drop requirements ($\Delta p \ge 2.0$ bar) for control valve authority.

### 3. Thermal Decay & Mixing Model
Simulates temperature distribution using exponential heat-loss models coupled with mass-weighted nodal mixing. Naturally handles flow reversals and multi-source mixing in looped configurations without explicit path-tracking.

### 4. System-Level Energy Profiling
Parametrizes thermal demand against external temperature profiles (e.g., sinusoidal annual weather models) to generate **Annual Duration Curves**, enabling the calculation of equivalent full-load hours and overall system thermal losses.

##  Key Results & Business Impact (Case Study)
Based on a 14-node, 29-branch network with a design load of **114 MW**:
* **Topology Optimization**: Introducing 3 redundancy loops (meshed network) reduced the required pump head from **3.50 bar to 2.91 bar**, yielding a **~16% reduction in hydraulic pumping power** (saving significant operational electricity costs).
* **Part-Load Efficiency**: Verified the square-law affinity at 25% part-load; friction losses drop exactly by a factor of $0.25^2 = 0.0625$.
* **Thermal Integrity**: Validated that even at 25% part-load (where flow velocity is low and residence time is high), the supply temperature at the most disadvantaged node remains above $99^\circ$C, well within operational safety margins.

##  Mathematical Core
The steady-state system is governed by:
1. **Mass Conservation (KCL)**: $\mathbf{A} \mathbf{G} = \mathbf{q}$
2. **Momentum Equation (KVL)**: $\Delta p_b = F_b G_b |G_b|$ (Darcy-Weisbach + minor losses)
3. **Energy Equation**: $T_{out} = T_{gnd} + (T_{in} - T_{gnd}) \exp\left(-\frac{U L}{\dot{m} c_p}\right)$

##  Repository Structure
```text
├── src/
│   ├── scenario1_tree.m           # Linear algebra solver for radial networks
│   ├── scenario23_loop.m          # SIMPLE solver for meshed networks
│   ├── temperature_scenario23.m   # Coupled thermal-hydraulic model
│   └── annual_duration_curve.m    # Weather-parametrized energy profiling
├── analysis/
│   ├── relaxation_study.m         # Numerical robustness & tuning study
│   └── make_report_figures.m      # Publication-grade data visualization
├── validation/
│   ├── verify_scenario1.m         # Mass/Energy balance assertions
│   ├── verify_scenario23.m        # Convergence & constraint assertions
│   └── compare_pressure.m         # Topological impact analysis
└── README.md