# Finite-difference and Monte Carlo pressure modelling in geological structures

MATLAB scripts for two-dimensional scalar pressure-field forward modelling in synthetic stratigraphic, graben, horst, anticline and syncline geometries. The repository documents the supplied implementations, including differences between their numerical formulations. It is not a full tensor-elasticity or pore-pressure simulator.

## Repository contents

| Script | Original file | Method |
|---|---|---|
| `stratigraphic_fdm.m` | `Modelo_Estratigraficos_Diferencas_Finitas(1).m` | FDM only |
| `graben.m` | `graben_teste_7(1).m` | FDM and MC |
| `horst.m` | `horst_teste_5(1).m` | FDM and MC |
| `anticline.m` | `anticlinal_teste_8(1).m` | FDM and MC |
| `syncline.m` | `sinclinal_teste_6(1).m` | FDM and MC |
| `requirements.txt` | — | MATLAB environment requirements |
| `check_dependencies.m` | — | Optional static dependency inspection |

The five modelling scripts have been renamed for convenient execution; their contents are unchanged.

## 1. Computational domain and physical inputs

All scripts construct a Cartesian x–z grid covering 0–1000 m in both directions, with dx = dz = h = 10 m (101 × 101 nodes). Depth increases downward. Logical masks identify target nodes and prescribed exterior or boundary nodes. The synthetic density parameters are rho1 = 700, rho2 = 3000, rho3 = 5000 and rho4 = 7000 kg/m³; gravitational acceleration is 9.81 m/s².

Prescribed pressures follow $P=\rho gz$ in each assigned region. This is a piecewise reference prescription, not an integrated overburden calculation for variable density. Pressure is calculated in Pa; selected plots use MPa (divide by 10^6).

## 2. Mathematical formulation

The implemented scalar problem consists of a harmonic field L and a Poisson correction Q:

$$\nabla^2 L=0,\qquad \nabla^2 Q=f,\qquad U=L+\beta Q.$$

For Dirichlet boundaries, L equals the prescribed reference pressure and Q equals zero. The default empirical weight is beta = 0.15. The source is the mixed derivative of the harmonic field:

$$f_{j,i}=\frac{L_{j+1,i+1}-L_{j+1,i-1}-L_{j-1,i+1}+L_{j-1,i-1}}{4\Delta x\Delta z}.$$

This gives the unclipped composition $\nabla^2 U=\beta f$. The mixed derivative and beta are inherited modelling choices; their equivalence to a physically derived Beltrami–Michell source has not been established.

### Finite differences

The five-point stencil for a square grid is

$$\frac{U_{j+1,i}+U_{j-1,i}+U_{j,i+1}+U_{j,i-1}-4U_{j,i}}{h^2}=f_{j,i}.$$

The stratigraphic, graben and horst scripts use Jacobi iterations with the previous iterate for all neighbours. The stopping criterion is maximum absolute iterate change below 1e-6 Pa, with at most 30,000 iterations. This criterion is not the same as a PDE residual tolerance.

The anticline and syncline scripts use red-black successive over-relaxation (SOR), omega = 1.7, with the maximum absolute stencil defect (h² times the discrete PDE residual) below 1e-6 Pa and a 30,000-iteration limit. They explicitly check the final stencil defect and prescribed boundary values. Reflected edges, where enabled, replace a neighbour by the current node.

### Monte Carlo

Four equiprobable nearest-neighbour directions are sampled using `randi`. A walk terminates upon reaching a prescribed exterior node; the harmonic estimate is the mean terminal pressure. For a fixed source and homogeneous Dirichlet correction, the discrete random-walk representation is

$$L(s)=E[b(S_\tau)],\qquad Q(s)=E[-(h^2/4)\sum_{k=0}^{\tau-1} f(S_k)].$$

Here b denotes prescribed boundary pressure, tau is the absorption step, and the source is accumulated before each step, including the starting node. The final sample is terminal pressure plus beta times the accumulated correction when the two are evaluated on the same walk. All four MC scripts use 200 walks per target node and `rng(42,'twister')`. Anticline and syncline vectorize active walks and estimate the standard error of the combined samples directly, retaining the covariance between components.

## 3. Model-specific implementations

### Stratigraphic reference

- Rectangular body defined by MATLAB indices i=31:71, j=46:71 (x=300–700 m, z=450–700 m).
- Boundary nodes belong to the rectangle; the unknown interior excludes the outermost row and column on each side (39 × 24 = 936 nodes).
- Horizontal reference interfaces use j3=j1−1 and j4=j3−5.
- Jacobi Laplace solution, mixed derivative on all interior nodes, Jacobi Poisson correction and final composition in `P_final`.
- Negative final values are clipped to zero. No MC, metrics, plots or automatic file export are implemented in this supplied script.

### Graben

- Horizontal top at 450 m; trapezoidal depressed base reaches 700 m.
- Centre x=500 m, central half-width 150 m, total half-width 300 m; linear ramps connect the central base to the top.
- Upper layers use H3=0, H4=50 m and a half-cell separation safeguard (5 m). Interfaces are interpolated onto the grid with `interp1`.
- Strict interior mask; exterior pressure fixed. `circshift` identifies the four-neighbour core where the mixed derivative is computed; the source remains zero elsewhere.
- Jacobi Laplace and Poisson solutions; MC harmonic estimate followed by independent final MC walks using the **FDM-derived source**. The final MC estimate includes both terminal pressure and source contribution.
- `P_MC_Poisson` is initialized but not populated as a separate correction estimate. Do not use it to reconstruct the final field.
- Initial harmonic walks have no explicit step cap; final walks abort when exceeding the configured 100,000-step limit. No clipping of the final fields.
- Prints final stencil defect, maximum absolute error, RMSE, mean relative error and Pearson R; exports standard error of the final MC estimate in the saved data where included by the script.

### Horst

- Trapezoidal uplift with horizontal base at 700 m and central top at 450 m; centre and widths match the graben.
- Upper interfaces follow the uplift, using H3=0, H4=50 m and the 5 m separation safeguard.
- Same strict interior and four-neighbour core construction as graben.
- Jacobi and MC harmonic solutions; **separate mixed-derivative sources** are computed from the FDM and MC harmonic fields. Separate Poisson solutions are then composed.
- Walks are limited to 100,000 steps; the harmonic loop can substitute the current reference value at the cap, and the Poisson loop can retain a truncated sum.
- Both final fields are clipped at zero. Thus the comparison is not a strictly identical fixed-source PDE solver benchmark.
- Reports MAE, RMSE, maximum absolute error, mean relative error, global relative L2 error and Pearson R on finite paired interior values.

### Anticline

- Gaussian uplift: top = 700 − 250 exp(−(x−500)²/200²) m; base is the maximum sampled top depth. Two overlying curved interfaces are also generated.
- Default lateral closure retains columns with at least 20% of maximum structural relief (`fechamento_lateral=true`, `fracao_relevo_minimo=0.20`). This changes the solved domain, not just the plot.
- Default `tipo_contorno='dirichlet_paulo'` prescribes all exterior neighbours. Optional `misto_neumann_topo` reflects top edges and absorbs at the base; its boundary-classification assertion may reject unclassified lateral edges when closure is enabled. Treat this as a separate experimental configuration.
- Explicit neighbour map and fixed mask; no previously estimated MC node becomes a boundary.
- Red-black SOR; mixed derivative on all unknown nodes using the FDM harmonic field (reflected extension in the optional mixed mode).
- Shared fixed source for FDM and MC; joint terminal/source sampling; abort on the 100,000-step guard; no clipping.
- Computes first derivatives, stage-wise metrics, standard errors, mean walk lengths, stencil and boundary checks, and multiple full-domain and target-only plots.

### Syncline

- Gaussian depression: base = 500 + 250 exp(−(x−500)²/200²) m; top of target is the minimum sampled base depth.
- Upper interfaces preserve the original coincident interfaces; the rho3 layer has zero thickness.
- Explicit fixed target mask and external-neighbour boundary. All edges leaving the target are absorbing (Dirichlet); no active reflection, despite a legacy section heading referring to Neumann conditions.
- Red-black SOR, shared FDM-derived mixed source on all unknown nodes, joint MC terminal/source sampling, standard errors and mean walk lengths.
- Aborts on the 100,000-step guard; no clipping. Checks final stencil and prescribed boundary values.

## 4. Workflow

1. Initialize grid, physical parameters and random seed where applicable.
2. Generate geological interfaces and target masks.
3. Prescribe exterior reference pressure.
4. Solve the harmonic problem by FDM and, where implemented, MC.
5. Compute mixed derivatives and solve the Poisson correction.
6. Compose final fields using beta.
7. Compare matching interior nodes where MC is available.
8. Visualize and export results where implemented.

## 5. Installation and execution

Install MATLAB R2016b or later (minimum stated by the supplied scripts for local functions in scripts). No additional toolbox or external helper file was identified by static inspection. See `requirements.txt`. The exact minimum release and runtime compatibility have not been tested.

Download or clone the repository, open MATLAB and set its Current Folder to the repository root. Run one script at a time:

```matlab
stratigraphic_fdm
graben
horst
anticline
syncline
```

Each script starts with `clear; clc; close all;`. Run and inspect or save each result before starting another script. Graben and horst write some identically named figure files to the current directory; run them in separate working directories to avoid overwriting. For example, from the repository root:

```matlab
root = pwd;
addpath(root);
mkdir('run_graben');
cd('run_graben');
graben
```

Use the MATLAB Current Folder controls to return to the repository root after each run. Do not rely on the `root` workspace variable surviving `clear`. The scripts require write permission for outputs. Change parameters in the configuration sections before executing; keep dx=dz for the implemented stencil and walk.

## 6. Evaluation metrics

Let e = MC − FDM at paired target nodes, and n be the number of pairs.

- MAE = mean(abs(e)).
- RMSE = sqrt(mean(e²)).
- Maximum absolute error = max(abs(e)).
- Mean absolute percentage error = 100 mean(abs(e/FDM)); graben and horst protect the denominator with eps, whereas anticline and syncline exclude near-zero reference values according to their local metric function.
- Global relative L2 error (horst) = 100 norm(e)/max(norm(FDM),eps).
- Pearson R is computed with `corrcoef`; it is not R².
- MC standard error = sample standard deviation / sqrt(number of walks).

Graben does not explicitly calculate MAE; the stratigraphic script does not calculate solver comparison metrics. Anticline and syncline compare Laplace, Poisson correction and final fields separately. Errors are reported in Pa unless converted to MPa for plots. A high correlation does not establish physical validity.

## 7. Outputs

| Model | Output location and files |
|---|---|
| Stratigraphic | Workspace arrays `P_rb`, `P_ini`, `P_rf`, `P_fonte`, `P_ri`, `P_final` |
| Graben | Current directory: `resultados_modelagem_graben.mat`, numbered PNG/PDF figures |
| Horst | Current directory: `resultados_modelagem_horst.mat`, numbered PNG/PDF figures and named article panels |
| Anticline | `ANTICLINAL_CAMPO_INTERNO_PADRAO_GRABEN/`: `ANTICLINAL_resultados.mat`, `metricas_MC_DF.csv`, `metricas_finais_anticlinal.csv`, `resumo_execucao.txt`, PNG/PDF figures including `FIGURA_4_ANTICLINAL_FINAL.png` |
| Syncline | `resultados_sinclinal_referencia_MC_verificada/`: `SINCLINAL_resultados.mat`, `metricas_MC_DF.csv`, `resumo_execucao.txt`, PNG/PDF figures including `FIGURA_5_SINCLINAL_FINAL.png` |

Plots include geometry, pressure fields, mixed source, Poisson correction, signed MC–FDM differences and correlation scatter plots as implemented in each script. Anticline and syncline additionally visualize MC standard error. PNG exports use 300 dpi. No external input dataset is required.

## 8. Reproducibility and limitations

The repository contains synthetic models, not measured reservoir data. The code was inspected statically; no MATLAB execution or independent numerical verification was performed during documentation. No numerical result is claimed here. Re-run all scripts before publishing article tables.

The implementations differ in source support, solver stopping criteria, boundary geometry, clipping and walk termination. In particular, horst uses distinct sources and the stratigraphic script lacks MC. A harmonized comparison should use identical source, domain, boundary conditions and discrete operator for both solvers. Analytical benchmarks, grid refinement, repeated seeds, walk-count convergence and runtime comparisons remain recommended validation experiments, not completed experiments documented here. Dirichlet/Neumann choices alone do not establish hydraulic permeability.

## 9. Credits and citation

The supplied scripts credit Ingrid Girard Sanches for finite-difference formulation and MC/FDM adaptation. The graben header also credits Paulo Xavier for the original Monte Carlo implementation and Fernando Andrade for random-walk functions; the syncline and anticline headers acknowledge reference geometries associated with Paulo. Original comments are retained.

Manuscript citation, DOI, final author list and repository release information should be added after confirmation. No license is assigned here: the rights holders should approve a license before public redistribution.
