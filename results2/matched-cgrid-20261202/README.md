# Matched 100c C-grid runs · 2026-12-02

The mesh dictionaries come from the `high-re-v2` generator at `e6532848d22b1728c72a01c0431b270ca182548e`. All jobs use a 100-chord domain and a 0.1-chord inner band at the airfoil and in the wake. The low-Re geometry is scaled to a 0.20 m chord and retains its 0.002 m span for the existing force normalization. L0, L1 and L2 have 36,000, 81,000 and 181,980 cells.

| Case | End iteration | Pressure coupling | Production momentum convection | Pressure relaxation |
|---|---:|---|---|---:|
| `low_L1_seed` | 15,000 | SIMPLE | Limited linear | 0.15 |
| `low_L0_control`, `low_L2_control` | 25,000 | SIMPLE | Limited linear | 0.15 |
| `low_L1_A` | 25,000 | SIMPLE | Limited linear | 0.15 |
| `low_L1_B` | 25,000 | SIMPLE | Limited linear | 0.10 |
| `low_L1_C` | 25,000 | SIMPLE | Upwind | 0.15 |
| `low_L1_D` | 25,000 | SIMPLE | Upwind | 0.10 |
| `high_L1_control` | 15,000 | SIMPLEC | Linear upwind | Published settings |
| `high_L1_momentum_upwind` | 15,000 | SIMPLEC | Upwind | Published settings |

All four L1 low-Re branches restart at the same checkpoint at iteration 15,000. The results include wall diagnostics and force histories for two 2,000-iteration windows. Both regimes retain one non-orthogonal corrector. The prior low-Re blockMesh study used a 25c outer radius and a 0.75c wake half-width at its outlet, with different cell placement and counts. Inspect sampled upstream turbulence when comparing the prior and current reattachment predictions.

The separate L1 low-Re preflight showed positive volumes and acceptable skewness and non-orthogonality. OpenFOAM reported 7,900 high-aspect-ratio cells, 25,682 cells with small determinants, and 356 concave cells. The run script preserves the pinned mesh and logs these specific quality warnings. Unexpected failures abort the case.

Run `bash submit.sh` under Slurm with OpenFOAM v2312 available. Job IDs are recorded in `jobs.tsv`. The collection job bundles completed reports to the Jupyter home directory. Import the downloaded bundle with `python collect.py import <bundle.zip> <this-folder>`. Restart archives for the two upwind low-Re branches are held in the cluster run directory.
