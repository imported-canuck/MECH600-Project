# Final 100-chord OpenFOAM cases

The inputs here reproduce the low-Re transition study and the supplemental high-Re SST calculations. For the original high-Re model and wall-treatment comparison, see the separate `highre/` directory at the repository root.

## Run a case

Use OpenCFD OpenFOAM **v2312**, Python 3 and the MPI installation linked to OpenFOAM. Run on a Linux compute node with the requested MPI ranks and available scratch space. The allocation and module-loading commands depend on the cluster. From the repository root:

```sh
python3 cases/run_case.py list
python3 cases/run_case.py run low_L1_control "$SCRATCH/naca/low_L1_control"
```

This example runs the medium-grid SST-LM case with **four ranks**. The last argument must be a new directory. The runner copies the archived fields and dictionaries, runs blockMesh, checks the mesh, decomposes it, runs simpleFoam at the archived stage boundaries and reconstructs the requested fields. Logs and solver output stay in the work directory. The script recognises the high-aspect-ratio, small-determinant and concave-cell warnings recorded for these C-grids.

To inspect the inputs first, or run the high-Re fine-grid restarts over several allocations:

```sh
case_dir="$SCRATCH/naca/sst_L2_relax05"
python3 cases/run_case.py prepare sst_L2_relax05 "$case_dir"
python3 cases/run_case.py solve "$case_dir" --through 15000
python3 cases/run_case.py solve "$case_dir" --through 25000
python3 cases/run_case.py solve "$case_dir" --through 40000
python3 cases/run_case.py solve "$case_dir" --through 50000
```

Each high-Re command above uses **eight ranks** during the solve. A single run call performs the same stages. The solve command continues from the last completed stage. Use a new directory for a clean repeat after a failed stage. Saving the case on persistent scratch allows separate jobs to access its checkpoints.

## Case matrix

All cases use 10° incidence and a far-field radius of 100 chords. L0, L1 and L2 have 36,000, 81,000 and 181,980 cells. The meshes folder contains six archived blockMeshDict inputs. The low-Re dictionaries scale the chord to 0.20 m with a 2 mm span. The matrix.json file maps each ID to its dictionaries, mesh, MPI decomposition and iteration schedule.

| Case IDs | Setup | MPI ranks | Iterations |
|---|---|---|---|
| `sst_L0_Tu016`, `sst_L1_Tu016`, `sst_L2_Tu016` | Low-Re SST, nominal inlet Tu 0.16% | 4, 4, 7 | 12,000 |
| `low_L0_control`, `low_L1_control`, `low_L2_control` | Low-Re SST-LM, Tu 0.16% | 4, 4, 7 | 12,000 |
| `sst_L1_Tu100`, `sstlm_L1_Tu100` | Medium-grid SST and SST-LM, Tu 1.00% | 4 | 12,000 |
| `sstlm_L1_Tu010` | Additional medium-grid SST-LM, Tu 0.10% | 4 | 12,000 |
| `sst_L0_relax05`, `sst_L1_relax05`, `sst_L2_relax05` | High-Re wall-resolved SST, relaxation 0.50 | 8 | 25,000, 30,000, 50,000 |
| `sst_L1_original15k` | High-Re v2312 medium-grid control, original relaxation | 8 | 15,000 |
| `sst_L1_relax04` | High-Re medium-grid 0.40 relaxation control | 8 | 25,000 |

The low-Re cases start from uniform fields at Reynolds number 130,000. They use SIMPLE, pressure relaxation 0.70 and transport-equation relaxation 0.50. Iterations 1–500 use the archived upwind startup scheme. The remaining 11,500 use the final limited-linear schemes. Reconstructed fields at 10,000, 11,000 and 12,000 are available for estimating reattachment movement. Force histories, wall shear, wall units and the upstream turbulence probes are specified in system/controlDict.

The high-Re cases use SIMPLEC at Reynolds number six million and retain bounded linear-upwind convection throughout. Each accepted series starts at zero. At its restart boundaries the runner reconstructs the complete end field and decomposes that field for the next segment. For the matched L1 comparison, run sst_L1_original15k and stop sst_L1_relax05 at 15,000 using the --through option. The 0.40 run starts from zero. Histories are under postProcessing/forceCoeffs/, separated by starting iteration. MPI implementation, rank layout and solver version can affect the last digits.
