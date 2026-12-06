# Original high-Reynolds-number cases

Thomas Hoffman's case template, Python C-grid generator and initial post-processing scripts come from the team's high-Re branch (commit 71501ac). The six cases use the sharp NACA 0012 at 10 degrees, chord Reynolds number 6 million and unit freestream speed and chord. The historical runs used OpenCFD OpenFOAM v2412, SIMPLEC, original relaxation settings and 12,000 iterations. The extended, 0.50-relaxation series is a separate study.

| Directory | Closure and wall treatment | Cells | Radius | First-cell height / chord |
|---|---|---:|---:|---:|
| sst_L0 | SST, wall-resolved | 36,000 | 100c | 3.00e-6 |
| sst_L1 | SST, wall-resolved | 81,000 | 100c | 2.00e-6 |
| sst_L2 | SST, wall-resolved | 181,980 | 100c | 1.33e-6 |
| sst_domain | SST, wall-resolved | 81,000 | 200c | 2.00e-6 |
| sa_L2 | Spalart–Allmaras, wall-resolved | 181,980 | 100c | 1.33e-6 |
| sst_wf | SST, wall function | 181,980 | 100c | 4.44e-4 |

## Prepare and run

From the repository root, use Python 3 with NumPy to generate dictionaries in a new scratch directory. On a scheduler, run the mesher and solver inside your CPU allocation. Load the institution's OpenCFD OpenFOAM v2412 environment and use the MPI launcher provided with that build. Each case's decomposition uses eight ranks.

~~~~bash
repo="$PWD"
cases="$SCRATCH/naca-original"
python3 highre/prepare.py all --out "$cases"

# Select one case from the table.
cd "$cases/sst_L0"
blockMesh > log.blockMesh 2>&1 &&
checkMesh > log.checkMesh 2>&1 &&
decomposePar > log.decomposePar 2>&1 &&
mpirun -np 8 simpleFoam -parallel > log.simpleFoam 2>&1 &&
reconstructPar -latestTime > log.reconstructPar 2>&1
~~~~

Set SCRATCH to your writable work directory before starting. To prepare just one case, replace **all** with its directory name. Repeat the run commands in each prepared directory. Inspect the mesh quality report, final iteration in the solver log and the force history under postProcessing. The script refuses to overwrite an existing case directory.

## Configuration provenance and post-processing

The original branch archived one shared dictionary set and case-by-case outputs. The preparation script reconstructs the distinct inputs from the template and reported settings. It selects zero non-orthogonal correctors at 200c and one at 100c. The SA case activates SpalartAllmaras and its nuTilda field. The wall-function variant uses nutkWallFunction, kqRWallFunction and the template's omegaWallFunction with the reported first-cell height. Its individual historical patch dictionary was not archived. The residual monitor lists only the active fields.

For the original exploratory plots, after solving all six cases, run the following from their parent directory. NumPy and Matplotlib are required.

~~~~bash
cd "$cases"
python3 "$repo/highre/scripts/analysis.py"
python3 "$repo/highre/scripts/plots.py"
~~~~

These historical scripts use the final 1,000 samples and rounded experimental references. For the report's final 2,000-sample means, plateau test, GCI and figures, use the report analysis path in the top-level README.
