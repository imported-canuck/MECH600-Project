# NACA 0012 · OpenFOAM verification and validation

MECH 501/600, McGill University — Cagri Arslan and Thomas Hoffman.

At 10° incidence, we compare steady RANS loads with Ladson's tripped-airfoil measurements at a chord Reynolds number of six million. At 130,000, we compare pressure recovery and reattachment predicted by SST and SST-LM with Hata's measurements.

| To reproduce | Entry point | Requirements |
|---|---|---|
| Original high-Re SST, SA, wall-function and domain tests | [Original high-Re cases](highre/README.md) | OpenCFD OpenFOAM v2412, MPI, Python and NumPy |
| Extended high-Re SST, relaxation controls and low-Re transition cases | [100-chord case recipes](cases/README.md) | OpenCFD OpenFOAM v2312, MPI and Python |
| Final report figures and graphical abstract | [Plotting guide](plotting/README.md) | Git, Python 3.10+ and the plotting requirements |

## Prepare a case and run it

Start at the repository root. For a simulation, load the indicated OpenFOAM release and matching MPI on a Linux compute allocation. Set `SCRATCH` to a writable directory with space for the mesh, processor fields and reconstructed fields. For a four-rank medium-grid SST-LM case at nominal inlet turbulence 0.16%:

~~~sh
python3 cases/run_case.py list
python3 cases/run_case.py run low_L1_control "$SCRATCH/naca/low_L1_control"
~~~

Use `prepare` in place of `run` to inspect the complete `0/`, `constant/` and `system/` setup before solving. To submit the same case under Slurm, load the v2312 environment and issue:

~~~sh
sbatch --ntasks=4 --time=03:00:00 --mem=8G slurm/run.sbatch low_L1_control
~~~

Add your site's account or partition flags when required. Use the ranks printed by `list`, including seven for the low-Re fine grid and eight for the extended high-Re series. The example time and memory request is for the medium low-Re case. The case guide includes staged restart commands. To prepare an original v2412 case, run the command below, then follow the mesh, solve and reconstruct commands in the [original high-Re guide](highre/README.md).

~~~sh
python3 highre/prepare.py sst_L0 --out "$SCRATCH/naca-original"
~~~

## Measure a new solution

Install the analysis dependencies with `python3 -m pip install -r plotting/requirements.txt`. The low-Re wall command reads the latest reconstructed ASCII fields and exports signed skin friction, pressure coefficient and wall units per face. It prints the interpolated suction-side separation and reattachment positions.

~~~sh
python3 analysis/measure.py wall "$SCRATCH/naca/low_L1_control" --csv analysis-results/low_L1_wall.csv
python3 analysis/analyze.py "$SCRATCH/naca/low_L1_control" --window 4000 --out analysis-results/low_L1_control
~~~

For high-Re forces, run the following after solving the extended cases. The first command reports the final 2,000-iteration means and the plateau ratio for each force. The second checks two consecutive 2,000-iteration windows per grid and computes observed order, Richardson extrapolation and fine-grid GCI. Supply the grids in coarse, medium, fine order.

~~~sh
python3 analysis/measure.py forces "$SCRATCH/naca/sst_L1_relax05"
python3 analysis/measure.py gci "$SCRATCH/naca/sst_L0_relax05" "$SCRATCH/naca/sst_L1_relax05" "$SCRATCH/naca/sst_L2_relax05"
~~~

## Render the submitted figures

~~~sh
python3 -m pip install -r plotting/requirements.txt
python3 plotting/reproduce.py
~~~

This recreates the graphical abstract and Figures 1–7 in `figs/`. It reads experimental tables from `data/reference/` and retrieves the recorded numerical inputs from the local `figure-inputs-v1` Git tag. The [plotting guide](plotting/README.md) documents the inputs, their sources and the extraction scripts. Generated figures, plotting caches, solver outputs and scheduler logs are ignored.

## Version history

Thomas's original high-Re setup and post-processing are preserved in the `high-re-v2` history. Cagri's low-Re study, extended high-Re runs and report reproducibility work are in `low-re`. The `submission-v1` tag identifies the integrated submission. After extracting the hand-in ZIP, open the directory containing this README and run:

~~~sh
git status --short
git log --graph --oneline --decorate --all
git shortlog -sne submission-v1
~~~
