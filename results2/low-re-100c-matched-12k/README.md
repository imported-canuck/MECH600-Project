# Low-Re 100c matched runs

Six OpenFOAM v2312 cases at chord Reynolds number 130,000 and 10 degrees, run on the 100-chord C-grid family through iteration 12,000. The cases used SIMPLE, a 500-iteration upwind startup, and the limited-linear production scheme. Pressure relaxation was 0.7 and the transported equations used 0.5.

- [runs.csv](runs.csv) indexes each case and its reattachment, force, and runtime diagnostics. Nominal turbulence intensity and probe turbulence intensity are reported separately.
- The per-case report folders hold the convergence histories, wall data, reattachment histories, and input dictionaries. Each compressed checkpoint holds the reconstructed 12,000-iteration fields, mesh, and setup.
- [slurm-accounting.psv](slurm-accounting.psv) records the scheduler outcome. The force plateau flag in runs.csv records the independent force-history check.
- The three SST-LM runs at nominal 0.16% are in [the earlier 100c batch](../sst-lm-100c-relax07-05-12k/).

The cluster download SHA-256 was `bc41f7afb57efbf4fbae8373ff2d9ba1fed351d68e64be025cb4a35b07a65860`.
