# Final low-Re blockMesh study

NACA 0012 at Re = 130,000 and 10° incidence on the wall-resolved 25c C-grid.

[Run summary and late reattachment ranges](runs.csv)

| Case | Job | Iteration | Pressure coupling | Restart archive |
| --- | ---: | ---: | --- | --- |
| [fine_SST-LM_Tu016](fine_SST-LM_Tu016/report-12000/summary.csv) | 1416 | 12000 | SIMPLE | Saved |
| [fine_SST-LM_Tu016](fine_SST-LM_Tu016/report-15000/summary.csv) | 1429 | 15000 | SIMPLE | Saved |
| [fine_SST-LM_Tu016_SIMPLEC](fine_SST-LM_Tu016_SIMPLEC/report-15000/summary.csv) | 1430 | 15000 | SIMPLEC | Saved |
| [fine_SST_Tu016](fine_SST_Tu016/report-12000/summary.csv) | 1415 | 12000 | SIMPLE | Saved |
| [medium_SST-LM_Tu016](medium_SST-LM_Tu016/report-12000/summary.csv) | 1414 | 12000 | SIMPLE | Saved |
| [medium_SST-LM_Tu016](medium_SST-LM_Tu016/report-15000/summary.csv) | 1428 | 15000 | SIMPLE | Saved |
| [medium_SST-LM_Tu100](medium_SST-LM_Tu100/report-12000/summary.csv) | 1427 | 12000 | SIMPLE | Disk quota exceeded |
| [medium_SST_Tu016](medium_SST_Tu016/report-12000/summary.csv) | 1431 | 12000 | SIMPLE | Saved |
| [medium_SST_Tu100](medium_SST_Tu100/report-12000/summary.csv) | 1432 | 12000 | SIMPLE | Saved |

Job 1426 (medium SST-LM, 0.10%) stopped after the 11,250 checkpoint
when the project disk quota was reached. [Slurm log](medium_SST-LM_Tu010/interrupted-1426/slurm.log)

See `comparison` for figures from the matched turbulence and pressure-coupling runs.

The report folders contain wall profiles, force and residual histories, nine late
reattachment checkpoints, and setup metadata. Each report's `setup/provenance.json`
records the restart archive status and the path where available.
