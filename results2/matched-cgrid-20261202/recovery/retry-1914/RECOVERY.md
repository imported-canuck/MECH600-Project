# Report recovery and resubmission · December 2, 2026

The second batch reached the planned solver endpoints on the seed, both low-Re grid controls, and the high-Re pair. The analyzer aborted because the `contrasts` configuration was an empty list, while the analyzer expects a mapping. The four low-Re branches were cancelled by their dependency on the seed job's exit status. The seed archive had already been written.

## Recovered 15,000-iteration L1 seed

The corrected analyzer successfully processed the reconstructed seed checkpoint from job 1905. Its upper surface had a broad negative wall-shear interval from (x/c=0.00029) to (0.84261). The automatic leading-edge metric leaves separation and reattachment blank for this profile. At (x/c=0.08), the interpolated signed (C_f=-0.00765). This is the common starting field for the four variants. The saved seed contains one wall profile and no force history.

See `test-report/summary.csv`, `test-report/low_L1_seed_surface.csv`, and `test-report/low_surface.png`. The first attempt's coarse-grid evidence is in the sibling `morning-L0/` directory.

## Jobs after the reporting fix

| Job | Case |
|---:|---|
| 1915 | Low-Re L0 control |
| 1916 | Low-Re L2 control |
| 1917–1920 | Low-Re L1 A–D, using the verified seed from job 1905 |
| 1921–1922 | High-Re L1 SST control and momentum-upwind pair |
| 1923 | Collection after all eight solves |

The updated runner saves each reconstructed final checkpoint and the force and solver logs before running the analyzer. It publishes its report ZIP only after verification. If post-processing fails again, the final fields remain in the run's cluster `checkpoints/` directory and any surviving report data are sent to `spool-recovery/`.
