# Slurm submissions · December 2, 2026

## Retry

Cluster directory is `~/mech600-matched-20261202-retry/`. The collector writes `~/mech600-matched-20261202-retry-reports.zip`. The local import destination is this results folder.

| Job | Case | Coupling | Limit |
|---:|---|---|---:|
| 1905 | Low-Re L1 shared run to 15,000 | SIMPLE | 1:15 |
| 1906 | Low-Re L0 control to 25,000 | SIMPLE | 1:45 |
| 1907 | Low-Re L2 control to 25,000 | SIMPLE | 2:45 |
| 1908 | Low-Re L1 A control | SIMPLE | 1:30 |
| 1909 | Low-Re L1 B pressure relaxation 0.10 | SIMPLE | 1:30 |
| 1910 | Low-Re L1 C momentum upwind | SIMPLE | 1:30 |
| 1911 | Low-Re L1 D momentum upwind and pressure relaxation 0.10 | SIMPLE | 1:30 |
| 1912 | High-Re L1 SST control to 15,000 | SIMPLEC | 1:45 |
| 1913 | High-Re L1 SST momentum upwind to 15,000 | SIMPLEC | 1:45 |
| 1914 | Collection after all solver jobs | — | 0:10 |

All low-Re L1 variants extend the same 15,000-iteration seed to 25,000. The retry keeps the exact pinned C-grid and dictionaries from the morning run. Each job builds and checks its report archive on node-local storage and publishes only the compressed diagnostics and selected restart checkpoints. Collection uses the verified per-case archives.

## Morning outcomes

The seed job (1885) reached 15,000 but hit the home quota while saving its checkpoint. The L1 variants (1887–1890) never started because the seed job failed. The low-Re L0 and L2 controls (1886, 1859) and high-Re L1 pair (1864, 1865) reached their iteration limits but failed during report output. Collection job 1891 failed and produced no final ZIP. See the retained morning diagnostics in `recovery/`.

## Storage recovery

Eight older project archives in Downloads matched their server copies by SHA-256. The redundant home copies were removed, freeing about 398 MiB. The two old scratch cases were downloaded together to `C:\Users\cagri\Downloads\mech600-old-scratch-20261202.tar.gz`, verified by SHA-256 and archive listing, then removed from scratch. The measured scratch usage fell from 10,240 to 9,921 MiB. The morning diagnostics archive stays in `recovery/`.

## Post-processing recovery and current jobs

The jobs in the retry table above are historical. The post-processing error and surviving data are documented in [recovery/retry-1914/RECOVERY.md](recovery/retry-1914/RECOVERY.md). The current solver jobs are 1915–1922 and the current collector is 1923. The four L1 branches reused the verified job 1905 checkpoint. The recovered coarse-grid figures are in [recovery/morning-L0/RECOVERY.md](recovery/morning-L0/RECOVERY.md).
