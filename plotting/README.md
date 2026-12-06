# Reproduce the report figures

From the repository root, with Git and Python 3.10 or newer:

```sh
python -m pip install -r plotting/requirements.txt
python plotting/reproduce.py
```

The second command reads the submitted plotting inputs from the local Git tag `figure-inputs-v1` into `plotting/cache/` and writes the graphical abstract and Figures 1–7 to `figs/`. It works offline after installing the Python dependencies. It refreshes the cached inputs each time. To use data processed from a repeat run, use `python plotting/reproduce.py --from-cache`.

| Report figure | Script | Input used |
|---|---|---|
| Graphical abstract | `plot_graphical_abstract.py` | Original and extended high-Re force errors; both low-Re closures at nominal 0.16% |
| 1. Mesh | `plot_highre_mesh.py` | L0 mesh edges; L2 original resolved and wall-function wall samples |
| 2. Convergence | `plot_highre_convergence.py` | All 15k original/0.50 medium-grid residual samples; three extended force histories |
| 3. Validation | `plot_highre_validation.py` | Final 2,000-iteration force averages, eight-core costs, Ladson reference, fine-grid GCI |
| 4. Pressure and drag | `plot_highre_pressure_budget.py` | Gregory taps; terminal pressures and drag components on all three extended grids |
| 5. Low-Re surface | `plot_lowre_wall.py` | L2 upper-wall pressure and signed shear at 12k; five Hata pressure taps |
| 6. Low-Re velocity | `lowre_reverse.py` | L1 SST-LM at nominal 1%, iteration 12k; the sixfold wall-offset magnification is applied at rendering |
| 7. Inlet turbulence | `plot_sensitivity.py` | Istvan's wind-tunnel data; the two L1 inlet settings shared by the CFD closures, plotted at probe intensity |

## Recalculate from run outputs

Use the saved inputs first to establish a baseline. The commands below replace the corresponding cached figures' inputs with data from your own case exports. The arguments in angle brackets are paths to case archives, the report directories, or the project Git directory. Each script has a `--help` option.

```sh
python plotting/extract_highre_forces.py --git-dir .git --supplement <extended-study> --controls <matched-15k-controls.zip>
python plotting/plot_highre_pressure_budget.py --study <extended-study>
python plotting/plot_highre_mesh.py --git-dir .git --foam-case <regenerated-L0-case> --highre-report <L0-25k-report.zip>
python plotting/extract_lowre_profiles.py <SST-LM-reports> <matched-case-reports>
python plotting/lowre_reverse.py --checkpoint <sstlm_L1_Tu100-12000.tar.gz> --summary <case-report-12000/summary.csv>
python plotting/reproduce.py --from-cache
```

- High-Re post-processing uses the six original histories at commit `71501ac7cf0af05d4bff529ad425cad091bd45fb`. Extended archives, the manifest and checksums were recorded under `lowre-supplemental/high-re-sst-relax05-100c/` at `ddefe395da3a04f6a486e247895e64df93bfd415`. The matched-control extractor reads `sst_L1-1938.zip` and `sst_L1_relax05-1936.zip` inside the control bundle. The archive's tag already contains the residual arrays for both controls.
- The force calculation checks iteration continuity, case mesh sizes, plateau thresholds and cumulative cost. The pressure-budget calculation reconstructs face edges and checks its pressure integral against OpenFOAM. Mesh extraction checks the chord-scaled L0 mesh against the high-Re dictionary and the coarse upper/lower wall sample positions.
- Low-Re pressure and shear come from the final surface CSVs, the measured upstream intensities from the case summaries. The velocity extractor reads `12000/U` and the mesh from the saved case and projects the velocity along the upper-surface tangent.
- The baseline plotting inputs include all nine low-Re case summaries. The separate NACA 0018 experiment and the NACA 0012 simulations in Figure 7 use different Reynolds numbers, incidences and reattachment coordinates; the report compares the direction of change over the shared settings.

## Experimental references

The three small digitized tables in `data/reference/` are report inputs. Hata pressure coordinates were read from the 10-degree suction-side points in Figure 3. The velocity landmark at 8% chord comes from Figure 4. [Hata et al.](https://doi.org/10.2322/jjsass.50.293)

The separate NACA 0018 sensitivity data and reported reattachment uncertainty come from Table 5.1. [Istvan, M.A.Sc. thesis](https://hdl.handle.net/10012/12285)

Gregory and O'Reilly's upper-surface pressure at 10 degrees comes from the NASA Turbulence Modeling Resource digitization. The lift and drag comparison uses Ladson's 120-grit tripped data, linearly interpolated from 8.08 and 10.10 degrees. [Gregory pressure data](https://raw.githubusercontent.com/tmbwg/turbmodels/main/NACA0012_validation/CP_Gregory_expdata.dat) · [Ladson force data](https://raw.githubusercontent.com/tmbwg/turbmodels/main/NACA0012_validation/CLCD_Ladson_expdata.dat)
