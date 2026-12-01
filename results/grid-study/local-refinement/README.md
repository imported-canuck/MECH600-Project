# Local C-grid refinement at Re = 130,000

**Refinement moved SST reattachment 0.40 mm closer to Hata at the matched 7,000-iteration checkpoint. The remaining error was 5.72 mm. SST-LM gave no clear gain in agreement and changed its leading-edge flow pattern substantially as the solve continued.** Both refined cases met the 0.4 mm local reattachment span target in the final window and exceeded the whole-airfoil force plateau targets.

## Mesh and run setup

The original body-fitted Gmsh generator bisected 221 suction-side columns meeting the wall around \(x/c=0.005\)–0.16. OpenFOAM imported that grid with `gmshToFoam`. Mean wall spacing in the band decreased from 0.1405 to 0.0702 mm and the cell count increased 22.7%, from 209,952 to 257,688. The new columns extend to the farfield. The 25c domain shape and the 1.317 µm first full cell height were preserved, as were the wall-normal row offsets. The two refined case meshes have the same SHA-256 fingerprint as the checked import. [Mesh figure](checked-mesh/mesh-refinement-comparison.png) · [Generator](code/mesh/generate.py) · [Mesh import log](checked-mesh/log.gmshToFoam)

Both solves used OpenFOAM v2312, four ranks, 500 startup iterations, the original boundary conditions and numerical schemes, a 0.20 m chord and 10° incidence. The comparisons use the archived original medium cases at iteration 7,000. Slurm jobs 1373 and 1374 completed iteration 12,000 in 1:01:39 and 1:17:25 including setup, postprocessing and archiving. [Slurm accounting](logs/slurm-accounting.txt)

OpenFOAM's basic mesh check passed. The extended check flagged 42,694 low-determinant cells on the refined grid, compared with 30,144 originally. The refined maximum non-orthogonality was 44.88° and maximum skewness was 1.228. Peak upper-wall \(y^+\) was 0.098–0.105 across the six snapshots. The same upstream probe gave turbulence intensity of 0.15045–0.15054%. These observations show similar first-cell viscous spacing and upstream turbulence across the compared solutions. [Extended audit](checked-mesh/log.checkMesh) · [Case summary](comparison/case-summary.csv)

## Reattachment and separation

Hata et al. report separation from \(x_s/c=0.011\) to 0.025 and mean reattachment near \(x_r/c=0.10\). The computed positions are the first sign changes in suction-side wall shear and the signed differences below are relative to the approximate experimental reattachment, using the 200 mm chord. The final span is the maximum minus minimum across three checkpoints spaced 250 SIMPLE iterations apart. All six separation values lie in Hata's range. [Hata et al., Figure 4 and §3.2](https://www.jstage.jst.go.jp/article/jjsass/50/582/50_582_293/_pdf#page=3)

| Model | Mesh | Iteration | \(x_s/c\) | First \(x_r/c\) | Difference from Hata (mm) | Late span (mm) |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| SST | Original medium | 7,000 | 0.01470 | 0.06937 | −6.13 | 0.071 |
| SST | Refined | 7,000 | 0.01815 | 0.07138 | −5.72 | 0.213 |
| SST | Refined | 12,000 | 0.01616 | 0.07123 | −5.75 | 0.012 |
| SST-LM | Original medium | 7,000 | 0.01166 | 0.11664 | +3.33 | 0.414 |
| SST-LM | Refined | 7,000 | 0.01578 | 0.08290 | −3.42 | 1.484 |
| SST-LM | Refined | 12,000 | 0.01236 | 0.13055 | +6.11 | 0.100 |

**SST.** At iteration 7,000 the first reattachment shifted downstream by 0.40 mm and separation shifted downstream by 0.69 mm. Continuing the refined case to 12,000 changed the reattachment location by only 0.03 mm. The suction-side pressure recovery between \(x/c=0.06\) and 0.10 was \(\Delta C_p=0.687\) on the original grid and 0.618 and 0.659 on the refined grid at 7,000 and 12,000. The main bubble remained short, and the small location gain has limited value against an approximate experimental position.

**SST-LM.** At iteration 7,000 there was a thin forward-flow patch from \(x/c=0.08290\) to 0.09018 and reverse flow again as far as 0.11899. The first sign change therefore occurred 6.75 mm upstream of the original-grid value. The end of the second leading-edge reversed interval was only 0.47 mm downstream of the original-grid reattachment. At 12,000 the refined solution showed one continuous leading-edge reverse-flow interval ending at 0.13055. First reattachment shifted 9.53 mm downstream between the two refined snapshots. Comparing the ends of the leading-edge reverse-flow regions gives a 2.31 mm downstream shift. [Wall profiles](comparison/wall-profiles.pdf) · [Velocity comparison](comparison/bubble-velocity.pdf)

The SST-LM wall-pressure rise from 0.06c to 0.10c was 0.852 on original medium at 7,000, 0.074 on refined at 7,000, and 0.788 on refined at 12,000. At \(x/c=0.086\), the refined 7,000 field had forward tangential flow at a wall-normal offset of \(0.0005c\) and reverse flow at \(0.003c\). The distinctive pressure and velocity fields corroborate the local sign change. The transported intermittency field also differed materially between snapshots, consistent with the SST-LM closure responding to the changing shear layer. The available snapshots cannot uniquely identify the cause of the different iteration paths. [Field probes](comparison/field-probes.csv) · [NASA SST-LM model description](https://tmbwg.github.io/turbmodels/langtrymenter_4eqn.html)

## Iteration behavior and cost

At 12,000 iterations, the final 400-iteration peak-to-peak \(C_L,C_D\) ranges were 0.00138 and 0.000316 for SST, and 0.00592 and 0.000600 for SST-LM. The respective targets were 0.0001 and 0.00001. Over the final three SST-LM checkpoints, a separate downstream reverse-flow region also changed its onset from \(x/c=0.432\) to 0.463. A steady first reattachment location is therefore insufficient evidence that the entire solution settled. SIMPLE iterations track solver advancement. Hata's measured unsteadiness refers to physical time. [Force and residual histories](comparison/force-and-residual-histories.pdf) · [Reattachment history](comparison/bubble-iteration-history.pdf)

At 7,000 iterations, refined SST used 2.56 core-hours versus 1.81 on the archived medium run. SST-LM used 3.23 versus 2.26 core-hours. These are observed solve costs. Solver iteration counts and machine performance can affect the comparison. [Case summary and costs](comparison/case-summary.csv)

## Presentation takeaway

Use the original medium SST and SST-LM snapshots as the main like-for-like model comparison. Pair that comparison with the refined checkpoints to show that the SST bubble location was relatively insensitive to streamwise refinement while SST-LM had a strong dependence on iteration and flow pattern. The original medium SST-LM estimate has a smaller late-window experimental discrepancy than the final refined prediction, and its archived run ends at 7,000 with a 0.414 mm late span. A same-iteration comparison at 12,000 would require continuing the original cases. This directional two-mesh study measures sensitivity. A global GCI requires a separate, verified refinement sequence.

## Files and reproduction

- [Paired changes in locations, pressure and forces](comparison/paired-comparisons.csv)
- [SST 7,000 report](SST/report-7000/summary.csv) and [12,000 report](SST/report-12000/summary.csv)
- [SST-LM 7,000 report](SST-LM/report-7000/summary.csv) and [12,000 report](SST-LM/report-12000/summary.csv)
- ParaView can open [SST](SST/cases/low_sst_016/airfoil.foam) and [SST-LM](SST-LM/cases/low_lm_016/airfoil.foam), with reconstructed fields at 7,000 and 12,000.
- The cluster setup and submitted scripts are archived in `code`. The original cases are in the adjacent `medium_SST` and `medium_SST-LM` project folders. From this folder, regenerate the figures with Python, Matplotlib, and NumPy.

```powershell
python .\comparison\compare-refinement.py --baseline .. --refined . --out .\comparison
python .\comparison\plot-bubble-flow.py --baseline ..
```
