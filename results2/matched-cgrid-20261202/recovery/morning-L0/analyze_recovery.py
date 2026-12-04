"""Parse the surviving low-Re L0 diagnostics from the morning attempt."""

import csv
import hashlib
import io
from pathlib import Path
from statistics import fmean
import tarfile

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


ARCHIVE = Path("C:/Users/cagri/MECH600-Project/results2/matched-cgrid-20261202/recovery/mech600-matched-morning-diagnostics.tar.gz")
CHECKSUM = "f2928021e710293e2a6e1f04d0327655d6e849c1819dd34c79b1a98f0e3a8de4"
REPORT = "reports/low_L0_control/report-25000/"
OUT = Path(__file__).parent


def csv_rows(bundle, name):
    with bundle.extractfile(REPORT + name) as stream:
        return list(csv.DictReader(io.TextIOWrapper(stream, encoding="utf-8-sig")))


def late_stats(rows, key, start, end, tkey):
    samples = [float(row[key]) for row in rows if start <= float(row[tkey]) <= end]
    return fmean(samples), max(samples) - min(samples), len(samples)


def main():
    if hashlib.file_digest(ARCHIVE.open("rb"), "sha256").hexdigest() != CHECKSUM:
        raise ValueError("Morning diagnostics checksum mismatch")
    with tarfile.open(ARCHIVE, "r:gz") as bundle:
        history = csv_rows(bundle, "all-late-checkpoints.csv")
        force = csv_rows(bundle, "low_L0_control_force_history.csv")
        surface = csv_rows(bundle, "low_L0_control_surface.csv")
    iterations = [int(row["iteration"]) for row in history]
    if iterations != list(range(21000, 25001, 250)):
        raise ValueError("Missing recovered L0 checkpoint")
    if {int(float(row["time"])) for row in surface} != {25000}:
        raise ValueError("Surface profile does not match the endpoint")
    if [int(float(row["time"])) for row in force if float(row["time"]) >= 21000] != list(range(21000, 25001, 5)):
        raise ValueError("Missing recovered late force sample")

    xr = [100 * float(row["x_reatt_over_c"]) for row in history]
    final = history[-1]
    sep = float(final["x_sep_over_c"])
    reatt = float(final["x_reatt_over_c"])
    wall = sorted((float(row["x_over_c"]), float(row["cf"]), float(row["cp"]))
                  for row in surface if row["side"] == "upper")
    x, cf, cp = zip(*wall)
    below = max((row for row in wall if row[0] <= .08), key=lambda row: row[0])
    above = min((row for row in wall if row[0] >= .08), key=lambda row: row[0])
    cf_at_08 = below[1] + (above[1] - below[1]) * (.08 - below[0]) / (above[0] - below[0])
    late = [(float(row["time"]), float(row["cd"])) for row in force if float(row["time"]) >= 21000]

    fig, panels = plt.subplots(2, 2, figsize=(9.0, 6.2), layout="constrained")
    progress, drag, friction, pressure = panels.flat
    progress.plot(iterations, xr, "o-", color="#245ba8", markersize=3)
    progress.axhline(10, linestyle="--", color="0.35", label="Hata ≈ 10%")
    progress.set(xlabel="Steady iteration", ylabel="First reattachment (% chord)")
    progress.legend(frameon=False)
    drag.plot(*zip(*late), color="#245ba8", linewidth=1)
    drag.set(xlabel="Steady iteration", ylabel=r"$C_D$")
    for axis in (progress, drag):
        axis.axvline(23000, color="0.65", linestyle=":", linewidth=1)
        axis.grid(alpha=0.18)
    friction.plot(x, cf, color="#245ba8")
    friction.axhline(0, color="0.35", linewidth=.8)
    friction.axvspan(.011, .025, color="0.75", alpha=.42, label="Hata separation range")
    friction.axvline(.08, color="#785392", linestyle=":", linewidth=1.2, label="8% chord station")
    friction.axvline(reatt, color="#ac4429", linestyle="--", linewidth=1.1, label="L0 first reattachment")
    friction.set(xlim=(0, .20), xlabel=r"$x/c$", ylabel=r"Signed upper-surface $C_f$")
    friction.legend(frameon=False, fontsize=8)
    pressure.plot(x, cp, color="#245ba8")
    pressure.set(xlim=(0, .20), xlabel=r"$x/c$", ylabel=r"Upper-surface $C_p$")
    pressure.invert_yaxis()
    for axis in (friction, pressure):
        axis.axvline(.10, color="0.35", linestyle="--", linewidth=.8)
        axis.grid(alpha=.18)
    fig.suptitle("Morning recovery · low-Re L0 control only", fontweight="semibold")
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"morning-L0-diagnostics.{ext}", dpi=190)
    plt.close(fig)

    windows = [("Earlier", 21000, 22999), ("Later", 23000, 25000)]
    lines = ["# Morning recovery — low-Re L0 control", "",
             "Job 1886 reached 25,000 iterations. The server quota interrupted report publication. The recovered archive contains all 17 late reattachment checkpoints, the final signed wall profile, and all 801 force samples in the plotted range. The formal summary and completion provenance are absent. The other morning cases have no comparable report in the archive.", "",
             f"At 25,000 iterations, first separation was **{100*sep:.2f}% chord** and first reattachment was **{100*reatt:.2f}% chord**. Separation falls within Hata’s 1.1–2.5% interval. Reattachment is **{200*(reatt-.10):.2f} mm downstream** of Hata’s approximate 10% location. At the 8% station, interpolated $C_f$ is {cf_at_08:.4g}, indicating reverse wall shear.", "",
             f"Reattachment moved from **{xr[0]:.2f}% to {xr[-1]:.2f}% chord** between 21,000 and 25,000. Its span over the final 2,000 iterations was **{2*(max(xr[-9:])-min(xr[-9:])):.2f} mm**, above the study’s 0.4 mm stability target.", "",
             "| Iterations | Reattachment mean (% chord) | Reattachment span (% chord) | Mean $C_L$ | $C_L$ span | Mean $C_D$ | $C_D$ span |",
             "|---|---:|---:|---:|---:|---:|---:|"]
    for _, start, end in windows:
        rmean, rspan, _ = late_stats(history, "x_reatt_over_c", start, end, "iteration")
        lift, lift_span, _ = late_stats(force, "cl", start, end, "time")
        cd, cd_span, _ = late_stats(force, "cd", start, end, "time")
        lines.append(f"| {start:,}–{end:,} | {100*rmean:.3f} | {100*rspan:.3f} | {lift:.6f} | {lift_span:.6f} | {cd:.6f} | {cd_span:.6f} |")
    lines += ["", "These spans describe variation across steady solver iterations. The cutoff does not establish grid or iterative convergence.", ""]
    (OUT / "RECOVERY.md").write_text("\n".join(lines), encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
