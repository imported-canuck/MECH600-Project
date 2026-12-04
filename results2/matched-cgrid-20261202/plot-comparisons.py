"""Summarize verified 100c reports and plot the matched comparisons."""

import argparse
import csv
import json
import math
from pathlib import Path
from statistics import fmean

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


LOW_L1 = {
    "low_L1_A": ("A · Control", "#245ba8"),
    "low_L1_B": ("B · Pressure relaxation 0.10", "#008062"),
    "low_L1_C": ("C · Momentum upwind", "#ac4429"),
    "low_L1_D": ("D · Both changes", "#785392"),
}
HIGH_L1 = {
    "high_L1_control": ("Linear upwind", "#245ba8"),
    "high_L1_momentum_upwind": ("First-order upwind", "#ac4429"),
}


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def series(data, x_key, y_key):
    return [(float(row[x_key]), float(row[y_key])) for row in data if row.get(y_key)
            and math.isfinite(float(row[y_key]))]


def stats(target, name, data, end, span=2000):
    earlier = [value for step, value in data if end-2*span <= step < end-span]
    latest = [value for step, value in data if end-span <= step <= end]
    if latest:
        target[f"{name}_final_mean"] = fmean(latest)
        target[f"{name}_final_span"] = max(latest) - min(latest)
    if earlier and latest:
        target[f"{name}_window_mean_shift"] = fmean(latest) - fmean(earlier)


def load_reports(root):
    runs = {}
    for report in sorted((root / "reports").glob("*/report-*")):
        provenance = report / "setup/provenance.json"
        if not provenance.is_file():
            continue
        meta = json.loads(provenance.read_text())
        end = int(report.name.split("-")[1])
        summary, = rows(report / "summary.csv")
        if (meta["exit_code"], int(meta["end_iteration"]), int(float(summary["final_iteration"]))) != (0, end, end):
            continue
        name = report.parent.name
        path = report / "all-late-checkpoints.csv"
        xr = series(rows(path), "iteration", "x_reatt_over_c") if path.is_file() else []
        forces = rows(report / f"{name}_force_history.csv")
        wall = [row for row in rows(report / f"{name}_surface.csv") if row["side"] == "upper"]
        result = dict(case=name, job=meta["slurm_job"], start=meta["start_iteration"], end=end,
                      coupling=meta["pressure_coupling"], mesh_sha256=meta["mesh_sha256"],
                      cells=summary.get("generated_cells"), upstream_tu_pct=summary.get("probe_tu_pct"),
                      separation_x_over_c=summary.get("x_sep_over_c"),
                      reattachment_x_over_c=summary.get("x_reatt_over_c"),
                      y_plus_max_upper=summary.get("y_plus_max_upper"),
                      cd_pressure=summary.get("cd_pressure"), cd_viscous=summary.get("cd_viscous"),
                      wall_seconds=summary.get("wall_seconds"), core_hours=summary.get("core_hours"))
        drag = series(forces, "time", "cd")
        lift = series(forces, "time", "cl")
        stats(result, "xr_over_c", xr, end)
        stats(result, "cd", drag, end)
        stats(result, "cl", lift, end)
        runs[name] = (result, xr, wall, drag, lift)
    return runs


def draw(axis, data, label, color, scale=1.0):
    if data:
        x, y = zip(*data)
        axis.plot(x, [v * scale for v in y], color=color, label=label, linewidth=1.5)


def save(figure, output, name):
    for axis in figure.axes:
        axis.grid(alpha=0.2)
        if axis.get_legend_handles_labels()[1]:
            axis.legend(fontsize=8)
    figure.savefig(output / f"{name}.pdf")
    figure.savefig(output / f"{name}.png", dpi=180)
    plt.close(figure)


def low_plots(runs, output):
    if cases := [(runs[name], style) for name, style in LOW_L1.items() if name in runs]:
        figure, axes = plt.subplots(2, 2, figsize=(10, 6.5), layout="constrained")
        reatt, cf, cp, drag = axes.flat
        for (info, xr, wall, cd, _), (label, color) in cases:
            draw(reatt, xr, label, color, 100)
            draw(cf, series(wall, "x_over_c", "cf"), label, color)
            draw(cp, series(wall, "x_over_c", "cp"), label, color)
            draw(drag, [(step, value) for step, value in cd if step >= info["end"] - 4000], label, color)
        reatt.axhline(10, linestyle="--", color="0.35", label="Hata ≈ 10%")
        cf.axhline(0, color="0.35", linewidth=0.8)
        cf.axvspan(0.011, 0.025, color="0.7", alpha=0.28, label="Hata separation range")
        cp.invert_yaxis()
        reatt.set(xlabel="Steady iteration", ylabel="Reattachment (% chord)")
        cf.set(xlabel=r"$x/c$", ylabel=r"Upper-surface $C_f$", xlim=(0, 0.22))
        cp.set(xlabel=r"$x/c$", ylabel=r"Upper-surface $C_p$", xlim=(0, 0.22))
        drag.set(xlabel="Steady iteration", ylabel=r"$C_D$")
        save(figure, output, "low-re-scheme-and-relaxation")

    names = ("low_L0_control", "low_L1_A", "low_L2_control")
    if cases := [runs[name] for name in names if name in runs]:
        figure, axis = plt.subplots(figsize=(6.4, 4), layout="constrained")
        styles = (("#008062", "L0"), ("#245ba8", "L1"), ("#ac4429", "L2"))
        for name, (color, level) in zip(names, styles):
            if name not in runs:
                continue
            info, xr, *_ = runs[name]
            draw(axis, xr, f"{level} · {int(info['cells']):,} cells", color, 100)
        axis.axhline(10, linestyle="--", color="0.35", label="Hata ≈ 10%")
        axis.set(xlabel="Steady iteration", ylabel="Reattachment (% chord)")
        save(figure, output, "low-re-grid-checkpoints")


def high_plot(runs, root, output):
    cases = [(runs[name], style) for name, style in HIGH_L1.items() if name in runs]
    if not cases:
        return
    points = json.loads((root / "studies/high_re/study.json").read_text())["analysis"]["force_reference"]
    a, b = points["points_by_grit"][str(points["primary_grit"])]
    fraction = (points["alpha"] - a[0]) / (b[0] - a[0])
    cl_ref, cd_ref = [lo + fraction * (hi-lo) for lo, hi in zip(a[1:], b[1:])]
    figure, (lift, drag) = plt.subplots(2, 1, sharex=True, figsize=(7.1, 5.1), layout="constrained")
    for (info, _, _, cd, cl), (label, color) in cases:
        for axis, trace in ((lift, cl), (drag, cd)):
            draw(axis, [(step, value) for step, value in trace if step >= info["end"] - 4000], label, color)
    for axis, ref, label in ((lift, cl_ref, r"$C_L$"), (drag, cd_ref, r"$C_D$")):
        axis.axhline(ref, linestyle="--", color="0.35", label=f"Ladson · {ref:.5g}")
        axis.set(ylabel=label)
    drag.set(xlabel="Steady iteration")
    save(figure, output, "high-re-scheme-and-forces")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    runs = load_reports(args.root)
    if not runs:
        raise SystemExit("No verified completed reports to plot.")
    for names in (LOW_L1, HIGH_L1):
        cases = [runs[name][0] for name in names if name in runs]
        if len({(case["start"], case["coupling"], case["mesh_sha256"]) for case in cases}) > 1:
            raise SystemExit("Scheduled matched cases differ in mesh hash, start point, or pressure coupling.")
    output = args.output or args.root / "comparison"
    output.mkdir(parents=True, exist_ok=True)
    results = [run[0] for run in runs.values()]
    with (output / "late-window-summary.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(dict.fromkeys(k for row in results for k in row)))
        writer.writeheader()
        writer.writerows(results)
    low_plots(runs, output)
    high_plot(runs, args.root, output)
    print(f"Wrote diagnostics for {len(runs)} verified cases to {output}")


if __name__ == "__main__":
    main()
