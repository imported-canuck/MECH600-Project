"""Plot matched comparisons from the imported low-Re blockMesh reports."""

import argparse
import csv
from math import isfinite, nan
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, NullLocator


MEDIUM_CASES = {
    "SST": [("medium_SST_Tu016", 0.16), ("medium_SST_Tu100", 1.0)],
    "SST-LM": [("medium_SST-LM_Tu010", 0.10), ("medium_SST-LM_Tu016", 0.16),
               ("medium_SST-LM_Tu100", 1.0)],
}
FINE_CASES = {"SIMPLE": "fine_SST-LM_Tu016",
              "SIMPLEC": "fine_SST-LM_Tu016_SIMPLEC"}
STYLES = (("#0072B2", "o", "-"), ("#D55E00", "s", "--"))


def read_csv(path):
    with path.open(newline="", encoding="utf-8-sig") as stream:
        return list(csv.DictReader(stream))


def checkpoints(report, end):
    path = report / "reattachment-history.csv"
    if not path.is_file():
        return None
    rows = read_csv(path)
    iterations = [int(row["iteration"]) for row in rows]
    if iterations != list(range(end - 2000, end + 1, 250)):
        raise ValueError(f"Unexpected checkpoint window in {path}")
    roots = [float(row["x_reatt_over_c"]) if row["x_reatt_over_c"] else nan for row in rows]
    return iterations, roots


def save(fig, destination, name):
    destination.mkdir(parents=True, exist_ok=True)
    for extension in ("pdf", "png"):
        path = destination / f"{name}.{extension}"
        fig.savefig(path, dpi=240)
        print(f"Wrote {path}")
    plt.close(fig)


def plot_medium(records, destination):
    end = 12000
    traces = {}
    hashes = set()
    unavailable = []
    for model, cases in MEDIUM_CASES.items():
        traces[model] = []
        for name, intensity in cases:
            run = records.get((name, end))
            if run is None or (history := checkpoints(destination / run["report"], end)) is None:
                unavailable.append(f"{model} {intensity:.2f}%")
                continue
            if float(run["nominal_tu_pct"]) != intensity or run["pressure_coupling"] != "SIMPLE":
                raise ValueError(f"Unexpected turbulence or pressure settings in {name}")
            traces[model].append((intensity, history[1]))
            hashes.add(run["mesh_sha256"])
    if any(len(values) < 2 for values in traces.values()):
        return False
    if len(hashes) != 1 or "" in hashes:
        raise ValueError("The medium cases must use the same verified mesh.")

    fig, axis = plt.subplots(figsize=(7.0, 4.5), layout="constrained")
    axis.set_title("Medium blockMesh at 12,000 iterations", loc="left")
    axis.axhline(0.10, color="#4d4d4d", linewidth=1, linestyle=":",
                 label="Hata et al. approximate reattachment")
    missing = []
    for (model, values), (color, marker, _) in zip(traces.items(), STYLES):
        axis.plot([], [], color=color, marker=marker, linestyle="none", label=model)
        for intensity, roots in values:
            observed = [root for root in roots if isfinite(root)]
            if observed:
                limits = [min(observed), max(observed)]
                axis.vlines(intensity, *limits, color=color, linewidth=1.6)
                axis.plot([intensity] * 2, limits, color=color, marker="_", linestyle="none")
            if isfinite(roots[-1]):
                axis.scatter(intensity, roots[-1], color=color, marker=marker, s=45,
                             edgecolors="white", linewidths=0.55, zorder=4)
            if len(observed) != len(roots):
                missing.append(f"{model} {intensity:.2f}% ({len(observed)}/{len(roots)})")
    axis.set_xscale("log")
    axis.set(xticks=[0.10, 0.16, 1.0], xlim=(0.078, 1.3),
             xlabel="Nominal inlet turbulence intensity (%)",
             ylabel=r"First reattachment location, $x_r/c$")
    axis.xaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value:.2f}"))
    axis.xaxis.set_minor_locator(NullLocator())
    axis.grid(axis="y", alpha=0.25)
    axis.legend(loc="best", fontsize=9)
    caption = "Dots show the final checkpoint. Bars span the observed range from iterations 10,000–12,000."
    if unavailable:
        caption += "\nFinal report unavailable for " + ", ".join(unavailable) + "."
    if missing:
        caption += "\nReattachment detection counts are " + ", ".join(missing) + "."
    fig.supxlabel(caption, fontsize=8.5)
    save(fig, destination / "comparison", "medium-turbulence-reattachment")
    return True


def plot_fine(records, destination):
    end = 15000
    traces = {}
    hashes = set()
    for coupling, name in FINE_CASES.items():
        run = records.get((name, end))
        if run is None:
            return False
        report = destination / run["report"]
        history = checkpoints(report, end)
        force_files = list(report.glob("*_force_history.csv"))
        if history is None or len(force_files) != 1:
            return False
        if run["pressure_coupling"] != coupling or float(run["nominal_tu_pct"]) != 0.16:
            raise ValueError(f"Unexpected turbulence or pressure settings in {name}")
        # OpenFOAM's time column counts steady solver iterations for these runs.
        forces = {float(row["time"]): (float(row["cl"]), float(row["cd"]))
                  for row in read_csv(force_files[0]) if end - 2000 <= float(row["time"]) <= end}
        if not forces or min(forces) != end - 2000 or max(forces) != end:
            raise ValueError(f"Incomplete force history in {force_files[0]}")
        iterations = sorted(forces)
        lift, drag = zip(*(forces[step] for step in iterations))
        traces[coupling] = (history, (iterations, lift), (iterations, drag))
        hashes.add(run["mesh_sha256"])
    if len(hashes) != 1 or "" in hashes:
        raise ValueError("The fine cases must use the same verified mesh.")

    fig, axes = plt.subplots(3, 1, figsize=(7.2, 6.2), sharex=True, layout="constrained")
    for (coupling, signals), (color, marker, linestyle) in zip(traces.items(), STYLES):
        for index, (axis, (iterations, values)) in enumerate(zip(axes, signals)):
            axis.plot(iterations, values, color=color, linestyle=linestyle, linewidth=1.05,
                      marker=marker if index == 0 else None, markersize=3.6, label=coupling)
    for axis, label in zip(axes, (r"Reattachment, $x_r/c$", r"Lift, $C_L$", r"Drag, $C_D$")):
        axis.set_ylabel(label)
        axis.grid(alpha=0.25)
        axis.ticklabel_format(axis="y", style="plain", useOffset=False)
    axes[0].set_title("Fine SST-LM at 0.16% nominal inlet turbulence", loc="left")
    axes[0].legend(loc="best", fontsize=9)
    axes[-1].set(xlim=(end - 2000, end), xlabel="Steady solver iteration")
    axes[-1].xaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{value:,.0f}"))
    save(fig, destination / "comparison", "fine-simple-simplec-convergence")
    return True


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("final_study", type=Path, help="Directory containing runs.csv and imported reports")
    args = parser.parse_args()
    index = args.final_study / "runs.csv"
    if not index.is_file():
        print(f"Waiting for {index}")
        return
    records = {(row["case"], int(row["iteration"])): row for row in read_csv(index)}
    if not plot_medium(records, args.final_study):
        print("Waiting for at least two medium reports per model at 12,000 iterations.")
    if not plot_fine(records, args.final_study):
        print("Waiting for the paired fine SIMPLE and SIMPLEC reports at 15,000 iterations.")


if __name__ == "__main__":
    main()
