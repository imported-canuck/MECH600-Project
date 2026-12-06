"""Plot the two inlet settings shared by both CFD closures and Istvan's measurements.

Run from any directory with Python and Matplotlib. Input locations and
reattachment positions are stored as percentage turbulence and fractions
of chord in data/. This figure uses the settings shared by both closures.
"""

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


HERE = Path(__file__).resolve().parent


def rows(name):
    with (HERE / name).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def main():
    cases = rows("cache/lowre_cases.csv")
    experiment = rows("../data/reference/istvan_table_5_1.csv")
    plt.rcParams.update({
        "font.size": 8.5, "font.family": "DejaVu Sans", "mathtext.fontset": "dejavusans",
        "pdf.fonttype": 42, "axes.spines.right": False, "axes.spines.top": False,
        "axes.linewidth": 0.65, "axes.edgecolor": "#687783",
        "text.color": "#223039", "axes.labelcolor": "#223039",
        "xtick.color": "#35464f", "ytick.color": "#35464f",
    })
    fig, (upper, lower) = plt.subplots(2, 1, figsize=(3.16, 2.47), sharex=True)
    fig.subplots_adjust(left=0.20, right=0.96, top=0.97, bottom=0.20, hspace=0.32)
    teal = "#176750"
    upper.errorbar([float(r["tu_pct"]) for r in experiment],
                   [float(r["xr_over_c"]) for r in experiment],
                   yerr=[float(r["uncertainty"]) for r in experiment],
                   fmt="D-", color=teal, linewidth=1.2, markersize=3.8,
                   markerfacecolor="white", capsize=2.5, elinewidth=0.8)
    upper.text(0.98, 0.96, "NACA 0018 experiment", transform=upper.transAxes,
               ha="right", va="top", fontsize=8, color=teal)
    upper.set(ylim=(0.49, 0.66), yticks=(0.50, 0.55, 0.60, 0.65))
    lower.set(ylim=(0.015, 0.185), yticks=(0.05, 0.10, 0.15), xlim=(0.073, 0.59))
    for model, color, marker in (("SST", "#246181", "o"), ("SST-LM", "#a14429", "s")):
        shared = sorted((float(r["probe_tu_pct"]), float(r["xr_over_c"]))
                        for r in cases if r["model"] == model and r["grid"] == "L1"
                        and float(r["nominal_tu_pct"]) in (0.16, 1.0))
        x, y = zip(*shared)
        lower.plot(x, y, color=color, marker=marker, markersize=3.8, linewidth=1.25)
        lower.annotate(model, (x[-1],y[-1]), xytext=(4,2 if model=="SST-LM" else -2),
                       textcoords="offset points", va="center", color=color, fontsize=8)
    lower.text(0.98, 0.96, "NACA 0012 CFD", transform=lower.transAxes,
               ha="right", va="top", fontsize=8)
    for axis in (upper, lower):
        axis.set_axisbelow(True)
        axis.grid(axis="y", color="#dce3e6", linewidth=0.55)
        axis.tick_params(length=2.5, width=0.6, pad=2)
    lower.set_xticks([0.1,0.2,0.3,0.4,0.5])
    lower.set_xlabel("Upstream turbulence intensity (%)", labelpad=3)
    upper.set_ylabel(r"Surface $x_r/c$")
    lower.set_ylabel(r"Chordwise $x_r/c$")
    for ext in ("pdf", "png"):
        fig.savefig(HERE.parent / "figs" / ("lowre_sensitivity." + ext), dpi=400)
    plt.close(fig)


if __name__ == "__main__":
    main()
