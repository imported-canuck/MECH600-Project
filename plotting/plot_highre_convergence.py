"""Matched medium-grid equation residuals and high-Re force-plateau histories.

The left panel plots the largest initial residual of p, Ux, Uy, k and omega at
each of 15,000 SIMPLEC iterations, in the original-factor control (job 1938)
and relaxation-0.50 control (job 1936). Both use the same v2312 setup and L1
mesh. The maximum is across equations; every outer iteration is shown.

The right panel evaluates the relaxation-0.50 force histories every 25
iterations using every force sample in the two preceding 2,000-step windows.
Markers are the last saved checkpoints shown for the three grids.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, NullLocator
import numpy as np


HERE = Path(__file__).resolve().parent
WINDOW = 2000
EPSILON = np.array([1e-4, 1e-5])  # CL, CD
INK = "#263944"


def force_ratio(history, end):
    a, b = history[end-2*WINDOW:end-WINDOW], history[end-WINDOW:end]
    variation = np.maximum.reduce([np.ptp(a, axis=0), np.ptp(b, axis=0),
                                   np.abs(a.mean(axis=0) - b.mean(axis=0))])
    return np.max(variation / EPSILON)


def main():
    with np.load(HERE / "cache/highre_force_history.npz", allow_pickle=False) as data:
        histories = {name: data[name] for name in data.files}
    with np.load(HERE / "cache/highre_L1_matched_residuals.npz", allow_pickle=False) as data:
        assert data["columns"].tolist() == ["p", "Ux", "Uy", "k", "omega"]
        assert data["original"].shape == data["relaxation_050"].shape == (15000, 5)
        original = data["original"].max(axis=1)
        damped = data["relaxation_050"].max(axis=1)
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 7.8, "mathtext.fontset": "dejavusans",
        "pdf.fonttype": 42, "axes.spines.top": False, "axes.spines.right": False,
        "axes.linewidth": .56, "axes.edgecolor": "#76848c", "axes.labelcolor": INK,
        "text.color": INK, "xtick.color": INK, "ytick.color": INK, "axes.labelpad": 3,
        "xtick.major.size": 2.5, "ytick.major.size": 2.4, "xtick.major.width": .5,
        "ytick.major.width": .5, "xtick.major.pad": 2.3, "ytick.major.pad": 2.3,
    })
    fig = plt.figure(figsize=(6.5, 2.10), facecolor="white")
    residual = fig.add_axes((.090, .214, .365, .62))
    plateau = fig.add_axes((.603, .214, .375, .62))
    fig.text(.018, .97, "(a)  Medium-grid residuals", va="top", fontsize=8.9, weight="semibold")
    fig.text(.521, .97, "(b)  Force plateau", va="top", fontsize=8.9, weight="semibold")
    for ax in (residual, plateau):
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#e1e6e7", linewidth=.52)
    residual.set_yscale("log")
    residual.set(xlim=(-.16, 15.35), ylim=(1e-8, 1.8), xticks=(0, 5, 10, 15),
                 xlabel="Iteration (×1,000)", ylabel="Largest initial residual")
    residual.yaxis.set_major_locator(FixedLocator((1e-8,1e-6,1e-4,1e-2,1)))
    residual.yaxis.set_minor_locator(NullLocator())
    times = np.arange(1, len(original)+1) / 1000
    for values, color, style, marker in (
            (original, "#555e70", (0,(3.5,1.3)), "o"),
            (damped, "#00685d", "-", "D")):
        residual.plot(times, values, ls=style, color=color, lw=1.1)
        residual.plot(15, values[-1], marker=marker, ms=3.8, color=color, mec="white", mew=.45)
    residual.text(14.8, 3.2e-4, "Original settings", ha="right", va="bottom",
                  fontsize=8.0, color="#515967")
    residual.text(8.9, 4.7e-7, "0.50 relaxation", ha="right", va="top",
                  fontsize=8.0, color="#00685d")
    plateau.set_yscale("log")
    plateau.set(xlim=(4.4,53.9),ylim=(.10,1500),xticks=(5,15,25,40,50),xlabel="Iteration (×1,000)")
    plateau.yaxis.set_major_locator(FixedLocator([.1,1,10,100,1000]))
    plateau.set_yticklabels(["0.1","1","10","100","1,000"])
    plateau.yaxis.set_minor_locator(NullLocator())
    plateau.axhspan(.1,1,color="#e2f0e9",zorder=0)
    plateau.axhline(1,color="#63927c",lw=.8,zorder=1)
    for join in (15,25,40):
        plateau.axvline(join, color="#a3abae", lw=.65, ls=(0,(1.5,2.1)),zorder=.8)
    plateau.set_ylabel(r"Force ratio, $\max(R_L,R_D)$")
    plateau.text(5.8,.20,"Pass",fontsize=7.2,color="#345d4b")
    styles = {"L0":("#566b98","--","s"),"L1":("#9b4c31","-.","^"),"L2":("#00685d","-","o")}
    for grid,(color,dash,marker) in styles.items():
        force = histories[grid]
        ends = np.arange(5000,len(force)+1,25)
        ratios = [force_ratio(force,n) for n in ends]
        plateau.plot(ends/1000, ratios, color=color, ls=dash, lw=1.03)
        xt = ends[-1]/1000
        plateau.plot(xt,ratios[-1],marker=marker,c=color,ms=3.8,mec="white",mew=.4)
        offset = {"L0":(3,-2),"L1":(3,-4),"L2":(-1,6)}[grid]
        plateau.annotate(grid,(xt,ratios[-1]),xytext=offset,textcoords="offset points",
                         ha="right" if grid=="L2" else "left",fontsize=7.4,color=color)
    for ext in ("pdf","png"):
        fig.savefig(HERE.parent/"figs"/f"highre_convergence.{ext}",dpi=400,facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
