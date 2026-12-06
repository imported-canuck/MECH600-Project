"""Plot the upper-surface pressure and signed skin-friction profiles.

The CFD data are the upper wall-face centres at iteration 12000, nominal
Tu=0.16%, for the 100c L2 mesh at Re=130000 and 10 degrees. Columns were
copied from the two force-study surface exports at these repository paths:

results2/low-re-100c-matched-12k/reports/sst_L2_Tu016/report-12000/sst_L2_Tu016_surface.csv
results2/sst-lm-100c-relax07-05-12k/reports/low_L2_control/report-12000/low_L2_control_surface.csv

Experimental Cp points were digitized from the suction-side open circles
(10 degrees) of Hata et al. (2002), Fig. 3, DOI 10.2322/jjsass.50.293.
These are the five plateau and pressure-recovery taps at x/c = 0.026 to
0.151. Their coordinates were read against the printed ticks at x/c = 0,
0.2 and -Cp = 0, 4, and rounded to 0.001 chord and 0.01 Cp. The vertical
line in the lower panel marks the reverse-velocity station from Fig. 4.

Run with Python 3, NumPy and Matplotlib. By default this writes the graphic
to the sibling figs directory. The optional --out path selects another
destination.
"""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.ticker import FormatStrFormatter


def read_csv(filename):
    path = Path(__file__).resolve().parent / filename
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def make_figure(out):
    records = read_csv("cache/lowre_l2_surface.csv")
    pressure_taps = read_csv("../data/reference/lowre_hata_pressure.csv")
    style = {"SST": ("#176080", (0, (4.2, 2.3))), "SST-LM": ("#B74727", "-")}
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 8.2, "axes.labelsize": 8.5,
        "xtick.labelsize": 7.6, "ytick.labelsize": 7.6, "axes.linewidth": .6,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.edgecolor": "#71818B", "axes.labelcolor": "#18252D",
        "xtick.color": "#31434D", "ytick.color": "#31434D",
        "text.color": "#18252D", "pdf.fonttype": 42, "ps.fonttype": 42,
        "xtick.major.size": 2.5, "ytick.major.size": 2.5,
        "xtick.major.width": .6, "ytick.major.width": .6,
    })
    fig, (pressure, friction) = plt.subplots(2, 1, sharex=True, figsize=(3.32, 2.74))
    fig.subplots_adjust(left=.16, right=.976, top=.875, bottom=.148, hspace=.20)
    for axis in (pressure, friction):
        axis.set_axisbelow(True)
        axis.grid(axis="y", color="#DCE3E7", linewidth=.46)
        axis.tick_params(pad=2)
    pressure.set_ylabel(r"$C_p$")
    pressure.set_ylim(-1.12, -3.86)
    pressure.set_yticks([-1.5, -2.0, -2.5, -3.0, -3.5])
    pressure.yaxis.set_major_formatter(FormatStrFormatter("%.1f"))
    pressure.tick_params(axis="x", bottom=False)
    pressure.spines["bottom"].set_visible(False)
    friction.set_ylabel(r"$10^3\,C_f$")
    friction.set_xlim(1,16)
    friction.set_xticks([2,4,6,8,10,12,14,16])
    friction.set_ylim(-14.7,14.1)
    friction.set_yticks([-10,0,10])
    friction.set_xlabel("Position from leading edge (% chord)", labelpad=3.2)
    friction.axhspan(-14.7,0,color="#F0F3F5",zorder=-2)
    friction.axhline(0, color="#526570", linewidth=.65)
    friction.axvline(8, color="#657985", linestyle=(0,(1.9,2.1)),linewidth=.72)
    for model, (color, ls) in style.items():
        points = [r for r in records if r["model"] == model]
        x, cp, cf = np.array([[float(r["x_over_c"])*100, float(r["cp"]), float(r["cf"])*1000] for r in points]).T
        pressure.plot(x,cp,color=color,linestyle=ls,linewidth=1.48)
        friction.plot(x,cf,color=color,linestyle=ls,linewidth=1.48)
        # Use the first reversed interval, bounded by the first two shear crossings.
        crossings = np.flatnonzero(np.diff(np.signbit(cf)))
        interval = np.arange(crossings[0]+1, crossings[1]+1)
        minimum = interval[np.argmin(cf[interval])]
        friction.plot(x[minimum], cf[minimum], marker="D", markersize=4.4,
                      markerfacecolor="white", markeredgecolor=color, markeredgewidth=1.0)
        friction.plot(8,np.interp(8,x,cf), marker="o",markersize=3.6,
                      markerfacecolor=color,markeredgecolor="white",markeredgewidth=.5)
    pressure.scatter([100*float(r['x_over_c']) for r in pressure_taps],
                     [float(r['cp']) for r in pressure_taps],
                     s=15,facecolors="white",edgecolors="#18252D",linewidths=.84,zorder=4)
    friction.text(15.8,-13.0,"Reverse shear",ha="right",va="center",
                  fontsize=7.2,color="#445965")
    handles=[Line2D([0],[0],color=c,ls=ls,lw=1.5,label=model) for model,(c,ls) in style.items()]
    handles.append(Line2D([0],[0],color="#18252D",ls="none",marker="o",ms=4,
                          mfc="white",mew=.85,label="Hata et al."))
    fig.legend(handles=handles,loc="upper center",bbox_to_anchor=(.554,.989),
               frameon=False,ncol=3,fontsize=8.0,columnspacing=1.0,
               handlelength=1.65,handletextpad=.44,borderaxespad=0)
    out.mkdir(parents=True,exist_ok=True)
    for suffix in ("pdf","png"):
        fig.savefig(out/f"lowre_wall.{suffix}",dpi=450,facecolor="white")
    plt.close(fig)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,default=Path(__file__).resolve().parent.parent/"figs")
    make_figure(parser.parse_args().out)
