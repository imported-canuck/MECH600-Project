"""Plot signed SST force errors against Ladson and reattachment against Hata."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


HERE = Path(__file__).resolve().parent
INK = "#243943"
MUTED = "#52626c"
GUIDE = "#e1e8e9"
TEAL = "#066c61"
BLUE = "#206580"
RUST = "#a54529"
GRIDS = ("L0", "L1", "L2")
POSITIONS = (2, 1, 0)


def read_table(name):
    with (HERE / "cache" / name).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def marker(symbol, colour, filled):
    return Line2D([], [], linestyle="none", marker=symbol, color=colour,
                  markersize=4.8, markerfacecolor=colour if filled else "white",
                  markeredgewidth=1.0)


def main():
    # Both series represent final-2,000 means at 10 degrees. Keep auxiliary
    # SA, 200c and wall-function cases out of the two matched SST grid series.
    high = {(row["series"], row["grid"]): row for row in read_table("highre_endpoints.csv")
            if row["case"] == "sst_" + row["grid"]}
    locations = {(row["model"], row["grid"]): 100 * float(row["xr_over_c"])
                 for row in read_table("lowre_cases.csv")
                 if float(row["nominal_tu_pct"]) == .16}

    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 8.6, "pdf.fonttype": 42,
        "axes.linewidth": .55, "axes.spines.top": False, "axes.spines.right": False,
        "axes.spines.left": False, "axes.edgecolor": "#9cabaf", "axes.labelcolor": INK,
        "text.color": INK, "xtick.color": MUTED, "ytick.color": INK,
    })
    # Width equals the 0.9-textwidth title-page box on US Letter.
    fig = plt.figure(figsize=(5.85, 2.17), facecolor="white")
    lift, drag, wall = [fig.add_axes((left, .24, width, .44))
                        for left, width in ((.108, .225), (.393, .221), (.687, .299))]
    for ax in (lift, drag, wall):
        ax.set(ylim=(-.40, 2.40), yticks=POSITIONS)
        ax.set_axisbelow(True)
        ax.tick_params(axis="y", length=0, labelleft=False)
        ax.tick_params(axis="x", length=2.5, width=.6, pad=3, labelsize=8)
        ax.grid(axis="y", linewidth=.60, color=GUIDE)
    lift.set_yticklabels(("Coarse", "Medium", "Fine"))
    lift.tick_params(axis="y", labelleft=True, pad=5, labelsize=8.4)
    lift.set(xlim=(-2.06,.06), xticks=(-2,-1,0), xlabel="Lift error (%)")
    drag.set(xlim=(-1.2,31.5), xticks=(0,10,20,30), xlabel="Drag error (%)")
    wall.set(xlim=(0,21.5), xticks=(0,5,10,15,20), xlabel="Reattachment (% chord)")

    for ax, column, labelside in ((lift, "cl_error_pct", 1), (drag, "cd_error_pct", -1)):
        ax.axvline(0, color="#95a3a6", lw=.7, ls=(0,(1,2.5)), zorder=1)
        for grid, y in zip(GRIDS, POSITIONS):
            old = float(high["original",grid][column])
            new = float(high["accepted",grid][column])
            ax.plot((old,new), (y,y), lw=1.6, color="#86a79f", zorder=2)
            ax.plot(old,y,"o",ms=5,mfc="white",mec=MUTED,mew=1.0,zorder=3)
            ax.plot(new,y,"o",ms=5,mfc=TEAL,mec=TEAL,mew=.7,zorder=3)
            signed = f"{new:+.2f}".replace("-", "−")
            ax.annotate(signed,(new,y),xytext=(labelside*4.6,0),
                        textcoords="offset points", ha="left" if labelside==1 else "right",
                        va="center",fontsize=7.9, color=TEAL,
                        bbox={"facecolor":"white","edgecolor":"none","pad":.2})
    wall.axvline(10, color=MUTED, lw=1, ls=(0,(3,2)), zorder=1)
    for grid,y in zip(GRIDS,POSITIONS):
        for model,colour,symbol in (("SST",BLUE,"s"),("SST-LM",RUST,"o")):
            wall.plot(locations[model,grid], y, marker=symbol, markersize=5.1,
                      color=colour,linestyle="none")

    for left,title,detail in (
        (.108,"Tripped boundary layer",r"$Re_c=6.0\times10^6$  ·  Ladson = 0% error"),
        (.687,"Natural transition",r"$Re_c=1.3\times10^5$")):
        fig.text(left,.94,title, ha="left",va="center",fontsize=11,fontweight="semibold")
        fig.text(left,.83,detail, ha="left",va="center",fontsize=8.6,color=MUTED)
    opts = dict(loc="center left", frameon=False, fontsize=8.2, handletextpad=.36,
                columnspacing=.65, handlelength=1.2, borderaxespad=0, borderpad=0)
    fig.legend([marker("o",MUTED,False),marker("o",TEAL,True)],
               ["Original SST","SST at force plateau"], ncol=2,
               bbox_to_anchor=(.10,.729), **opts)
    fig.legend([marker("s",BLUE,True),marker("o",RUST,True),
                Line2D([],[],color=MUTED,lw=1,ls=(0,(3,2)))],
               ["SST","SST-LM","Hata"], ncol=3, bbox_to_anchor=(.678,.729), **opts)
    for ext in ("pdf", "png"):
        fig.savefig(HERE.parent / "figs" / f"graphical_abstract.{ext}",dpi=360)
    plt.close(fig)


if __name__ == "__main__":
    main()
