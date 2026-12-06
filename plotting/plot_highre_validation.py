"""Paired high-Re force errors and eight-rank costs; run from any directory."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


ROOT = Path(__file__).resolve().parent
ORIGINAL = "#525d64"
ACCEPTED = "#006c81"
INK = "#253742"
ROWS = [
    ("sst_L0", "SST coarse"),
    ("sst_L1", "SST medium"),
    ("sst_L2", "SST fine"),
    ("sst_domain", "SST medium, 200$c$"),
    ("sa_L2", "SA fine"),
    ("sst_wf", "SST fine, wall func."),
]
LADSON = {"cl": 1.0672326732673267, "cd": 0.01166089108910891}


def fine_gci_percent_of_reference(data, quantity):
    coarse, medium, fine = [float(data[("accepted", f"sst_L{i}")][quantity]) for i in range(3)]
    ratio = (coarse - medium) / (medium - fine)
    absolute_gci = 1.25 * abs(fine - medium) / (ratio - 1)
    return 100 * absolute_gci / LADSON[quantity]


def main():
    with (ROOT / "cache/highre_endpoints.csv").open(newline="", encoding="utf-8-sig") as stream:
        data = {(r["series"], r["case"]): r for r in csv.DictReader(stream)}
    plt.rcParams.update({"font.family": "DejaVu Sans", "mathtext.fontset": "dejavusans",
                         "font.size": 8.5, "text.color": INK, "axes.labelcolor": INK,
                         "xtick.color": INK, "pdf.fonttype": 42, "axes.unicode_minus": True})
    fig = plt.figure(figsize=(6.45, 2.00), facecolor="white")
    headers = ("Configuration", "Lift error (%)", "Drag error (%)", "Total cost (core-h)")
    # Shared row coordinates keep the dot plots and the two cost columns aligned.
    panels = [fig.add_axes((x, .21, width, .57)) for x, width in
              ((.015, .225), (.263, .180), (.491, .253), (.780, .216))]
    ys = (5.2, 4.2, 3.2, 1.85, .85, -.15)
    for ax, title in zip(panels, headers):
        ax.set_ylim(-.65, 5.8)
        ax.set_yticks([])
        ax.set_title(title, fontsize=8.6, fontweight="semibold", loc="left", pad=4)
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.axhline(2.51, color="#ccd2d3", lw=.6, zorder=0)
    labels, lift, drag, cost = panels
    cost.title.set_visible(False)
    cost.set_title("", loc="left")
    cost.text(.50, 1.15, headers[-1], transform=cost.transAxes,
              ha="center", fontsize=8.4, weight="semibold")
    for x, title, color in ((.22, "Original", ORIGINAL), (.75, "Extended", ACCEPTED)):
        cost.text(x, 1.01, title, transform=cost.transAxes, ha="center", color=color, fontsize=8)
    for ax in (labels, cost):
        ax.set(xlim=(0, 1), xticks=[])
        ax.spines["bottom"].set_visible(False)
    for ax, quantity, limit, ticks in (
        (lift, "cl", (-2.25,.14), [-2,-1,0]),
        (drag, "cd", (-1.4,40), [0,10,20,30,40]),
    ):
        ax.set_xlim(limit)
        ax.grid(axis="x", color="#e4e9e9", lw=.6, zorder=-2)
        ax.axvline(0, lw=.65, color="#899790", zorder=0)
        ax.spines["bottom"].set_color("#9ca8aa")
        ax.spines["bottom"].set_linewidth(.6)
        ax.set_xticks(ticks)
        ax.tick_params(axis="x", labelsize=8, length=2.3, width=.6, pad=2)
        for y, (case, _) in zip(ys, ROWS):
            old = float(data[("original", case)][f"{quantity}_error_pct"])
            if ("accepted", case) in data:
                new = float(data[("accepted", case)][f"{quantity}_error_pct"])
                ax.plot([old, new], [y + .10, y - .10], color="#6d979f", lw=1.25, zorder=1)
                ax.plot(new, y-.10, marker="D", ms=4.3, color=ACCEPTED, zorder=3, mew=.5)
                if case == "sst_L2":
                    ax.errorbar(new, y-.10, xerr=fine_gci_percent_of_reference(data, quantity),
                                color=ACCEPTED, lw=1.15, capsize=3.1, capthick=.95, zorder=2)
                old_y = y + .10
            else:
                old_y = y
            ax.plot(old, old_y, marker="o", mfc="white", mec=ORIGINAL, mew=.95, ms=4.0, zorder=4)
    for y, (case, label) in zip(ys, ROWS):
        labels.text(0, y, label, va="center", fontsize=8.5)
        old_cost = float(data[("original", case)]["core_hours"])
        cost.text(.22, y, f"{old_cost:.1f}", color=ORIGINAL, va="center", ha="center")
        if ("accepted", case) in data:
            new_cost = float(data[("accepted", case)]["core_hours"])
            cost.text(.75, y, f"{new_cost:.2f}", color=ACCEPTED, va="center", ha="center")
        else:
            cost.text(.75, y, "—", color="#8e9a9f", va="center", ha="center")
    handles = [
        Line2D([], [], ls="", marker="o", mfc="white", mec=ORIGINAL, ms=4.5, label="Original, 12k"),
        Line2D([], [], ls="", marker="D", color=ACCEPTED, ms=4.3, label="Extended (0.50), force plateau"),
        lift.errorbar([], [], xerr=[.01], fmt="none", color=ACCEPTED, capsize=2.8,
                      lw=1, label="Fine-grid GCI"),
    ]
    fig.legend(handles=handles, ncol=3, loc="upper center", bbox_to_anchor=(.386, 1.027),
               fontsize=8.0, frameon=False, handlelength=1.35, handletextpad=.38,
               columnspacing=1.5)
    fig.text(.015, .025, "Extended costs sum all eight-core run segments through 25k (coarse), 30k (medium) or 50k (fine).",
             fontsize=8, color="#425560")
    out = ROOT.parent / "figs"
    out.mkdir(exist_ok=True)
    for ext in ("pdf","png"):
        fig.savefig(out / f"highre_validation.{ext}", dpi=375)
    plt.close(fig)


if __name__ == "__main__":
    main()
