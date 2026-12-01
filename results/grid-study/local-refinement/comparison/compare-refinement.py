"""Compare the original and locally refined low-Re OpenFOAM reports."""

import argparse
import csv
from dataclasses import dataclass
from math import isfinite
from pathlib import Path
import re
from statistics import fmean

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch


MODELS = {"SST": "low_sst_016", "SST-LM": "low_lm_016"}
CHORD_MM = 200.0
MATCH_ITERATION = 7000
LATE_SPAN_TARGET_MM = 0.4
FORCE_TARGETS = {"cl": 1e-4, "cd": 1e-5}
STYLES = {
    "Original medium": {"color": "#4f595f", "linestyle": "--"},
    "Locally refined": {"color": "#17678d", "linestyle": "-"},
}
REFERENCE_COLOR = "#a96115"


def records(path):
    if not path.is_file():
        return []
    with path.open(newline="", encoding="utf-8-sig") as stream:
        return list(csv.DictReader(stream))


def number(value):
    if value in (None, "", "None"):
        return None
    result = float(value)
    return result if isfinite(result) else None


def field_pairs(rows, x, y, after=0):
    pairs = [(number(row.get(x)), number(row.get(y))) for row in rows]
    return sorted((a, b) for a, b in pairs if a is not None and b is not None and a >= after)


def interpolate(points, target):
    for (before, first), (after, second) in zip(points, points[1:]):
        if before <= target <= after and after > before:
            return first + (second - first) * (target - before) / (after - before)
    return None


def difference(left, right, scale=1):
    return (left - right) * scale if left is not None and right is not None else None


@dataclass
class CaseReport:
    model: str
    grid: str
    iteration: int
    stats: dict
    history: list
    surface: list
    forces: list
    residuals: list

    def wall(self, key):
        upper = [row for row in self.surface if row["side"] == "upper"]
        return field_pairs(upper, "x_over_c", key)


def load_report(path, model, grid, iteration):
    data = records(path / "summary.csv")
    if not data:
        print(f"No completed summary at {path}")
        return None
    stats = data[0]
    expected_id = MODELS[model]
    if stats.get("id") != expected_id or number(stats.get("final_iteration")) != iteration:
        raise ValueError(f"The case identity or final iteration disagrees with {path / 'summary.csv'}.")
    history = records(path / "reattachment-history.csv")
    surface = records(path / f"{expected_id}_surface.csv")
    if any(number(row.get("time")) != iteration for row in surface):
        raise ValueError(f"The surface data disagree with the iteration in {path}.")
    return CaseReport(model, grid, iteration, stats, history, surface,
                      records(path / f"{expected_id}_force_history.csv"),
                      records(path / f"{expected_id}_residuals.csv"))


def load_cases(baseline, refined):
    cases = []
    for model in MODELS:
        baseline_case = load_report(baseline / f"medium_{model}" / f"report-{MATCH_ITERATION}",
                                    model, "Original medium", MATCH_ITERATION)
        if baseline_case:
            cases.append(baseline_case)
        candidates = []
        for folder in (refined / model).glob("report-*"):
            match = re.fullmatch(r"report-(\d+)", folder.name)
            if folder.is_dir() and match:
                candidates.append((int(match[1]), folder))
        for iteration, path in sorted(candidates):
            if case := load_report(path, model, "Locally refined", iteration):
                cases.append(case)
    if not any(case.grid == "Locally refined" for case in cases):
        raise ValueError(f"No completed refined reports found in {refined}.")
    return cases


def experiment(baseline):
    row = records(baseline / "medium_SST" / f"report-{MATCH_ITERATION}" / "hata_bubble_reference.csv")[0]
    return {
        "sep_min": float(row["sep_min_x_over_c"]),
        "sep_max": float(row["sep_max_x_over_c"]),
        "reatt": float(row["reatt_approx_x_over_c"]),
    }


def summary_rows(cases, reference):
    for case in cases:
        separation, reattachment = (number(case.stats.get(field)) for field in
                                     ("x_sep_over_c", "x_reatt_over_c"))
        cp = case.wall("cp")
        cp_06, cp_10, cp_15 = (interpolate(cp, position) for position in (.06, .10, .15))
        # Use the same three retained samples in the 500-iteration window.
        late_rows = [row for row in case.history if case.iteration - 500 <= int(row["iteration"]) <= case.iteration]
        late_pairs = field_pairs(late_rows, "iteration", "x_reatt_over_c")
        late_locations = [value for _, value in late_pairs]
        expected_checkpoints = [case.iteration - 500, case.iteration - 250, case.iteration]
        complete_window = [step for step, _ in late_pairs] == expected_checkpoints
        span = (max(late_locations) - min(late_locations)) * CHORD_MM if complete_window else None
        error = difference(reattachment, reference["reatt"], CHORD_MM)
        row = {
            "model": case.model,
            "grid": case.grid,
            "iteration": case.iteration,
            "cells": case.stats.get("cells"),
            "x_sep_over_c": separation,
            "x_reatt_over_c": reattachment,
            "bubble_length_over_c": difference(reattachment, separation),
            "separation_in_hata_range": reference["sep_min"] <= separation <= reference["sep_max"] if separation is not None else None,
            "x_reatt_minus_hata_mm": error,
            "x_reatt_error_hata_abs_mm": abs(error) if error is not None else None,
            "late_reatt_samples": len(late_locations),
            "late_reatt_mean_over_c": fmean(late_locations) if complete_window else None,
            "late_reatt_min_over_c": min(late_locations) if complete_window else None,
            "late_reatt_max_over_c": max(late_locations) if complete_window else None,
            "late_reatt_span_mm": span,
            "late_reatt_meets_0p4mm_target": span <= LATE_SPAN_TARGET_MM if span is not None else None,
            "cp_xc_0p06_upper": cp_06,
            "cp_xc_0p10_upper": cp_10,
            "cp_xc_0p15_upper": cp_15,
            "cp_rise_0p06_to_0p10_upper": difference(cp_10, cp_06),
            "cp_rise_0p10_to_0p15_upper": difference(cp_15, cp_10),
        }
        for key in ("cl", "cd", "cl_range", "cd_range", "force_plateau", "window_span",
                    "last_max_initial_residual", "normalized_flux_imbalance", "probe_tu_pct",
                    "y_plus_max_upper", "y_plus_max_lower", "core_hours", "wall_seconds",
                    "upper_separation_intervals", "mesh_geometry_audit"):
            row[key] = case.stats.get(key)
        for coefficient, target in FORCE_TARGETS.items():
            measured = number(case.stats.get(f"{coefficient}_range"))
            row[f"{coefficient}_range_over_plateau_target"] = measured / target if measured is not None else None
        yield row


def comparison_rows(summary):
    for model in MODELS:
        selected = [row for row in summary if row["model"] == model]
        baseline = next((row for row in selected if row["grid"] == "Original medium"), None)
        refined = [row for row in selected if row["grid"] == "Locally refined"]
        matched = next((row for row in refined if row["iteration"] == MATCH_ITERATION), None)
        pairs = []
        if baseline and matched:
            pairs.append(("Match iteration, change mesh", baseline, matched))
        if len(refined) >= 2:
            pairs.append(("Hold mesh, continue iterations", refined[0], refined[-1]))
        for label, before, after in pairs:
            before_span, after_span = before["late_reatt_span_mm"], after["late_reatt_span_mm"]
            ranges_overlap = None
            if before_span is not None and after_span is not None:
                ranges_overlap = (after["late_reatt_min_over_c"] <= before["late_reatt_max_over_c"] and
                                  before["late_reatt_min_over_c"] <= after["late_reatt_max_over_c"])
            yield {
                "model": model,
                "comparison": label,
                "from_iteration": before["iteration"],
                "to_iteration": after["iteration"],
                "delta_x_sep_mm": difference(after["x_sep_over_c"], before["x_sep_over_c"], CHORD_MM),
                "delta_x_reatt_mm": difference(after["x_reatt_over_c"], before["x_reatt_over_c"], CHORD_MM),
                "delta_late_reatt_mean_mm": difference(after["late_reatt_mean_over_c"], before["late_reatt_mean_over_c"], CHORD_MM),
                "late_reatt_ranges_overlap": ranges_overlap,
                "decrease_in_abs_hata_error_mm": difference(before["x_reatt_error_hata_abs_mm"], after["x_reatt_error_hata_abs_mm"]),
                "from_late_reatt_span_mm": before_span,
                "to_late_reatt_span_mm": after_span,
                "delta_cp_rise_0p06_to_0p10": difference(after["cp_rise_0p06_to_0p10_upper"], before["cp_rise_0p06_to_0p10_upper"]),
                "delta_cl": difference(number(after["cl"]), number(before["cl"])),
                "delta_cd": difference(number(after["cd"]), number(before["cd"])),
            }


def write_csv(path, rows):
    if not rows:
        return
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def save(figure, output, name):
    for extension in ("png", "pdf"):
        figure.savefig(output / f"{name}.{extension}", dpi=240, bbox_inches="tight")
    plt.close(figure)


def plot_surface(cases, reference, output):
    figure, axes = plt.subplots(2, 2, figsize=(10, 6.5), sharex=True, sharey="row")
    figure.suptitle("Suction-side wall profiles · NACA 0012 at Re = 130,000", fontweight="bold")
    x_limits = (.005, .18)
    cf_values = [value for case in cases for x, value in case.wall("cf") if x_limits[0] <= x <= x_limits[1]]
    lines = {}
    for column, model in enumerate(MODELS):
        axes[0, column].set_title(model, fontweight="bold")
        for row, key in enumerate(("cp", "cf")):
            axis = axes[row, column]
            for case in (case for case in cases if case.model == model):
                if points := case.wall(key):
                    style = STYLES[case.grid].copy()
                    if case.grid == "Locally refined" and case.iteration != MATCH_ITERATION:
                        style.update(color="#68a5bf", linestyle="-.")
                    label = f"{case.grid} · {case.iteration:,}"
                    line, = axis.plot(*zip(*points), lw=1.7, **style, label=label)
                    lines[label] = line
            axis.axvspan(reference["sep_min"], reference["sep_max"], color=REFERENCE_COLOR, alpha=.12)
            axis.axvline(reference["reatt"], color=REFERENCE_COLOR, linestyle=":", lw=1.3)
            if key == "cf":
                axis.axhline(0, color="#727c83", lw=.65)
                if cf_values:
                    axis.set_ylim(min(cf_values) - .003, max(cf_values) + .003)
            axis.set_xlim(*x_limits)
        axes[1, column].set_xlabel("Chord position, $x/c$")
    axes[0, 0].invert_yaxis()
    axes[0, 0].set_ylabel("Pressure coefficient, $C_p$")
    axes[1, 0].set_ylabel("Signed skin friction, $C_f$")
    figure.legend(handles=[*lines.values(), Patch(color=REFERENCE_COLOR, alpha=.12, label="Hata separation range"),
                           Line2D([], [], color=REFERENCE_COLOR, linestyle=":", label="Hata approximate reattachment")],
                  loc="lower center", ncol=3, frameon=False, fontsize=9)
    figure.subplots_adjust(bottom=.17, hspace=.20, wspace=.16)
    save(figure, output, "wall-profiles")


def plot_location(cases, reference, output):
    figure, axes = plt.subplots(2, 2, figsize=(10, 6.4), sharex=True, sharey="row")
    figure.suptitle("Separation and reattachment at saved SIMPLE iterations", fontweight="bold")
    for column, model in enumerate(MODELS):
        axes[0, column].set_title(model, fontweight="bold")
        for row, key in enumerate(("x_sep_over_c", "x_reatt_over_c")):
            axis = axes[row, column]
            for case in (case for case in cases if case.model == model):
                if points := field_pairs(case.history, "iteration", key):
                    marker = "o" if case.grid == "Locally refined" else "s"
                    axis.plot(*zip(*points), marker=marker, ms=4, lw=1.5, **STYLES[case.grid])
            axis.axvline(MATCH_ITERATION, color="#9ba5ab", linestyle=":", lw=1)
        axes[0, column].axhspan(reference["sep_min"], reference["sep_max"], color=REFERENCE_COLOR, alpha=.12)
        axes[1, column].axhline(reference["reatt"], color=REFERENCE_COLOR, linestyle=":", lw=1.3)
        axes[1, column].set_xlabel("SIMPLE iteration")
    axes[0, 0].set_ylabel("First separation, $x_s/c$")
    axes[1, 0].set_ylabel("First reattachment, $x_r/c$")
    figure.legend(handles=[Line2D([], [], marker="s", **STYLES["Original medium"], label="Original medium"),
                           Line2D([], [], marker="o", **STYLES["Locally refined"], label="Locally refined"),
                           Patch(color=REFERENCE_COLOR, alpha=.12, label="Hata separation range"),
                           Line2D([], [], color=REFERENCE_COLOR, linestyle=":", label="Hata approximate reattachment"),
                           Line2D([], [], color="#9ba5ab", linestyle=":", label="Matched comparison at 7,000")],
                  loc="lower center", ncol=3, frameon=False, fontsize=9)
    figure.subplots_adjust(bottom=.18, hspace=.23, wspace=.15)
    save(figure, output, "bubble-iteration-history")


def latest_cases(cases, model):
    for grid in STYLES:
        same_grid = [case for case in cases if case.model == model and case.grid == grid]
        if same_grid:
            yield max(same_grid, key=lambda case: case.iteration)


def plot_solver(cases, output):
    figure, axes = plt.subplots(3, 2, figsize=(10, 8.2), sharex=True, sharey="row")
    figure.suptitle("Force and pressure residual histories", fontweight="bold")
    for column, model in enumerate(MODELS):
        axes[0, column].set_title(model, fontweight="bold")
        for row, key in enumerate(("cl", "cd", "p")):
            axis = axes[row, column]
            for case in latest_cases(cases, model):
                data = case.residuals if key == "p" else case.forces
                points = field_pairs(data, "time", key, after=1500)
                if key == "p":
                    points = [(iteration, value) for iteration, value in points if value > 0]
                if points:
                    axis.plot(*zip(*points), lw=1, **STYLES[case.grid])
            axis.axvline(MATCH_ITERATION, color="#9ba5ab", linestyle=":", lw=1)
        axes[2, column].set_yscale("log")
        axes[2, column].set_xlabel("SIMPLE iteration")
    for axis, name in zip(axes[:, 0], ("Lift, $C_L$", "Drag, $C_D$", "Initial pressure residual")):
        axis.set_ylabel(name)
    handles = [Line2D([], [], **style, label=name) for name, style in STYLES.items()]
    handles.append(Line2D([], [], color="#9ba5ab", linestyle=":", label="Matched comparison at 7,000"))
    figure.legend(handles=handles, loc="lower center", ncol=3, frameon=False)
    figure.subplots_adjust(bottom=.115, hspace=.22, wspace=.15)
    save(figure, output, "force-and-residual-histories")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, required=True)
    parser.add_argument("--refined", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    arguments = parser.parse_args()
    cases = load_cases(arguments.baseline, arguments.refined)
    reference = experiment(arguments.baseline)
    summary = list(summary_rows(cases, reference))
    arguments.out.mkdir(parents=True, exist_ok=True)
    write_csv(arguments.out / "case-summary.csv", summary)
    write_csv(arguments.out / "paired-comparisons.csv", list(comparison_rows(summary)))
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.grid": True, "grid.alpha": .18, "pdf.fonttype": 42})
    plot_surface(cases, reference, arguments.out)
    plot_location(cases, reference, arguments.out)
    plot_solver(cases, arguments.out)
    print(f"Compared {len(summary)} archived reports in {arguments.out.resolve()}")


if __name__ == "__main__":
    main()
