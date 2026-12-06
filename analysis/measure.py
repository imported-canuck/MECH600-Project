"""Post-process new runs with the definitions used in the NACA 0012 report."""
import argparse
import csv
import json
from pathlib import Path
import sys

import numpy as np

from surface import surface_rows, surface_metrics


def forces(case):
    """Return the final two 2000-iteration windows, respecting restarts."""
    segments = sorted((case / "postProcessing/forceCoeffs").glob("*/coefficient.dat"),
                      key=lambda f: float(f.parent.name))
    if not segments:
        raise ValueError(f"No forceCoeffs history in {case}")
    history = {}
    for file in segments:
        start = float(file.parent.name)
        # A restarted solution can supersede a longer, abandoned segment.
        history = {t: row for t, row in history.items() if t <= start}
        with file.open() as stream:
            for line in stream:
                fields = line.lstrip("# ").split()
                if fields and fields[0] == "Time" and {"Cl", "Cd"} <= set(fields):
                    columns = [fields.index(name) for name in ("Time", "Cl", "Cd")]
                    break
            else:
                raise ValueError(f"Missing named Cl/Cd columns in {file}")
            for line in stream:
                if line.strip() and not line.lstrip().startswith("#"):
                    fields = line.split()
                    t, lift, drag = (float(fields[i]) for i in columns)
                    history[t] = (lift, drag)
    times = sorted(history)[-4000:]
    if len(times) != 4000 or not np.all(np.diff(times) == 1):
        raise ValueError("The high-Re plateau test requires 4000 consecutive outer iterations.")
    a, b = np.split(np.asarray([history[t] for t in times]), 2)
    if not np.isfinite([a, b]).all():
        raise ValueError("Nonfinite force value in the two windows")
    means = b.mean(axis=0)
    ratio = np.maximum.reduce([np.ptp(a, axis=0), np.ptp(b, axis=0),
                               np.abs(means - a.mean(axis=0))]) / [1e-4, 1e-5]
    return means, ratio, times[-1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="mode", required=True)
    high = sub.add_parser("forces", help="High-Re final means and plateau ratios")
    high.add_argument("case", type=Path)
    gci = sub.add_parser("gci", help="High-Re three-grid Richardson study, r=1.5")
    for grid in ("coarse", "medium", "fine"):
        gci.add_argument(grid, type=Path)
    low = sub.add_parser("wall", help="Low-Re latest reconstructed ASCII wall fields")
    low.add_argument("case", type=Path)
    low.add_argument("--csv", type=Path, help="Write Cp, signed Cf and y+ for both surfaces")
    args = parser.parse_args()
    if args.mode == "wall":
        rows, errors = surface_rows(args.case, {"chord": 0.2, "speed": 10.0})
        if errors:
            raise ValueError("; ".join(errors))
        if args.csv:
            args.csv.parent.mkdir(parents=True, exist_ok=True)
            with args.csv.open("w", newline="") as stream:
                writer = csv.DictWriter(stream, fieldnames=rows[0])
                writer.writeheader()
                writer.writerows(rows)
        print(json.dumps(surface_metrics(rows, "resolved"), indent=2))
    elif args.mode == "forces":
        mean, ratio, end = forces(args.case)
        writer = csv.writer(sys.stdout)
        writer.writerow(["iteration", "Cl", "Cd", "R_L", "R_D", "pass_both"])
        writer.writerow([end, *mean, *ratio, bool(np.all(ratio <= 1))])
    else:
        results = [forces(c) for c in (args.coarse, args.medium, args.fine)]
        if any((ratios > 1).any() for _, ratios, _ in results):
            raise ValueError("A force failed its plateau test. Extend that run before GCI.")
        coarse, medium, fine = [means for means, _, _ in results]
        d21, d32 = medium - fine, coarse - medium
        if np.any(d21 * d32 <= 0) or np.any(np.abs(d21) >= np.abs(d32)) or np.any(fine == 0):
            raise ValueError("These means do not support the report's monotonic three-grid GCI.")
        q = d32 / d21
        writer = csv.writer(sys.stdout)
        writer.writerow(["quantity", "observed_order", "richardson_limit", "fine_GCI_percent"])
        writer.writerows(zip(("Cl", "Cd"), np.log(q) / np.log(1.5), fine - d21 / (q-1),
                             125 * np.abs(d21 / fine) / (q-1)))


if __name__ == "__main__":
    main()
