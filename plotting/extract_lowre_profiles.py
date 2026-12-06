"""Build the low-Re case table and fine-grid upper-surface samples from postprocessed repeats."""

import argparse
import csv
from pathlib import Path


CACHE = Path(__file__).resolve().parent / "cache"
GRID = {"coarse": "L0", "medium": "L1", "fine": "L2"}
MODELS = {"kOmegaSST": "SST", "kOmegaSSTLM": "SST-LM"}


def read_rows(path):
    with path.open(encoding="utf-8-sig", newline="") as source:
        return list(csv.DictReader(source))


def write_rows(name, rows):
    with (CACHE / name).open("w", encoding="utf-8", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reports", nargs="+", type=Path,
                        help="Directories containing per-case summary.csv and *_surface.csv exports.")
    args = parser.parse_args()
    cases = {}
    surfaces = []
    summaries = sorted({path.resolve() for directory in args.reports
                        for path in directory.rglob("summary.csv")})
    for path in summaries:
        rows = read_rows(path)
        if len(rows) != 1 or rows[0].get("model") not in MODELS:
            continue
        row = rows[0]
        if (float(row["reynolds"]), float(row["alpha"]), float(row["radius"]),
            float(row["surface_time"])) != (130000, 10, 100, 12000):
            continue
        model, grid, tu = MODELS[row["model"]], GRID[row["level"]], float(row["tu"])
        key = (model, grid, tu)
        if key in cases:
            raise ValueError(f"Duplicate run for {key}: select a single set of reports.")
        cases[key] = dict(case=row["id"], model=model, grid=grid, nominal_tu_pct=tu,
                          probe_tu_pct=row["probe_tu_pct"], xs_over_c=row["x_sep_over_c"],
                          xr_over_c=row["x_reatt_over_c"], core_hours=row["core_hours"])
        if grid == "L2" and tu == 0.16:
            for station in read_rows(path.with_name(f"{row['id']}_surface.csv")):
                if station["side"] == "upper" and float(station["time"]) == 12000:
                    surfaces.append(dict(model=model, x_over_c=station["x_over_c"],
                                         cp=station["cp"], cf=station["cf"]))
    required = {(model, grid, 0.16) for model in MODELS.values() for grid in GRID.values()}
    required.update((model, "L1", 1.0) for model in MODELS.values())
    if missing := required - cases.keys():
        parser.error(f"Missing 12,000-iteration summaries for {sorted(missing)}")
    for model in MODELS.values():
        if sum(station["model"] == model for station in surfaces) != 225:
            parser.error(f"Expected 225 L2 upper-wall stations for {model}")
    surfaces.sort(key=lambda r: (r["model"], float(r["x_over_c"])))
    CACHE.mkdir(exist_ok=True)
    write_rows("lowre_cases.csv", list(cases.values()))
    write_rows("lowre_l2_surface.csv", surfaces)


if __name__ == "__main__":
    main()
