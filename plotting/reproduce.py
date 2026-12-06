"""Reproduce the graphical abstract and seven figures from the submitted CFD study."""

import argparse
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
CACHE = HERE / "cache"
TAG = "figure-inputs-v1"
INPUTS = (
    "data/highre_endpoints.csv",
    "data/highre_force_history.npz",
    "data/highre_L1_matched_residuals.npz",
    "data/highre_L2_wall_resolution.npz",
    "data/highre_mesh.npz",
    "data/highre_pressure_surface.csv",
    "data/highre_pressure_terminal.csv",
    "data/lowre_cases.csv",
    "lowre_l2_surface.csv",
    "lowre_reverse.npz",
)
PLOTS = (
    "plot_graphical_abstract.py",
    "plot_highre_mesh.py",
    "plot_highre_convergence.py",
    "plot_highre_validation.py",
    "plot_highre_pressure_budget.py",
    "plot_lowre_wall.py",
    "lowre_reverse.py",
    "plot_sensitivity.py",
)


def restore():
    CACHE.mkdir(exist_ok=True)
    with TemporaryDirectory(dir=CACHE) as directory:
        temporary = Path(directory)
        for source in INPUTS:
            blob = f"{TAG}:figure-inputs/{source}"
            result = subprocess.run(["git", "-C", str(ROOT), "cat-file", "blob", blob],
                                    capture_output=True)
            if result.returncode:
                raise SystemExit(f"Cannot read {blob}. The submission requires the full Git "
                                 f"history including {TAG}.\n{result.stderr.decode(errors='replace')}")
            (temporary / Path(source).name).write_bytes(result.stdout)
        for file in temporary.iterdir():
            file.replace(CACHE / file.name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--from-cache", action="store_true",
                        help="Use existing plotting/cache inputs, e.g. after processing a repeat run.")
    args = parser.parse_args()
    if not args.from_cache:
        restore()
    missing = [Path(name).name for name in INPUTS if not (CACHE / Path(name).name).is_file()]
    if missing:
        parser.error("Missing figure inputs in plotting/cache: " + ", ".join(missing))
    figures = ROOT / "figs"
    figures.mkdir(exist_ok=True)
    for script in PLOTS:
        print(f"Rendering {script}", flush=True)
        subprocess.run([sys.executable, str(HERE / script)], check=True)
    print(f"Wrote figures to {figures}")


if __name__ == "__main__":
    main()
