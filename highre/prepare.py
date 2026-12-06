"""Prepare an original-series high-Re case for OpenCFD OpenFOAM v2412."""

import argparse
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "mesh"))
from create_mesh import make_mesh


# Grid level, coarse reference first-cell height/chord, outer radius/chord
CASES = {
    "sst_L0": (0, 3e-6, 100),
    "sst_L1": (1, 3e-6, 100),
    "sst_L2": (2, 3e-6, 100),
    "sst_domain": (1, 3e-6, 200),
    "sa_L2": (2, 3e-6, 100),
    "sst_wf": (2, 1e-3, 100),
}


def replace_setting(path, old, new):
    text = path.read_text(encoding="utf-8")
    if text.count(old) != 1:
        raise ValueError(f"Expected a single {old!r} in {path}")
    path.write_text(text.replace(old, new), encoding="utf-8")


def prepare(name, root):
    destination = root / name
    if destination.exists():
        raise FileExistsError(f"Case already exists: {destination}")
    root.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=root) as scratch:
        case = Path(scratch) / name
        shutil.copytree(HERE / "case", case)
        fields = case / "0"
        (case / "0.orig").rename(fields)
        make_mesh(*CASES[name], case / "system" / "blockMeshDict")
        if name == "sst_domain":
            replace_setting(case / "system/fvSolution",
                            "nNonOrthogonalCorrectors 1;", "nNonOrthogonalCorrectors 0;")
        if name == "sa_L2":
            replace_setting(case / "constant/turbulenceProperties",
                            "RASModel        kOmegaSST;", "RASModel        SpalartAllmaras;")
            for field in ("k", "omega"):
                (fields / field).unlink()
            monitored = "(U p nuTilda)"
        else:
            (fields / "nuTilda").unlink()
            monitored = "(U p k omega)"
        replace_setting(case / "system/controlDict", "(U p k omega nuTilda)", monitored)
        if name == "sst_wf":
            replace_setting(fields / "nut", "nutLowReWallFunction", "nutkWallFunction")
            replace_setting(fields / "k", "fixedValue", "kqRWallFunction")
        case.rename(destination)
    print(f"Prepared {destination}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=list(CASES) + ["all"])
    parser.add_argument("--out", required=True, type=Path, help="Parent directory for new cases")
    args = parser.parse_args()
    for name in CASES if args.case == "all" else (args.case,):
        prepare(name, args.out)
