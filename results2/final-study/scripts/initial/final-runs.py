"""Continue the selected blockMesh cases and vary inlet turbulence on the medium grid."""

import csv
import json
import os
from pathlib import Path
import re
import runpy
import shutil
import subprocess
import sys
from types import SimpleNamespace
from unittest.mock import patch

from analysis import surface
from foam.dictionaries import write_case
import study


RUN = Path(__file__).resolve().parent
BASE = RUN.parent / "mech600-grid-study-20261124" / "results2"
MATRIX = {
    "medium_SST-LM_Tu010": ("medium_SST-LM", "low_lm_016", 0.10),
    "medium_SST-LM_Tu016": ("medium_SST-LM", "low_lm_016", None),
    "medium_SST-LM_Tu100": ("medium_SST-LM", "low_lm_016", 1.00),
    "fine_SST_Tu016": ("fine/fine_SST", "low_sst_016", None),
    "fine_SST-LM_Tu016": ("fine/fine_SST-LM", "low_lm_016", None),
}
PREVIOUS = 7000
END = 12000
WRITE = 250
SUPPORT = runpy.run_path(str(RUN / "run-study.py"))
progress = SUPPORT["progress"]
stream_solver = SUPPORT["stream_solver"]
mesh_fingerprint = SUPPORT["mesh_fingerprint"]
run_logged = study.run_logged


def archive_source(name):
    folder, case_id, _ = MATRIX[name]
    return BASE / folder / (Path(folder).name + ".tar.gz"), Path("cases") / case_id


def prepare(name, work):
    archive, source = archive_source(name)
    subprocess.run(["tar", "-xzf", str(archive), "-C", str(work)], check=True)
    source = work / source
    spec = json.loads((source / "case.json").read_text())
    status = json.loads((source / "run-status.json").read_text())
    _, _, changed_tu = MATRIX[name]
    ranks = 7 if name.startswith("fine") else 4
    assert spec["nprocs"] == ranks == int(os.environ["SLURM_NTASKS"])
    assert spec["mesh_backend"] == "blockMesh" and spec["wall_treatment"] == "resolved"
    assert spec["reynolds"] == 130000 and spec["radius"] == 25 and spec["tu"] == 0.16
    assert spec["length_scale"] == 0.01 and spec["initialization"] == "uniform"
    assert status["mesh_checked"] and status["latest_iteration"] == PREVIOUS
    spec.update(iterations=END, write_interval=WRITE, id=name)
    if changed_tu is None:
        case = source
        subprocess.run(["decomposePar", "-case", str(case), "-time", str(PREVIOUS), "-force"],
                       check=True, stdout=subprocess.DEVNULL)
        fields = [p.name for p in (case / "0").iterdir() if p.is_file() and p.name != "phi"]
        assert study.checkpoint(case, ranks, fields) == PREVIOUS
        status["decomposed"] = True
        start = PREVIOUS
    else:
        spec["tu"] = changed_tu
        case = work / name
        write_case(case, spec, flavor=spec["flavor"], nprocs=ranks, end_time=END, write_interval=WRITE)
        # Keep the exact baseline mesh, numerical schemes, and function objects.
        for directory in ("constant", "system"):
            shutil.copytree(source / directory, case / directory, dirs_exist_ok=True)
        shutil.copyfile(source / "mesh.json", case / "mesh.json")
        status = {key: status[key] for key in ("mesh_checked", "mesh_geometry_audit")}
        start = 0
        study.set_stage(case, start, spec["warmup"], WRITE, "startup")

    control = case / "system" / "controlDict"
    contents, count = re.subn(r"(?m)^(purgeWrite\s+)\d+;", r"\g<1>9;", control.read_text())
    assert count == 1
    control.write_text(contents)
    study.save_json(case / "run-status.json", status)
    fingerprint = mesh_fingerprint(case / "constant" / "polyMesh")
    progress(name, f"Mesh SHA-256 {fingerprint}; {ranks} ranks; inlet Tu {spec['tu']:.2f}%; start {start:,}.")
    return case, spec, start


def analyze(name, case, spec, output):
    report = output / f"report-{END}"
    report.mkdir()
    checkpoints = list(range(END - 2000, END + 1, WRITE))
    missing = [str(step) for step in checkpoints if not (case / str(step) / "p").is_file()]
    if missing:
        args = ["reconstructPar", "-case", str(case), "-time", ",".join(missing),
                "-fields", "(p yPlus wallShearStress)"]
        run_logged(args, case, "log.reconstruct-wall", os.environ)
    history = []
    for step in checkpoints:
        with patch.object(surface, "latest_time", return_value=case / str(step)):
            rows, _ = surface.surface_rows(case, spec)
        metrics = surface.surface_metrics(rows, spec["wall_treatment"])
        history.append({"iteration": step, **{key: metrics.get(key) for key in
                       ("x_sep_over_c", "x_reatt_over_c", "upper_separation_intervals", "y_plus_max_upper")}})
    with (report / "reattachment-history.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=history[0].keys())
        writer.writeheader()
        writer.writerows(history)
    subprocess.run([sys.executable, str(RUN / "analysis" / "analyze.py"), str(case),
                    "--out", str(report), "--plots"], check=True)
    with (report / "summary.csv").open(newline="") as stream:
        summary = next(csv.DictReader(stream))
    progress(name, f"Final diagnostics saved. x_r/c={summary.get('x_reatt_over_c') or 'none'}; "
                   f"upstream Tu={summary.get('probe_tu_pct') or 'unavailable'}%; "
                   f"force plateau={summary.get('force_plateau', 'undetermined')}.")


def main(name, work):
    output = RUN / name
    output.mkdir()
    case, spec, start = prepare(name, work)
    for log_name in ("log.warmup", "log.solve"):
        source = case / log_name
        target = output / log_name
        if source.is_file():
            shutil.copyfile(source, target)
        if source.exists() or source.is_symlink():
            source.unlink()
        source.symlink_to(target)

    def with_progress(command, case_dir, filename, environment):
        if filename == "log.warmup":
            stream_solver(name, 0, spec["warmup"], WRITE, command, case_dir, filename, environment)
        elif filename == "log.solve":
            stream_solver(name, max(start, spec["warmup"]), END, WRITE, command, case_dir, filename, environment)
        else:
            run_logged(command, case_dir, filename, environment)

    study.run_logged = with_progress
    study.run_case(case, spec, SimpleNamespace(resume=bool(start), mesh_only=False, launcher="mpirun", mpi_type=None))
    progress(name, f"Solver complete. Recovering wall diagnostics at nine checkpoints.")
    analyze(name, case, spec, output)
    files = ["0", "constant", "system", str(END), "postProcessing", "airfoil.foam",
             "case.json", "mesh.json", "run-status.json"]
    partial = output / "case.tar.gz.part"
    subprocess.run(["tar", "-czf", str(partial), "-C", str(case), *files], check=True)
    subprocess.run(["tar", "-tzf", str(partial)], stdout=subprocess.DEVNULL, check=True)
    partial.replace(output / "case.tar.gz")
    progress(name, "DONE. Reports and final restart archive saved.")


if __name__ == "__main__":
    if sys.argv[1:] == ["--check"]:
        for name in MATRIX:
            archive, _ = archive_source(name)
            assert archive.is_file(), archive
        print("Five case inputs found.")
    else:
        main(sys.argv[1], Path(sys.argv[2]))
