"""Run matched SST cases using the pinned high-Re C-grid family."""

import csv
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from types import SimpleNamespace
from unittest.mock import patch
from zipfile import ZIP_DEFLATED, ZipFile

from analysis import surface
import study


ROOT = Path(__file__).resolve().parent
PIN = "e6532848d22b1728c72a01c0431b270ca182548e"
LOW_END = 25000
SEED_END = 15000
WRITE = 250
LEVEL_CELLS = {0: 36000, 1: 81000, 2: 181980}
LEVEL_NAMES = {0: "coarse", 1: "medium", 2: "fine"}
BASE_LOG = study.run_logged


def replace_one(path, pattern, replacement):
    text, count = re.subn(pattern, replacement, path.read_text())
    if count != 1:
        raise ValueError(f"Expected one match for {pattern!r} in {path.name}; found {count}")
    path.write_text(text)


def low_mesh(text):
    # Keep the x/c and y/c generator output and preserve the original 2 mm span.
    text, count = re.subn(r"(?m)^scale\s+1;", "scale 0.2;", text)
    if count != 1:
        raise ValueError("Unexpected mesh scale")
    coordinates, blocks = text.split("\nblocks\n", 1)
    blocks, edges = blocks.split("\nedges\n", 1)
    pattern = r"\(([-+\d.eE]+)\s+([-+\d.eE]+)\s+1\)"
    coordinates, vertices = re.subn(pattern, r"(\1 \2 0.01)", coordinates)
    edges, spline_points = re.subn(pattern, r"(\1 \2 0.01)", edges)
    if vertices != 19 or not spline_points:
        raise ValueError("Some back-plane mesh coordinates were not scaled")
    return coordinates + "\nblocks\n" + blocks + "\nedges\n" + edges


def fingerprint(mesh):
    digest = sha256()
    for name in ("boundary", "faces", "neighbour", "owner", "points"):
        digest.update(name.encode())
        digest.update((mesh / name).read_bytes())
    return digest.hexdigest()


def audit_mesh(case):
    allowed = (
        "High aspect ratio cells found",
        "Cells with small determinant",
        "Concave cells (using face planes) found",
    )
    warnings = []
    for name, flags in (("log.checkMesh.basic", ["-allTopology"]),
                        ("log.checkMesh", ["-allTopology", "-allGeometry"])):
        BASE_LOG(["checkMesh", *flags], case, name, os.environ)
        log = (case / name).read_text()
        findings = re.findall(r"^[ \t]*\*\*\*[ \t]*(.+)", log, flags=re.M)
        failed = re.search(r"Failed\s+(\d+)\s+mesh checks?", log)
        if (not re.search(r"Mesh has\s+2\s+solution\b", log)
                or "Cell volumes OK" not in log or "Face angle check failed" in log
                or any(not any(item.startswith(label) for label in allowed) for item in findings)
                or (failed and int(failed.group(1)) != len(findings))
                or not (failed or "Mesh OK." in log)):
            print(log, flush=True)
            raise RuntimeError(f"Unexpected mesh defect in {name}")
        warnings = findings
    for finding in warnings:
        print(f"[{case.name}] Mesh warning: {finding}", flush=True)
    return "teammate_grid_recorded_geometry_warnings" if warnings else "passed"


def fresh_case(name, case, ranks):
    high = name.startswith("high_")
    source = ROOT / ("high-template" if high else "low-template")
    shutil.copytree(source, case)
    level = 0 if "_L0_" in name else 2 if "_L2_" in name else 1
    end = SEED_END if name == "low_L1_seed" or high else LOW_END
    system = case / "system"
    raw_mesh = (ROOT / "mesh" / f"blockMeshDict.L{level}").read_text()
    (system / "blockMeshDict").write_text(raw_mesh if high else low_mesh(raw_mesh))
    solution = system / "fvSolution"
    if high:
        assert re.search(r"consistent\s+yes;", solution.read_text())
        (case / "0" / "nuTilda").unlink(missing_ok=True)
        control = system / "controlDict"
        replace_one(control, r"(?m)^(writeFormat\s+)binary;", r"\g<1>ascii;")
        replace_one(control, r"(?m)^(writeControl\s+)timeStep;", r"\g<1>runTime;")
        replace_one(control, r"(?m)^(purgeWrite\s+)\d+;", r"\g<1>17;")
        if "momentum_upwind" in name:
            replace_one(system / "fvSchemes",
                        r"(?m)^(\s*div\(phi,U\)\s+)bounded Gauss linearUpwind grad\(U\);",
                        r"\g<1>bounded Gauss upwind;")
        shutil.copyfile(system / "fvSchemes", system / "fvSchemes.final")
        spec = dict(group="high", chord=1.0, span=1.0, speed=1.0, reynolds=6000000,
                    alpha=10, model="kOmegaSST", wall_treatment="resolved", warmup=0)
    else:
        assert not re.search(r"consistent\s+yes;", solution.read_text())
        spec = json.loads((case / "case.json").read_text())
        control = system / "controlDict"
        replace_one(control, r"(?m)^(purgeWrite\s+)\d+;", r"\g<1>17;")
    assert re.search(r"nNonOrthogonalCorrectors\s+1;", solution.read_text())
    replace_one(system / "decomposeParDict", r"(?m)^(numberOfSubdomains\s+)\d+;",
                rf"\g<1>{ranks};")
    spec.update(id=name, level=LEVEL_NAMES[level], iterations=end, radius=100.0,
                flavor="openfoam-com", nprocs=ranks, write_interval=WRITE, mesh_backend="blockMesh",
                initialization="uniform", pressure_coupling="SIMPLEC" if high else "SIMPLE")
    metadata = dict(cells=LEVEL_CELLS[level], first_cell_height_over_c=3e-6 / (1.5 ** level),
                    inner_band_over_c=0.1, wake_half_band_over_c=0.1, radius_over_c=100.0,
                    generator_commit=PIN)
    stage = "startup" if spec["warmup"] else "final"
    study.set_stage(case, 0, end, WRITE, stage)
    study.save_json(case / "mesh.json", metadata)
    BASE_LOG(["blockMesh"], case, "log.blockMesh", os.environ)
    audit = audit_mesh(case)
    study.save_json(case / "run-status.json", {"mesh_checked": True, "mesh_geometry_audit": audit})
    return spec


def branch_case(name, case, ranks):
    case.mkdir()
    BASE_LOG(["tar", "-xzf", str(ROOT / "low-L1-seed.tar.gz")], case, "log.extract-seed", os.environ)
    status = json.loads((case / "run-status.json").read_text())
    assert status["latest_iteration"] == SEED_END
    spec = json.loads((case / "case.json").read_text())
    assert spec["nprocs"] == ranks and spec["pressure_coupling"] == "SIMPLE"
    control = case / "system" / "fvSolution"
    if name.endswith(("_B", "_D")):
        replace_one(control, r"(?m)^(\s*p\s+)0\.15;", r"\g<1>0.10;")
    if name.endswith(("_C", "_D")):
        schemes = case / "system" / "fvSchemes.final"
        replace_one(schemes, r"(?m)^(\s*div\(phi,U\)\s+)bounded Gauss limitedLinearV 1;",
                    r"\g<1>bounded Gauss upwind;")
    BASE_LOG(["decomposePar", "-time", str(SEED_END), "-force"], case, "log.decomposePar", os.environ)
    study.save_json(case / "run-status.json", dict(mesh_checked=True, decomposed=True,
                    mesh_geometry_audit=status["mesh_geometry_audit"]))
    spec.update(id=name, iterations=LOW_END)
    return spec


def progress_log(command, case, name, env):
    if name not in ("log.solve", "log.warmup"):
        return BASE_LOG(command, case, name, env)
    with (case / name).open("a") as log:
        process = subprocess.Popen(command, cwd=case, env=env, stdout=subprocess.PIPE,
                                   stderr=subprocess.STDOUT, text=True, bufsize=1)
        for line in process.stdout:
            log.write(line)
            if line.startswith("Time = "):
                step = int(float(line.split()[-1]))
                if step == 500 or step % 1000 == 0:
                    print(f"[{case.name}] iteration {step:,}", flush=True)
                    log.flush()
        if process.wait():
            parts = (case / name).read_text(errors="replace").splitlines()
            raise RuntimeError(f"Solver exited with {process.returncode}\n" + "\n".join(parts[-25:]))


def publish_archive(source, target):
    """Transfer a complete node-local archive to persistent cluster storage."""
    partial = target.with_suffix(target.suffix + ".part")
    shutil.copyfile(source, partial)
    if partial.stat().st_size != source.stat().st_size:
        raise OSError(f"Incomplete archive transfer: {partial}")
    partial.replace(target)


def save_seed(case):
    archive = case.parent / "low-L1-seed.tar.gz"
    subprocess.run(["tar", "-czf", str(archive), "-C", str(case), "0", "constant", "system", str(SEED_END),
                    "case.json", "mesh.json", "run-status.json", "log.checkMesh", "log.checkMesh.basic",
                    "log.blockMesh"], check=True)
    subprocess.run(["tar", "-tzf", str(archive)], stdout=subprocess.DEVNULL, check=True)
    publish_archive(archive, ROOT / archive.name)


def save_final_checkpoint(case, spec):
    end = str(spec["iterations"])
    archive = case.parent / f"{spec['id']}-{end}.tar.gz"
    contents = ["0", "constant", "system", end, "case.json", "mesh.json", "run-status.json",
                "postProcessing", "log.solve", "log.warmup", "log.checkMesh", "log.checkMesh.basic"]
    contents = [name for name in contents if (case / name).exists()]
    subprocess.run(["tar", "-czf", str(archive), "-C", str(case), *contents], check=True)
    subprocess.run(["tar", "-tzf", str(archive)], stdout=subprocess.DEVNULL, check=True)
    publish_archive(archive, ROOT / "checkpoints" / archive.name)


def publish_report(work, name, output, destination):
    archive = work / f"{name}.zip"
    with ZipFile(archive, "w", compression=ZIP_DEFLATED) as bundle:
        for path in sorted(output.rglob("*")):
            if path.is_file():
                bundle.write(path, path.relative_to(work).as_posix())
    with ZipFile(archive) as bundle:
        if bundle.testzip() is not None:
            raise OSError(f"Failed checksum when packaging {name}")
    publish_archive(archive, ROOT / destination / archive.name)
    print(f"[{name}] Compressed diagnostics published", flush=True)


def report(case, spec, output, start, mesh_hash):
    end = spec["iterations"]
    report_dir = output / f"report-{end}"
    report_dir.mkdir(parents=True)
    checkpoints = range(end - 4000, end + 1, WRITE)
    needed = [str(step) for step in checkpoints if not (case / str(step) / "p").is_file()]
    if needed:
        BASE_LOG(["reconstructPar", "-time", ",".join(needed), "-fields", "(p yPlus wallShearStress)"],
                 case, "log.reconstruct-wall", os.environ)
    rows = []
    for step in checkpoints:
        with patch.object(surface, "latest_time", return_value=case / str(step)):
            fields, _ = surface.surface_rows(case, spec)
        values = surface.surface_metrics(fields, spec["wall_treatment"])
        rows.append(dict(iteration=step, **{key: values.get(key) for key in
                         ("x_sep_over_c", "x_reatt_over_c", "upper_separation_intervals", "y_plus_max_upper")}))
    for filename, table in (("reattachment-history.csv", rows[-9:]), ("all-late-checkpoints.csv", rows)):
        with (report_dir / filename).open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=table[0].keys())
            writer.writeheader()
            writer.writerows(table)
    subprocess.run([sys.executable, str(ROOT / "analysis/analyze.py"), str(case), "--out",
                    str(report_dir), "--window", "4000", "--plots"], check=True)
    if (case / "postProcessing/forces").is_dir():
        shutil.copytree(case / "postProcessing/forces", report_dir / "force-components")
    setup = report_dir / "setup"
    setup.mkdir()
    for name in ("0", "constant", "system"):
        shutil.copytree(case / name, setup / name, ignore=shutil.ignore_patterns("polyMesh"))
    for name in ("case.json", "mesh.json", "run-status.json", "log.checkMesh", "log.checkMesh.basic"):
        shutil.copyfile(case / name, setup / name)
    study.save_json(setup / "provenance.json", dict(case=spec["id"], slurm_job=int(os.environ["SLURM_JOB_ID"]),
                    end_iteration=end, start_iteration=start, mesh_sha256=mesh_hash, exit_code=0,
                    pressure_coupling=spec["pressure_coupling"], mesh_generator_commit=PIN))
    print(f"[{spec['id']}] Reports saved at {report_dir}", flush=True)


def main(name, work):
    ranks = int(os.environ["SLURM_NTASKS"])
    case = work / name
    branched = name in {f"low_L1_{arm}" for arm in "ABCD"}
    spec = branch_case(name, case, ranks) if branched else fresh_case(name, case, ranks)
    mesh_hash = fingerprint(case / "constant/polyMesh")
    print(f"[{name}] {spec['pressure_coupling']}, 100c mesh SHA-256 {mesh_hash}, "
          f"{ranks} ranks, iteration limit {spec['iterations']:,}", flush=True)
    study.run_logged = progress_log
    study.run_case(case, spec, SimpleNamespace(resume=branched, mesh_only=False, launcher="mpirun", mpi_type=None))
    if name == "low_L1_seed":
        save_seed(case)
    save_final_checkpoint(case, spec)
    output = work / "reports" / name
    try:
        report(case, spec, output, SEED_END if branched else 0, mesh_hash)
    except (OSError, ValueError, RuntimeError, subprocess.CalledProcessError):
        if output.is_dir():
            publish_report(work, name, output, "spool-recovery")
        raise
    publish_report(work, name, output, "spool")


if __name__ == "__main__":
    main(sys.argv[1], Path(sys.argv[2]))
