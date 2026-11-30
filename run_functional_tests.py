#!/usr/bin/env python3
"""Run Reconaming's four noninteractive functional tests."""

import csv
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
import time


ROOT = Path(__file__).resolve().parent
LOCAL_DATA = (ROOT / "test/.test-data").resolve()
CASES = ("p1", "a1", "a2", "p2")
ROUTES = {
    "p1": ("protein", "inferred"),
    "a1": ("annotation", "supplied"),
    "a2": ("annotation", "inferred"),
    "p2": ("protein", "supplied"),
}
IMAGE_PARAMS = (
    "reconaming_container",
    "species_tree_container",
    "gene_tree_container",
    "generax_container",
)
FINAL_FILES = (
    "named_reconaming.csv",
    "named_reconaming.nhx",
    "reconaming_results_manifest.tsv",
    "reconaming_validation_report.tsv",
    "reconaming_run_report.tsv",
    "temporary_partition.csv",
)


def say(message):
    print(message, flush=True)


def config_path(case):
    return ROOT / "test/config" / f"{case}.config"


def tsv_rows(path, required_columns):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not set(required_columns) <= set(reader.fieldnames or ()):
            raise RuntimeError(f"{path}: expected columns {required_columns}")
        return list(reader)


def preflight_local_data():
    # P1 already requires every row in the four-species manifest, including
    # the focal rows needed by A1. A2 needs every seven-species row.
    required = {}
    for n, cases in ((4, "P1/A1"), (7, "A2")):
        manifest = ROOT / f"test/manifests/sequence_inputs_{n}_species.tsv"
        for row in tsv_rows(manifest, ("species_id", "input_file", "role")):
            value = (row["input_file"] or "").strip()
            if not value:
                raise RuntimeError(f"{manifest}: empty input_file for {row['species_id']}")
            path = Path(os.path.abspath(ROOT / value))
            if path.is_relative_to(LOCAL_DATA):
                required.setdefault(path, set()).add(cases)

    missing = [
        f"{path.relative_to(ROOT)} ({', '.join(sorted(cases))})"
        for path, cases in sorted(required.items())
        if not path.is_file() or path.stat().st_size == 0
    ]
    if missing:
        raise RuntimeError("Missing or empty local data:\n  " + "\n  ".join(missing))
    say(f"Local data: {len(required)} required file(s) present under test/.test-data/")


def setting(text, key):
    match = re.search(
        rf"^\s*{re.escape(key)}\s*=\s*(['\"])(.*?)\1\s*(?://.*)?$",
        text, re.MULTILINE,
    )
    return match.group(2) if match else None


def preflight():
    for executable in ("nextflow", "docker"):
        if not shutil.which(executable):
            raise RuntimeError(f"{executable} not found on PATH")

    preflight_local_data()
    say("\n\n")
    info = subprocess.run(["docker", "info"], cwd=ROOT, stdin=subprocess.DEVNULL,
                          stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
    if info.returncode:
        raise RuntimeError(f"Docker is not reachable: {info.stderr.strip()}")
    say("Docker daemon: reachable")

    say("\n\n")
    defaults = (ROOT / "nextflow.config").read_text(encoding="utf-8")
    images = set()
    outputs = {}
    for case in CASES:
        config = config_path(case).read_text(encoding="utf-8")
        outdir, tag = (setting(config, key) for key in ("outdir", "revision_tag"))
        if not outdir or not tag:
            raise RuntimeError(f"{config_path(case)}: expected literal outdir and revision_tag")
        path = ROOT / outdir
        outputs[case] = (path, path / "reconaming" / tag)
        for key in IMAGE_PARAMS:
            if key == "species_tree_container" and ROUTES[case][1] != "inferred":
                continue
            image = setting(config, key) or setting(defaults, key)
            if not image:
                raise RuntimeError(f"{case}: couldn't read configured image {key}")
            images.add(image)

    missing = []
    for image in sorted(images):
        result = subprocess.run(["docker", "image", "inspect", image], cwd=ROOT,
                                stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                                stderr=subprocess.DEVNULL)
        if result.returncode:
            missing.append(image)
        else:
            say(f"Docker image: {image}")
    if missing:
        raise RuntimeError("Missing local Docker images: " + ", ".join(missing))
    return outputs


def check_clean(outdir):
    if outdir.exists() and (not outdir.is_dir() or any(outdir.iterdir())):
        raise RuntimeError(f"Move existing results aside before testing: {outdir}")


def invoke(case, phase, *, resume=False):
    cfg = config_path(case).relative_to(ROOT)
    argv = ["nextflow", "run", "main.nf", "-c", str(cfg), "-profile", "docker"]
    if resume:
        argv += ["-resume", "--selection_table",
                 "test/selection/isoform_selection_4_species.tsv"]

    say("\n\n")
    say(f"=== {phase.upper()} ===")
    say(f"--- {cfg} ---")
    say((ROOT / cfg).read_text(encoding="utf-8").rstrip())
    say("\n\n")
    say(shlex.join(argv))
    time.sleep(3)
    say("\n\n")
    result = subprocess.run(argv, cwd=ROOT, stdin=subprocess.DEVNULL)
    say("\n\n")
    log = ROOT / ".nextflow.log"
    say(f"{phase}: Nextflow exit code {result.returncode}; log: {log.name}")
    if result.returncode and phase != "a1-initial":
        raise RuntimeError(f"{phase}: Nextflow exited with code {result.returncode}")
    text = log.read_text(encoding="utf-8", errors="replace")
    mode, tree = ROUTES[case]
    expected = f"Resolved routes: {mode} input; {tree} species tree"
    if expected not in text:
        raise RuntimeError(f"{phase}: expected route not found in {log.name}: {expected}")
    return result.returncode, text


def require_nonempty(path):
    if not path.is_file() or path.stat().st_size == 0:
        raise RuntimeError(f"Missing or empty output: {path}")


def check_a1_stop(rc, log_text, outdir, bundle):
    if rc < 0:
        raise RuntimeError(f"A1 initial invocation was terminated by signal {-rc}")

    # Do not accept an unrelated task failure just because the gate also ran.
    if re.search(r"\bERROR\s+~|Error executing process", log_text):
        raise RuntimeError("A1 initial log reports a workflow error; inspect the log")

    manual = outdir / "manual_selection"
    require_nonempty(manual / "selection_template.tsv")
    report = tsv_rows(
        manual / "selection_validation_report.tsv", ("gene_id", "code")
    )
    missing = {
        row["gene_id"].strip()
        for row in report
        if row["code"] == "missing_selection" and (row["gene_id"] or "").strip()
    }
    if len(missing) != 5:
        raise RuntimeError(f"A1 expected five genes needing selection; got {sorted(missing)}")
    if bundle.exists():
        raise RuntimeError(f"A1 published a final naming bundle before selection: {bundle}")
    say("\n\n")
    say("A1 initial: expected stop verified; five genes need selection")


def check_bundle(bundle, mode):
    for name in FINAL_FILES:
        require_nonempty(bundle / name)

    registries = list(bundle.glob("revision_registry_*.csv"))
    if len(registries) != 1:
        raise RuntimeError(f"Expected one revision registry in {bundle}; got {len(registries)}")
    require_nonempty(registries[0])

    with (bundle / "named_reconaming.csv").open(encoding="utf-8", newline="") as handle:
        rows = csv.reader(handle)
        next(rows, None)
        if not any(any(cell.strip() for cell in row) for row in rows):
            raise RuntimeError("Naming table has no data rows")

    tree = (bundle / "named_reconaming.nhx").read_text(encoding="utf-8").strip()
    if not (tree.startswith("(") and tree.endswith(";")):
        raise RuntimeError("Named tree does not look like a complete Newick/NHX tree")

    gffs = list(bundle.glob("reconaming_*.gff3"))
    if bool(gffs) != (mode == "annotation"):
        raise RuntimeError(f"Unexpected GFF3 output for {mode} route: {gffs}")
    for path in gffs:
        require_nonempty(path)
        with path.open(encoding="utf-8") as handle:
            if not any(
                not line.startswith("#") and len(line.rstrip("\r\n").split("\t")) == 9
                for line in handle
            ):
                raise RuntimeError(f"No GFF3 feature rows in {path}")


def run_case(case, outdir, bundle):
    check_clean(outdir)
    if case == "a1":
        rc, text = invoke(case, "a1-initial")
        check_a1_stop(rc, text, outdir, bundle)
        invoke(case, "a1-resume", resume=True)
    else:
        invoke(case, case)
    check_bundle(bundle, ROUTES[case][0])
    say(f"PASS {case.upper()}: {bundle}")


def main():
    try:
        outputs = preflight()
        for outdir, _ in outputs.values():
            check_clean(outdir)
    except (OSError, RuntimeError, csv.Error) as exc:
        say(f"Preflight failed: {exc}")
        return 1

    failed = []
    for case in CASES:
        try:
            run_case(case, *outputs[case])
        except (OSError, RuntimeError, csv.Error) as exc:
            failed.append(case.upper())
            say(f"FAIL {case.upper()}: {exc}")
    say("\n\n")
    say(f"{len(CASES) - len(failed)}/{len(CASES)} cases passed.")
    if failed:
        say("Failed cases: " + ", ".join(failed))
    return int(bool(failed))


if __name__ == "__main__":
    try:
        sys.exit(main())
    except KeyboardInterrupt:
        sys.exit(130)
