#!/usr/bin/env python3
"""Run Reconaming's four noninteractive functional tests."""

import argparse
import csv
import fcntl
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
import time
import uuid


ROOT = Path(__file__).resolve().parent
LOCAL_DATA = (ROOT / "test/.test-data").resolve()
STATE_DIR = ROOT / ".nextflow/reconaming-functional-tests"
STATE_FILE = STATE_DIR / "state.json"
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

    def unavailable_inputs():
        return [
            f"{path.relative_to(ROOT)} ({', '.join(sorted(cases))})"
            for path, cases in sorted(required.items())
            if not path.is_file() or path.stat().st_size == 0
        ]

    missing = unavailable_inputs()
    if missing:
        say("Missing or empty local data:\n  " + "\n  ".join(missing))
        say("Preparing test chromosomes with test/prep/prepare_chromosomes.py")
        result = subprocess.run(
            [sys.executable, str(ROOT / "test/prep/prepare_chromosomes.py"),
             "--data-dir", str(LOCAL_DATA)],
            cwd=ROOT, stdin=subprocess.DEVNULL,
        )
        if result.returncode:
            raise RuntimeError(f"Test data preparation failed (exit {result.returncode})")
        missing = unavailable_inputs()
        if missing:
            raise RuntimeError("Still missing or empty after preparation:\n  "
                               + "\n  ".join(missing))
    say(f"Local data: {len(required)} required file(s) present under test/.test-data/")


def setting(text, key):
    match = re.search(
        rf"^\s*{re.escape(key)}\s*=\s*(['\"])(.*?)\1\s*(?://.*)?$",
        text, re.MULTILINE,
    )
    return match.group(2) if match else None


SIF_IMAGES = {
    "reconaming_container": "reconaming-core.sif",
    "species_tree_container": "reconaming-species-tree.sif",
    "gene_tree_container": "reconaming-gene-tree.sif",
    "generax_container": "reconaming-generax.sif",
}


def preflight(profile):
    for executable in ("nextflow", profile):
        if not shutil.which(executable):
            raise RuntimeError(f"{executable} not found on PATH")

    preflight_local_data()
    say("\n\n")
    if profile == "docker":
        info = subprocess.run(["docker", "info"], cwd=ROOT, stdin=subprocess.DEVNULL,
                              stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
        if info.returncode:
            raise RuntimeError(f"Docker is not reachable: {info.stderr.strip()}")
        say("Docker daemon: reachable")

    else:
        say(f"Container runtime: {profile}")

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
            image = setting(config, key)
            if not image:
                image = (setting(defaults, key) if profile == "docker"
                         else str(ROOT / "containers" / SIF_IMAGES[key]))
            if not image:
                raise RuntimeError(f"{case}: couldn't read configured image {key}")
            images.add(image)

    if profile != "docker":
        unavailable = []
        for image in sorted(images):
            path = ROOT / image
            if (not path.is_file() or not os.access(path, os.R_OK)
                    or path.stat().st_size == 0):
                unavailable.append(str(path))
            else:
                say(f"{profile} image: {path}")
        if unavailable:
            raise RuntimeError("Missing, empty or unreadable SIF images: " + ", ".join(unavailable)
                               + "; see containers/build-sif.sh")
        return outputs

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


def save_state(state):
    temporary = STATE_FILE.with_suffix(".tmp")
    with temporary.open("w", encoding="utf-8") as handle:
        json.dump(state, handle, indent=2)
        handle.write("\n")
        handle.flush()
        os.fsync(handle.fileno())
    temporary.replace(STATE_FILE)


def recorded_session(attempt):
    if attempt.get("session"):
        return attempt["session"]
    result = subprocess.run(["nextflow", "log"], cwd=ROOT, stdin=subprocess.DEVNULL,
                            capture_output=True, text=True)
    if result.returncode:
        raise RuntimeError(f"Cannot read Nextflow history: {result.stderr.strip()}")
    sessions = set()
    for line in result.stdout.splitlines():
        match = re.search(r"\b[0-9a-f]{8}(?:-[0-9a-f]{4}){3}-[0-9a-f]{12}\b", line, re.I)
        if match and attempt["name"] in line[:match.start()].split():
            sessions.add(match.group())
    if len(sessions) > 1:
        raise RuntimeError(f"Ambiguous Nextflow session for {attempt['name']}")
    return next(iter(sessions), None)


def invoke(case, phase, state, *, fallback=None, selected=False):
    record = state["cases"][case]
    phases = record["phases"]
    previous = phases.get(phase)
    session = recorded_session(previous) if previous else None
    if previous and not session and not fallback:
        # A launch can be interrupted before Nextflow registers it.
        check_clean(Path(record["outdir"]))
    session = session or fallback
    name = f"reconaming_{phase.replace('-', '_')}_{uuid.uuid4().hex}"
    log = STATE_DIR / f"{name}.log"
    cfg = config_path(case).relative_to(ROOT)
    argv = ["nextflow", "-log", str(log), "run", "main.nf", "-c", str(cfg),
            "-profile", state["profile"], "-name", name]
    if session:
        argv += ["-resume", session]
    if selected:
        argv += ["--selection_table", "test/selection/isoform_selection_4_species.tsv"]

    say("\n\n")
    say(f"=== {phase.upper()} ===")
    say(f"--- {cfg} ---")
    say((ROOT / cfg).read_text(encoding="utf-8").rstrip())
    say("\n\n")
    say(shlex.join(argv))
    time.sleep(3)
    say("\n\n")
    attempt = phases[phase] = {"name": name, "session": session}
    save_state(state)
    result = subprocess.run(argv, cwd=ROOT, stdin=subprocess.DEVNULL)
    say("\n\n")
    say(f"{phase}: Nextflow exit code {result.returncode}; log: {log.name}")
    if result.returncode and phase != "a1-initial":
        raise RuntimeError(f"{phase}: Nextflow exited with code {result.returncode}")
    text = log.read_text(encoding="utf-8", errors="replace")
    mode, tree = ROUTES[case]
    expected = f"Resolved routes: {mode} input; {tree} species tree"
    if expected not in text:
        raise RuntimeError(f"{phase}: expected route not found in {log.name}: {expected}")
    attempt["session"] = recorded_session(attempt)
    if not attempt["session"]:
        raise RuntimeError(f"No session found in Nextflow history for {name}")
    save_state(state)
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


def run_case(case, outdir, bundle, state):
    record = state["cases"][case]
    phases = record["phases"]
    if not phases:
        check_clean(outdir)
    if case == "a1":
        if not record.get("initial_verified"):
            rc, text = invoke(case, "a1-initial", state)
            check_a1_stop(rc, text, outdir, bundle)
            record["initial_verified"] = True
            save_state(state)
        invoke(case, "a1-resume", state, selected=True,
               fallback=phases["a1-initial"]["session"])
    else:
        invoke(case, case, state)
    check_bundle(bundle, ROUTES[case][0])
    say(f"PASS {case.upper()}: {bundle}")


def suite(resume, profile):
    try:
        outputs = preflight(profile)
        layout = {case: {"outdir": str(outdir.resolve()),
                         "bundle": str(bundle.resolve())}
                  for case, (outdir, bundle) in outputs.items()}
        if resume:
            if not STATE_FILE.is_file():
                raise RuntimeError("No wrapper checkpoint; -resume cannot adopt older runs")
            state = json.loads(STATE_FILE.read_text(encoding="utf-8"))
            if state["version"] != 1 or state["root"] != str(ROOT):
                raise RuntimeError("Incompatible wrapper checkpoint")
            saved_profile = state.get("profile", "docker")
            if saved_profile != profile:
                raise RuntimeError(f"Checkpoint uses {saved_profile}, not {profile}; "
                                   "start a fresh suite with clean outputs to switch runtimes")
            state["profile"] = profile
            for case, paths in layout.items():
                record = state["cases"][case]
                old_outdir = record["outdir"]
                new_outdir = paths["outdir"]

                if not record["phases"] or old_outdir != new_outdir:
                    check_clean(Path(new_outdir))

                if any(record[key] != value for key, value in paths.items()):
                    say(f"{case.upper()}: output location or revision tag changed; "
                        "keeping the recorded Nextflow session")
                    record.update(paths)

            save_state(state)
        else:
            for outdir, _ in outputs.values():
                check_clean(outdir)
            state = {"version": 1, "root": str(ROOT), "profile": profile, "cases": {
                case: {**paths, "phases": {}} for case, paths in layout.items()
            }}
            save_state(state)
    except (OSError, RuntimeError, csv.Error, ValueError, KeyError, TypeError) as exc:
        say(f"Preflight failed: {exc}")
        return 1

    failed = []
    for case in CASES:
        try:
            if case == "a2":
                if "A1" in failed:
                    raise RuntimeError("A2 requires A1 to pass in this suite invocation")
                registry, = outputs["a1"][1].glob("revision_registry_*.csv")
                cfg = config_path(case).read_text(encoding="utf-8")
                configured = setting(cfg, "revision_registry")
                if not configured or (ROOT / configured).resolve() != registry.resolve():
                    raise RuntimeError(f"A2 revision_registry must point to {registry}")
                require_nonempty(registry)
            run_case(case, *outputs[case], state)
        except (OSError, RuntimeError, csv.Error, ValueError) as exc:
            failed.append(case.upper())
            say(f"FAIL {case.upper()}: {exc}")
    say("\n\n")
    say(f"{len(CASES) - len(failed)}/{len(CASES)} cases passed.")
    if failed:
        say("Failed cases: " + ", ".join(failed))
    return int(bool(failed))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-resume", "--resume", action="store_true",
                        help="relaunch cases using their recorded Nextflow sessions")
    parser.add_argument("--profile", choices=("docker", "apptainer", "singularity"),
                        default="docker", help="Nextflow container profile (default: docker)")
    args = parser.parse_args()
    try:
        STATE_DIR.mkdir(parents=True, exist_ok=True)
        with (STATE_DIR / "lock").open("a") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            return suite(args.resume, args.profile)
    except BlockingIOError:
        say("Another functional-test wrapper is running")
        return 1
    except OSError as exc:
        say(f"Cannot open wrapper state: {exc}")
        return 1


if __name__ == "__main__":
    try:
        sys.exit(main())
    except KeyboardInterrupt:
        sys.exit(130)
