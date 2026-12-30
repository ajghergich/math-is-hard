"""Recompute G20 in isolated, resumable stages. Use --list before a long run."""
import argparse
import fcntl
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time
import uuid

from check import ROOT, RUN, ENV, digest, quick


def records(text, local_hash=None):
    rows = []
    for line in text.splitlines():
        if line.startswith(("{", "verified {")):
            record = json.loads(line.removeprefix("verified "))
            for key in ("wall_seconds", "seconds", "peak"):
                record.pop(key, None)
            if "local_source" in record:
                assert record["local_source"] == local_hash
                record.pop("local_source")
            rows.append(record)
    assert rows
    return rows


def selected(text, kind):
    lines = text.splitlines()

    def matching(prefix):
        hits = [line for line in lines if line.startswith(prefix)]
        assert hits, prefix
        return hits

    if kind == "junctions":
        caps, = matching("computed junction caps ")
        return caps
    if kind == "theta":
        rows = matching("exact-summand ")
        assert len(rows) == 562
        return rows
    if kind == "wide":
        line, = matching("stage verified sweeps ")
        return json.JSONDecoder().raw_decode(line[line.index("{"):])[0]
    if kind == "band":
        return matching(("interval ", "weighted k ", "PASS ", "fourth trace ", "enclosed row norm ",
                         "step ", "nano ", "k, tilted band, marked interior per million "))
    if kind == "direct":
        return records(text)
    if kind == "dimer":
        diagnostics = []
        for prefix in ("reference ", "message, weighted response, center ", "direct frobenius prices ",
                       "square ", "cell before branching "):
            item, = matching(prefix)
            diagnostics.append(item.split(" time ")[0])
        return records(text), diagnostics
    if kind == "sum":
        return matching("exact costs per cell ")
    if kind == "replay":
        return matching("PASS ")
    raise ValueError(kind)


def compare_file(reference, generated):
    if reference.suffix == ".log" and reference.parent.name == "first-g20":
        # Verify each branch against the exact local receipt of its own run.
        # Completion times make the local receipt digests differ between runs.
        def extract(path):
            text = path.read_text()
            assert text.splitlines()[-1].startswith("Completed " + path.stem + " ")
            return records(text, digest((path.parent / "local.log").read_bytes()))
        return extract(reference) == extract(generated)
    return generated.read_bytes() == reference.read_bytes()


def plan():
    stages = json.loads((ROOT / "stages.json").read_text())
    assert len({s["stage"] for s in stages}) == len(stages)
    for s in stages:
        assert s["python"] in ("current", "legacy")
        assert s["outputs"] or s["compare"]
        args = s["argv"]
        assert (RUN / args[args.index("-Bu")+1]).is_file()
        if "--ids-file" in args:
            path = RUN / args[args.index("--ids-file") + 1]
            ids = list(map(int, path.read_text().split()))
            req, = [item for item in records((RUN / s["record"]).read_text()) if item.get("event") == "request"]
            assert req["ids"] == ids
        if s["stage"] in ("perimeter4", "perimeter8"):
            label = "g20-partial.json" if s["stage"] == "perimeter4" else "pin4.json"
            retained = {f.name: digest(f.read_bytes()) for f in (RUN / "allow/first-g20/rank2").iterdir()
                        if str(f.relative_to(RUN)) not in s["clear"]}
            assert retained == json.loads((RUN / "lead" / label).read_text())
        for name in s.get("clear", s["outputs"]):
            assert RUN in (RUN / name).resolve().parents and (RUN / name).exists(), name
        for name in s["outputs"]:
            assert any(name == path or name.startswith(path + "/")
                       for path in s.get("clear", s["outputs"])), name
            assert (RUN / name).is_file()
        log = RUN / s["record"]
        assert log.is_file()
        if "compare" in s:
            selected(log.read_text(), s["compare"])
    return stages


def executable(command):
    name = shutil.which(command)
    if not name:
        raise SystemExit("Missing Python executable " + command)
    # Keep the virtual environment's executable path even if it is a symlink.
    return os.path.abspath(name)


def profile(stage):
    return "repeat" if stage["stage"].startswith("repeat-") else stage["python"]


def environment(group, scipy_dir):
    env = ENV.copy()
    env.pop("PYTHONPATH", None)
    env.pop("PYTHONWARNINGS", None)
    if group == "repeat" and scipy_dir:
        folder = scipy_dir.resolve()
        if not (folder / "scipy" / "__init__.py").is_file():
            raise SystemExit("Missing scipy package in " + str(folder))
        env["PYTHONPATH"] = str(folder)
    return env


def preflight(groups, interpreters, scipy_dir):
    for group in sorted(groups):
        legacy = group == "legacy"
        required = ["3.9", "2.0.2"] if legacy else ["3.14", "2.5.5"]
        code = [
            "import sys, numpy, platform, json",
            "versions = ['%d.%d' % sys.version_info[:2], numpy.__version__]",
        ]
        if group != "current":
            required.append("1.13.1" if legacy else "1.18.1")
            code += ["import scipy.linalg, scipy.optimize", "versions.append(scipy.__version__)"]
        code.append("print(json.dumps([versions, platform.system(), platform.machine(), platform.python_version()]))")
        print("Checking environment", group, flush=True)
        result = subprocess.run([interpreters[group], "-B", "-c", "\n".join(code)],
                                cwd=ROOT, env=environment(group, scipy_dir),
                                check=True, stdout=subprocess.PIPE, timeout=60)
        versions, system, machine, version = json.loads(result.stdout)
        if versions != required:
            raise SystemExit(f"{group} needs {required}, found {versions}")
        print("PASS", group, system, machine, "Python", version, "packages", *versions[1:], flush=True)


def copy_inputs(clone):
    # Only the files named by the checked manifest belong in a working copy.
    for line in (ROOT / "SHA256SUMS").read_text().splitlines():
        expected, name = line.split("  ", 1)
        target = clone / name
        assert clone in target.resolve().parents
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(ROOT / name, target)
        assert digest(target.read_bytes()) == expected, name


def execute(stage, folder, python, timeout, scipy_dir=None):
    name = stage["stage"]
    log = folder / (name + "-" + uuid.uuid4().hex[:12] + ".log")
    print("START", name, log, flush=True)
    t0 = time.monotonic()
    with tempfile.TemporaryDirectory(prefix="stage-", dir=folder) as tmp:
        clone = Path(tmp) / "upper"
        copy_inputs(clone)
        work = clone / "calculation"
        for item in stage.get("clear", stage["outputs"]):
            target = work / item
            assert work in target.resolve().parents and not target.is_symlink()
            if target.is_dir():
                shutil.rmtree(target)
            else:
                target.unlink()
        assert all(not (work / f).exists() for f in stage["outputs"])
        archive = work / stage["record"]
        assert work in archive.resolve().parents and not archive.is_symlink()
        archive.unlink(missing_ok=True)
        argv = [python, *stage["argv"]]
        # The base worker changes to allow/ before opening its source.
        if name == "base":
            i = argv.index("--source")+1
            argv[i] = str(work / argv[i])
        # close2 resolves these two file stems from g20. Both inputs are relative to calculation.
        if name == "gross":
            for flag in ("--finite", "--short"):
                i = argv.index(flag) + 1
                stem = work / argv[i]
                source = stem.with_suffix(".json")
                assert work in source.resolve().parents and source.is_file()
                argv[i] = str(stem)
        env = environment(profile(stage), scipy_dir)
        # Release temporary buffers before the path worker checks its resident memory.
        if name == "chain-price" and sys.platform == "darwin":
            env.update(MallocLargeCache="0", MallocSpaceEfficient="1", MallocAggressiveMadvise="1")
        with log.open("xb") as stream:
            subprocess.run(argv, cwd=work, stdout=stream, stderr=subprocess.STDOUT,
                           env=env,
                           timeout=timeout, check=True)
        if "compare" in stage:
            kind = stage["compare"]
            original = selected((RUN / stage["record"]).read_text(), kind)
            if selected(log.read_text(), kind) != original:
                raise ValueError(f"{name}: generated {kind} records differ. Inspect {log}")
        for expected in stage["outputs"]:
            path = work / expected
            if not path.is_file() or not compare_file(RUN / expected, path):
                saved = folder / (log.stem + "-mismatch")
                saved.mkdir()
                if path.is_file():
                    shutil.copy2(path, saved / path.name)
                raise ValueError(f"{name}: missing or changed {expected}. Inspect {saved} and {log}")
    dt = time.monotonic() - t0
    print("PASS", name, f"{dt:.1f}s", flush=True)
    return dict(log=log.name, sha256=digest(log.read_bytes()), elapsed=dt)


def run(args, stages):
    folder = args.work.resolve()
    if ROOT in folder.parents or folder == ROOT:
        raise SystemExit("Use a working directory outside the distribution.")
    folder.mkdir(parents=True, exist_ok=True)
    key = digest((ROOT / "SHA256SUMS").read_bytes())
    index = folder / "progress.json"
    with (folder / "run.lock").open("a+") as lock:
        if not args.status:
            try:
                fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                raise SystemExit("A replay is using this folder. Check it with --status.")
        state = json.loads(index.read_text()) if index.exists() else {"manifest": key, "done": {}}
        if state["manifest"] != key:
            raise SystemExit("Different distribution. Use a new working directory.")
        done = state["done"]
        assert set(done) <= {s["stage"] for s in stages}
        for name, item in done.items():
            path = folder / item["log"]
            assert path.parent == folder and digest(path.read_bytes()) == item["sha256"], name
        remaining = [s["stage"] for s in stages if s["stage"] not in done]
        print("Recorded", len(done), "of", len(stages), "stages. Next", remaining[:1], flush=True)
        if args.status:
            print("Remaining", *remaining)
            return
        todo = [s for s in stages if (not args.stage or s["stage"] in args.stage)
                and (s["stage"] not in done or args.repeat)]
        groups = {profile(s) for s in todo}
        if len(set(done).union(s["stage"] for s in todo)) == len(stages):
            groups.update(["legacy", "current"])
        interpreters = {"current": sys.executable, "repeat": sys.executable}
        if "legacy" in groups:
            interpreters["legacy"] = executable(args.legacy)
        preflight(groups, interpreters, args.scipy_dir)
        if args.preflight:
            print("PASS replay inputs and dependencies for", len(todo), "pending stages")
            return
        for s in todo:
            name = s["stage"]
            if name in done:
                del done[name]
                save(index, state)
            result = execute(s, folder, interpreters[profile(s)], args.timeout, args.scipy_dir)
            done[name] = result
            save(index, state)
        print("Verified", len(done), "of", len(stages), "stages", flush=True)
        if len(done) == len(stages):
            subprocess.run([sys.executable, "-B", str(ROOT / "check.py"), "--legacy", interpreters["legacy"]],
                           check=True, env=ENV, timeout=args.timeout)
            print("PASS all G20 stages and the archived comparison")


def save(index, state):
    with tempfile.NamedTemporaryFile(mode="w", dir=index.parent, delete=False) as f:
        json.dump(state, f, indent=2, sort_keys=True)
        f.flush()
        os.fsync(f.fileno())
    os.replace(f.name, index)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, help="external folder for progress and logs")
    parser.add_argument("--legacy", default="python3.9", help="legacy Python executable")
    parser.add_argument("--scipy-dir", type=Path, help="directory for the separate repeat-stage SciPy package")
    parser.add_argument("--preflight", action="store_true", help="check inputs and dependencies without computing")
    parser.add_argument("--list", action="store_true", help="validate the plan and list the stages")
    parser.add_argument("--status", action="store_true", help="check progress without starting a stage")
    parser.add_argument("--stage", action="append", help="run one named stage. Repeat to select more")
    parser.add_argument("--repeat", action="store_true", help="rerun selected completed stages")
    parser.add_argument("--timeout", type=int, default=10800, help="seconds per stage")
    args = parser.parse_args()
    quick()
    if hasattr(sys, "set_int_max_str_digits"):
        sys.set_int_max_str_digits(200000)
    stages = plan()
    if args.list:
        for s in stages:
            print(s["stage"], s["python"], s["seconds"], "s", s["rss"], "bytes")
        return
    if args.work is None or args.timeout <= 0:
        parser.error("Specify --work and a positive timeout.")
    if args.repeat and not args.stage:
        parser.error("Specify --stage with --repeat.")
    unknown = set(args.stage or []) - {s["stage"] for s in stages}
    if unknown:
        parser.error("Unknown stage " + ", ".join(sorted(unknown)))
    run(args, stages)


if __name__ == "__main__":
    main()
