#!/usr/bin/env python3
"""Compare the hi_class working tree with a Git revision in isolated builds."""
import argparse
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
MODELS = ROOT / "gravity_models"
QUICK = ("brans_dicke", "galileon_3", "galileon_4nu", "quintessence_tracker",
         "propto_omega_bh")


def git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT)


def build(directory, revision, jobs):
    directory.mkdir()
    if revision:
        with tempfile.TemporaryFile() as archive:
            subprocess.run(["git", "archive", revision], cwd=ROOT, stdout=archive, check=True)
            archive.seek(0)
            subprocess.run(["tar", "-xf", "-"], cwd=directory, stdin=archive, check=True)
    else:
        # Copy the actual files, including staged and unstaged edits and new sources.
        # Use NUL separators so filenames are never interpreted as shell arguments.
        for raw in git("ls-files", "-z", "--cached", "--others", "--exclude-standard").split(b"\0"):
            name = Path(os.fsdecode(raw))
            src = ROOT / name
            if not src.is_file() or name.parts[0] in ("build", "output", "class", "libclass.a"):
                continue
            dst = directory / name
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(src, dst, follow_symlinks=False)
    run_logged(["make", f"-j{jobs}", "class"], directory, "build.log")
    return directory / "class"


def run_logged(command, cwd, log):
    with (cwd / log).open("w") as stream:
        result = subprocess.run(command, cwd=cwd, stdout=stream, stderr=subprocess.STDOUT)
    if result.returncode:
        raise RuntimeError(f"{command[0]} exited {result.returncode}\n" +
                           (cwd / log).read_text(errors="replace")[-1400:])


def settings(path, full):
    # CLASS accepts spaces and underscores in parameter names.
    overrides = {"root": "result", "overwrite_root": "yes", "write_background": "yes",
                 "output_background_smg": "3", "write_parameters": "no",
                 "write_thermodynamics": "no", "output": "mPk,tCl",
                 "P_k_max_1/Mpc": "10" if full else "0.1",
                 "l_max_scalars": "2500" if full else "100"}
    if full:
        overrides.update(output="mPk,tCl,pCl,lCl", lensing="yes")
    replace = set(overrides) | {"P_k_max_h/Mpc", "lensing", "z_pk"}
    lines = [line for line in path.read_text().splitlines()
             if line.partition("=")[0].strip().replace(" ", "_") not in replace]
    lines.extend(f"{key} = {value}" for key, value in overrides.items())
    return "\n".join(lines) + "\n"


def run_model(binary, folder, config, full):
    folder.mkdir()
    (folder / "test.ini").write_text(config)
    run_logged([str(binary), "test.ini"], folder, "run.log")
    files = {p.name for p in folder.glob("result_*.dat")}
    missing = {"result_background.dat", "result_pk.dat", "result_cl.dat"} - files
    if full and "result_cl_lensed.dat" not in files:
        missing.add("result_cl_lensed.dat")
    if missing:
        raise ValueError(f"{folder.name} missing {sorted(missing)}")
    return files


def columns(path):
    with path.open() as stream:
        for line in stream:
            if not line.startswith("#"):
                break
            if "1:" in line:
                return [s.strip() for s in re.split(r"\s+\d+:", line)[1:]]
    return []


def compare(old, new, rtol, atol):
    labels = columns(old)
    if labels != columns(new):
        raise ValueError("column names or order changed")
    x, y = (np.loadtxt(path, ndmin=2) for path in (old, new))
    if not x.size or x.shape != y.shape:
        raise ValueError(f"empty or mismatched tables {x.shape} vs {y.shape}")
    for tag, data in (("reference", x), ("current", y)):
        if not np.isfinite(data).all():
            i, j = np.unravel_index(np.argmin(np.isfinite(data)), data.shape)
            raise ValueError(f"{tag} non-finite value at row {i+1}, column {j+1}")
    if np.array_equal(x, y):
        return "exact"
    if not np.array_equal(x[:, 0], y[:, 0]):
        i = np.argmax(x[:, 0] != y[:, 0])
        raise ValueError(f"sampling grid changed at row {i+1}, {x[i,0]} -> {y[i,0]}")
    diff = np.abs(y - x)
    excess = diff - (atol + rtol * np.abs(x))
    i, j = np.unravel_index(excess.argmax(), x.shape)
    if excess[i, j] > 0:
        label = labels[j] if j < len(labels) else f"column {j+1}"
        raise ValueError(f"{label} at {x[i,0]:.9g}, {x[i,j]:.12g} -> {y[i,j]:.12g}, "
                         f"max abs diff {diff.max():.3g}")
    return f"max abs diff {diff.max():.3g}"


def check_model(folder, path, binaries, args):
    folder.mkdir()
    config = settings(path, args.full)
    old, new = folder / "reference", folder / "current"
    try:
        before = run_model(binaries[0], old, config, args.full)
        after = run_model(binaries[1], new, config, args.full)
    except (RuntimeError, ValueError) as error:
        print(f"FAIL {path.name} {error}", flush=True)
        return False

    failures, changes = [], []
    if before != after:
        failures.append(f"different output files {sorted(before ^ after)}")
    for name in sorted(before & after):
        try:
            status = compare(old / name, new / name, args.rtol, args.atol)
            if status != "exact":
                changes.append(f"{name} {status}")
        except ValueError as error:
            failures.append(f"{name} {error}")
    print("FAIL" if failures else "PASS", path.name,
          " | ".join(failures + changes) or f"{len(before)} tables identical", flush=True)
    return not failures


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("revision", nargs="?", default="HEAD^1", help="reference (default HEAD^1)")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--all", action="store_true", help="all current gravity_models/*.ini")
    group.add_argument("--models", nargs="+", help="model names or paths to .ini files")
    parser.add_argument("--full", action="store_true", help="include polarization and lensing up to ell=2500, k_max=10/Mpc")
    parser.add_argument("--rtol", type=float, default=0., help="relative tolerance (default 0)")
    parser.add_argument("--atol", type=float, default=0., help="absolute tolerance (default 0)")
    parser.add_argument("-j", type=int, default=min(4, os.cpu_count() or 1), help="parallel build jobs")
    parser.add_argument("--keep", action="store_true", help="retain temporary builds, configs, logs and outputs")
    args = parser.parse_args()
    if args.j < 1 or any(not np.isfinite(t) or t < 0 for t in (args.rtol, args.atol)):
        parser.error("use positive build jobs and finite non-negative tolerances")
    if args.all:
        paths = sorted(MODELS.glob("*.ini"))
    else:
        paths = [Path(m) if m.endswith(".ini") else MODELS / (m + ".ini")
                 for m in (args.models or QUICK)]
    if not paths or any(not p.is_file() for p in paths):
        parser.error(f"missing model inputs {[str(p) for p in paths if not p.is_file()]}")
    if git("ls-files", "-u"):
        parser.error("resolve unmerged files before comparing")
    ref = git("rev-parse", "--verify", "--end-of-options", args.revision + "^{commit}").decode().strip()
    head = git("rev-parse", "--short", "HEAD").decode().strip()
    work = Path(tempfile.mkdtemp(prefix="hi_compare_")).resolve()
    try:
        if args.keep:
            print("Keeping", work)
        print(f"Building {args.revision} ({ref[:10]}) and working tree ({head} plus local edits)",
              flush=True)
        binaries = build(work / "reference", ref, args.j), build(work / "current", None, args.j)
        passed = sum(check_model(work / f"{i:02d}_{p.stem}", p, binaries, args)
                     for i, p in enumerate(paths))
        print(f"{passed}/{len(paths)} models passed")
        return int(passed != len(paths))
    finally:
        if not args.keep:
            shutil.rmtree(work)


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, RuntimeError, subprocess.CalledProcessError) as error:
        sys.exit(f"Comparison failed: {error}")
