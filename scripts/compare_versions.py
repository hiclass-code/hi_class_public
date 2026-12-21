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


# Normalize cross-spectra by the reference auto-spectra, including at a
# sign change. CLASS uses TPhi and Ephi for the lensing cross-spectra.
CROSS = {"te": ("tt", "ee"), "tphi": ("tt", "phiphi"), "ephi": ("ee", "phiphi")}
TITLES = {"background": "Background", "pk": "P(k)", "pk_cb": "Pcb(k)",
          "cl": "Cl", "cl_lensed": "Cl lensed"}


def read_table(path):
    data = np.loadtxt(path, ndmin=2)
    if not data.size or data.shape[1] < 2:
        raise ValueError(f"{path.parent.name} empty or incomplete table")
    names = columns(path)
    if not names:
        names = [f"#{i+1}" for i in range(data.shape[1])]
    if len(names) != data.shape[1]:
        raise ValueError(f"{path.parent.name} header width differs from data")
    # Match repeated labels by occurrence, without dropping duplicate columns.
    counts, fields = {}, {}
    for name, values in zip(names, data.T):
        counts[name] = counts.get(name, 0) + 1
        fields[name, counts[name]] = values
    return fields


def compare(old, new, rtol, atol, grid_rtol=0., background_floor=0.):
    ref, cur = read_table(old), read_table(new)
    grid = next(iter(ref))
    if grid not in cur:
        raise ValueError(f"missing coordinate {grid[0]}")
    common = [key for key in ref if key in cur and key != grid]
    if not common:
        raise ValueError("no shared data columns")
    notes = []
    removed, added = len(ref) - len(common) - 1, len(cur) - len(common) - 1
    if removed or added:
        notes.append(f"columns +{added}/-{removed}")
    if [key for key in ref if key in cur] != [key for key in cur if key in ref]:
        notes.append("columns reordered")

    x, y = ref[grid], cur[grid]
    if len(x) != len(y):
        raise ValueError(f"grid size {len(x)} vs {len(y)}")
    if not np.isfinite(x).all() or not np.isfinite(y).all():
        raise ValueError("non-finite coordinate")
    if not np.array_equal(x, y):
        # Multipoles are discrete. Never match different ell values.
        if grid[0] in ("l", "ell") or not np.allclose(y, x, rtol=grid_rtol, atol=0):
            i = np.argmax(y != x)
            raise ValueError(f"grid differs at row {i+1} ({x[i]:.12g} vs {y[i]:.12g})")
        notes.append("grid within tolerance")

    autos = {name.lower(): values for (name, n), values in ref.items() if n == 1}
    passed, maximum, worst = True, 0., ""
    for key in common:
        name = key[0]
        a, b = ref[key], cur[key]
        for side, values in (("reference", a), ("current", b)):
            if not np.isfinite(values).all():
                raise ValueError(f"{side} non-finite {name} at row {np.argmin(np.isfinite(values))+1}")
        if np.array_equal(a, b):
            continue
        scale = np.abs(a)
        pair = CROSS.get(name.lower())
        if pair and all(auto in autos for auto in pair):
            scale = np.sqrt(np.abs(autos[pair[0]])) * np.sqrt(np.abs(autos[pair[1]]))
        diff = np.abs(b - a)
        if background_floor:
            # Only suppress pairs that are tiny on both sides. A global peak
            # alone would hide late-time pressure changes across many decades.
            diff[(scale < background_floor) & (np.abs(b) < background_floor)] = 0.
        # An unchanged zero contributes zero. A change from zero has no
        # finite relative error, but may still satisfy the absolute tolerance.
        rel = np.divide(diff, scale, out=np.zeros_like(diff), where=scale != 0)
        rel[(scale == 0) & (diff != 0)] = np.inf
        i = rel.argmax()
        if rel[i] > maximum:
            maximum, worst = rel[i], name
        if np.any(diff > atol + rtol * scale):
            passed = False
    return passed, maximum, worst, ", ".join(notes)


def compare_outputs(old, new, before, after, args):
    cells, notes, errors = {}, [], []
    passed = True
    for name in sorted(before | after):
        key = name[len("result_"):-4]
        title = TITLES.get(key, key)
        if name not in before or name not in after:
            cells[key] = "MISSING"
            errors.append(f"{title} missing in {'reference' if name not in before else 'current'}")
            passed = False
            continue
        try:
            ok, maximum, worst, note = compare(old / name, new / name, args.rtol,
                                                args.atol, args.grid_rtol,
                                                args.background_floor if key == "background" else 0.)
        except (ValueError, OSError) as exc:
            cells[key] = "ERROR"
            errors.append(f"{title} {exc}")
            passed = False
            continue
        passed &= ok
        value = f"{maximum:.2e}" if maximum else "0"
        if worst and key in ("background", "cl", "cl_lensed"):
            value += f" {worst}"
        cells[key] = value if ok else value + "*"
        if note:
            notes.append(f"{title} {note}")
    return "PASS" if passed else "FAIL", cells, notes, errors


def check_model(folder, path, binaries, args):
    folder.mkdir()
    config = settings(path, args.full)
    outputs, errors = {}, []
    failed = []
    for side, binary in zip(("reference", "current"), binaries):
        try:
            outputs[side] = run_model(binary, folder / side, config, args.full)
        except (RuntimeError, ValueError, OSError) as exc:
            failed.append(side)
            message = str(exc).strip().splitlines()[-1].split("is true; ")[-1]
            errors.append(f"{side} {message[:110]}")
    if errors:
        status = "BOTH ERR" if len(failed) == 2 else ("REF ERR" if failed[0] == "reference" else "CUR ERR")
        return status, {}, [], errors
    return compare_outputs(folder / "reference", folder / "current",
                           outputs["reference"], outputs["current"], args)


def report(results):
    keys = set().union(*(cells for _, (_, cells, _, _) in results))
    order = [k for k in TITLES if k in keys] + sorted(keys - TITLES.keys())
    rows = [["Model", "Status"] + [TITLES.get(k, k) for k in order]]
    footnotes = {}
    for model, (status, cells, notes, errors) in results:
        if notes:
            number = footnotes.setdefault(", ".join(notes), len(footnotes) + 1)
            status += f" ({number})"
        rows.append([model, status] + [cells.get(k, "-") for k in order])
        for error in errors:
            print(f"  {model} | {error}")
    print("\nMaximum relative differences (TE, TPhi and Ephi normalized by reference auto-spectra)")
    widths = [max(map(len, col)) for col in zip(*rows)]
    for i, row in enumerate(rows):
        line = "  ".join(value.ljust(width) for value, width in zip(row, widths)).rstrip()
        print(line)
        if not i:
            print("  ".join("-" * width for width in widths))
    print("* outside tolerance    - unavailable")
    for note, number in footnotes.items():
        print(f"({number}) {note}")
    passed = sum(result[0] == "PASS" for _, result in results)
    print(f"{passed}/{len(results)} models passed")
    return int(passed != len(results))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("revision", nargs="?", default="HEAD^1", help="reference (default HEAD^1)")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--all", action="store_true", help="all current gravity_models/*.ini")
    group.add_argument("--models", nargs="+", help="model names or paths to .ini files")
    parser.add_argument("--full", action="store_true", help="include polarization and lensing up to ell=2500, k_max=10/Mpc")
    parser.add_argument("--rtol", type=float, default=0., help="relative tolerance (default 0)")
    parser.add_argument("--background-floor", type=float, default=1e-20,
                        help="absolute cutoff for pairs of tiny background values (default 1e-20, 0 disables)")
    parser.add_argument("--grid-rtol", type=float, default=0., help="relative tolerance for continuous grids (default 0)")
    parser.add_argument("--atol", type=float, default=0., help="absolute tolerance (default 0)")
    parser.add_argument("-j", type=int, default=min(4, os.cpu_count() or 1), help="parallel build jobs")
    parser.add_argument("--keep", action="store_true", help="retain temporary builds, configs, logs and outputs")
    args = parser.parse_args()
    if args.j < 1 or any(not np.isfinite(t) or t < 0 for t in (args.rtol, args.atol, args.grid_rtol, args.background_floor)):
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
        results = []
        for i, path in enumerate(paths):
            print(f"[{i+1}/{len(paths)}] {path.stem}", flush=True)
            result = check_model(work / f"{i:02d}_{path.stem}", path, binaries, args)
            results.append((path.stem, result))
        return report(results)
    finally:
        if not args.keep:
            shutil.rmtree(work)


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, RuntimeError, subprocess.CalledProcessError) as error:
        sys.exit(f"Comparison failed: {error}")
