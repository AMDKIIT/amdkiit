#!/usr/bin/env python3
"""Test RESTART: MAXRUNTIME for every TASK.

Each test takes a case of regtest/cases, makes it far too long, and sets
MAXRUNTIME to a few seconds. The run must
  * end normally, soon after the limit, with the MAXRUNTIME message
  * leave the files of its task (restart files, or the finished k points)
  * be readable: a second run with READ: true starts from the saved energy

Usage (from the top-level directory, about one minute):
  python3 tools/maxruntime_test.py --exe build/src/amdkiit2.x [-j 4] [--only NAME ...]

Exit status 0 when all tests pass, 1 otherwise. Python 3 standard library only.
"""

import argparse
import concurrent.futures
import glob
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LONG_CG = [(r"(WAVEFUNCTION:(?:\n +.*)*?\n +MAX_STEPS:) *\d+", r"\1 99999"), (r"GRAD_CUTOFF: *\S+", "GRAD_CUTOFF: 1.0e-30")]
LONG_DAV = [(r"SCF_MAX: *\d+", "SCF_MAX: 99999"), (r"SCF_TOL: *\S+", "SCF_TOL: -1.0")]
LONG_GEO = [(r"(WAVEFUNCTION:(?:\n +.*)*?\n +MAX_STEPS:) *\d+", r"\1 200"),
            (r"(GEOMETRY:(?:\n +.*)*?\n +MAX_STEPS:) *\d+", r"\1 99999"),
            (r"(GEOMETRY:(?:\n +.*)*?\n +GRAD_CUTOFF:) *\S+", r"\1 1.0e-30")]
LONG_MD = [(r"(\nDYNAMICS:(?:\n +.*)*?\n +MAX_STEPS:) *\d+", r"\1 99999")]
LONG_PATH = [(r"(\[[^\]]*, )4\]", r"\g<1>40]")]
WF, GEO = "RESTART_WF/COEFFICIENT", "RESTART_GEO/COEFFICIENT"

# name: (case, ranks, groups, limit in s, changes, files that must exist)
TESTS = {
    "wf_cg": ("h2_pbe_sp", 1, 1, 2, LONG_CG, [WF + ".1"]),
    "wf_cg_groups": ("h2_pbe_sp", 2, 2, 2, LONG_CG, [WF + ".1"]),
    "wf_cg_k": ("k3b_si_prim", 1, 1, 4, LONG_CG, [WF + "_K.1"]),
    "wf_dav": ("h2_pbe_dav", 2, 1, 2, LONG_DAV, [WF + ".1"]),
    "wf_dav_k": ("k3g_h2_dav", 1, 1, 2, LONG_DAV, [WF + "_K.1"]),
    "geo_in_scf": ("h2_pbe_geo", 2, 1, 2, LONG_CG, [GEO + ".1", "RESTART_GEO/COORDINATE.1"]),
    "geo_steps": ("h2_pbe_geo", 1, 1, 3, LONG_GEO, [GEO + ".1", "RESTART_GEO/COORDINATE.1"]),
    "geo_dav": ("si_lda_dav_scf_geo", 2, 1, 2, LONG_DAV, [GEO + ".1", "RESTART_GEO/COORDINATE.1"]),
    "md": ("ch_pbe_bomd", 2, 1, 3, LONG_MD, [WF + ".1", "MD_TRAJECTORY.xyz"]),
    "md_mts": ("ch_pbe_mts", 1, 1, 4, LONG_MD, [WF + ".1", "MD_TRAJECTORY.xyz"]),
    "md_k": ("k8_h2_md", 1, 1, 3, LONG_MD, [WF + "_K.1", "MD_TRAJECTORY.xyz"]),
    "bands": ("bands_si", 1, 1, 3, LONG_PATH, ["EIGENVALUES.dat", "bands.dat"]),
    "bands_groups": ("bands_si", 2, 2, 3, LONG_PATH, ["EIGENVALUES.dat", "bands.dat"]),
}
# added to the input of both runs
EXTRA = {"md_k": "KPOINTS:\n  MESH: [2, 1, 1]\n  SHIFT: [0, 0, 0]\n"}
# CG and k-point CG lines start with '#'; the Davidson lines with the SCF number
ENERGY = re.compile(r"^(?:#\s*\d+\s+|\s*\d+\s*)(-\d+\.\d{6,8})\s", re.M)


def launch(cmd, rundir, name, inp, np, exe, timeout=90):
    with open(os.path.join(rundir, inp)) as f:
        text = f.read()
    t0 = time.time()
    try:
        p = subprocess.run(cmd.split() + ["-np", str(np), exe, inp], cwd=rundir, timeout=timeout,
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, errors="replace")
        rc, out = p.returncode, p.stdout
    except subprocess.TimeoutExpired as e:
        rc, out = "timeout", (e.stdout or b"").decode(errors="replace")
    with open(os.path.join(rundir, name + ".out"), "w") as f:
        f.write(out)
    # without the echo of the input file
    return rc, out.replace(text, ""), time.time() - t0


def run_test(name, exe, mpirun, workdir):
    case, np, groups, limit, changes, files = TESTS[name]
    rundir = os.path.join(workdir, name)
    shutil.copytree(os.path.join(ROOT, "regtest", "cases", case), rundir)
    for f in glob.glob(os.path.join(ROOT, "regtest", "pp", "*")):
        shutil.copy(f, rundir)
    with open(os.path.join(rundir, "input.yaml")) as f:
        base = f.read().rstrip() + "\n" + EXTRA.get(name, "")
    if groups > 1:
        base = re.sub(r"\nPARALLEL:(\n +.*)*", "", base) + f"PARALLEL:\n  MPI_GROUPS: {groups}\n"
    if os.path.exists(os.path.join(rundir, "input_scf.yaml")):
        rc, _, _ = launch(mpirun, rundir, "scf", "input_scf.yaml", 1, exe)
        if rc != 0:
            return [f"SCF before the test failed ({rc})"], ""
    text = base
    for pattern, new in changes:
        text, n = re.subn(pattern, new, text)
        if n == 0:
            return [f"test setup: {pattern} not found in {case}"], ""
    bands = "TASK: BANDS" in base
    write = "false" if bands else "true"
    text += f'RESTART:\n  WRITE: {write}\n  MAXRUNTIME: "00:00:{limit:02d}"\n'
    with open(os.path.join(rundir, "input.yaml"), "w") as f:
        f.write(text)
    rc, out, wall = launch(mpirun, rundir, "stop", "input.yaml", np, exe)
    problems = []
    if rc != 0:
        problems.append(f"exit status {rc}")
    if out.count("MAXRUNTIME reached at step") != 1:
        problems.append("no MAXRUNTIME message, or more than one")
    if "Program ended at" not in out:
        problems.append("the run did not reach the end of the program")
    if wall > limit + 10:
        problems.append(f"stopped only after {wall:.1f} s")
    for f in files:
        path = os.path.join(rundir, f)
        if not os.path.exists(path) or os.path.getsize(path) == 0:
            problems.append(f"missing or empty: {f}")
    where = re.search(r"MAXRUNTIME reached at step \d+: *[\d.]+ s", out)
    info = where.group(0)[len("MAXRUNTIME reached at "):] if where else ""
    if problems:
        return problems, info
    if bands:
        done, total = map(int, re.search(r"only the first (\d+) of (\d+)", out).groups())
        with open(os.path.join(rundir, "EIGENVALUES.dat")) as f:
            rows = [line.split() for line in f if not line.startswith("#")]
        if not 0 < done < total or {int(r[1]) for r in rows} != set(range(1, done + 1)):
            problems.append("EIGENVALUES.dat does not hold exactly the finished k points")
        if any(float(r[8]) == 0.0 for r in rows):
            problems.append("EIGENVALUES.dat has k points that were not calculated")
        return problems, f"{info}, {done} of {total} k points"

    with open(os.path.join(rundir, "input.yaml"), "w") as f:
        f.write(base + "RESTART:\n  WRITE: false\n  READ: true\n")
    rc, out2, _ = launch(mpirun, rundir, "read", "input.yaml", np, exe)
    before, after = ENERGY.findall(out), ENERGY.findall(out2)
    if rc != 0 or not before or not after:
        return [f"reading the restart failed ({rc})"], info
    info += f", E {before[-1]} -> {after[0]}"
    # MD restarts at the coordinates of the input, so its energy differs
    if "TASK: MOLECULAR" not in base and abs(float(before[-1]) - float(after[0])) > 2.0e-3:
        problems.append("the restarted run does not continue from the saved energy")
    return problems, info


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--exe", required=True)
    ap.add_argument("--mpirun", default="mpirun")
    ap.add_argument("-j", "--jobs", type=int, default=2)
    ap.add_argument("--only", nargs="*", choices=list(TESTS), metavar="NAME")
    ap.add_argument("--workdir", help="keep the run directories here (must not exist)")
    args = ap.parse_args()
    exe = os.path.abspath(args.exe)
    workdir = os.path.abspath(args.workdir) if args.workdir else tempfile.mkdtemp(prefix="amdkiit_maxrt_")
    failed = 0
    try:
        with concurrent.futures.ThreadPoolExecutor(args.jobs) as pool:
            jobs = {n: pool.submit(run_test, n, exe, args.mpirun, workdir) for n in (args.only or TESTS)}
            for name, job in jobs.items():
                problems, info = job.result()
                failed += bool(problems)
                print(f"{name:14s} {'FAIL' if problems else 'PASS'}  {info}", flush=True)
                for p in problems:
                    print("    " + p)
    finally:
        if not args.workdir:
            shutil.rmtree(workdir, ignore_errors=True)
    print(f"{len(jobs) - failed}/{len(jobs)} passed")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
