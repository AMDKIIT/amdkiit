#!/usr/bin/env python3
"""AMDKIIT quick regression suite.

Every case in matrix.json runs for a few steps only (2 wavefunction/SCF steps,
1 geometry step, 2 MD steps). The bands_* and dos_* cases converge a small SCF first. The suite checks that each run finishes and,
with --compare, that the total energy, forces, MD and band energies match a
recorded reference. It does not check that results are converged or
physically accurate.

Examples:
  python3 regtest/run_regtest.py --exe build/src/amdkiit2.x --compare regtest/reference.json
  python3 regtest/run_regtest.py --exe build/src/amdkiit2.x --only h2o_lda_sp si_lda_sp
  python3 regtest/run_regtest.py --exe build/src/amdkiit2.x --record my_reference.json

Python 3 standard library only.
"""

import argparse
import concurrent.futures
import json
import math
import os
import re
import shutil
import signal
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))

ENERGY_RE = re.compile(r"^#\s+(.+?)\s+=\s+(\S+)\s+A\.U\.")
END_RE = re.compile(r"Program ended at")

DEFAULT_ETOL = 1e-6   # Ha
DEFAULT_FTOL = 1e-5   # Ha/bohr
DOS_TOL = 5e-3        # integral (states) and first moment (states*eV) of a DOS column


def run_id(entry):
    return f"{entry['case']}_np{entry['np']}_g{entry['groups']}"


def prepare(entry, workdir):
    case_dir = os.path.join(HERE, "cases", entry["case"])
    rundir = os.path.join(workdir, run_id(entry))
    if os.path.isdir(rundir):
        shutil.rmtree(rundir)
    os.makedirs(rundir)
    for src_dir in (case_dir, os.path.join(HERE, "pp")):
        for name in os.listdir(src_dir):
            shutil.copy(os.path.join(src_dir, name), rundir)
    inp = os.path.join(rundir, "input.yaml")
    with open(inp) as f:
        has_parallel = re.search(r"^PARALLEL\s*:", f.read(), re.M) is not None
    if not has_parallel:
        with open(inp, "a") as f:
            f.write(f"PARALLEL:\n  MPI_GROUPS: {entry['groups']}\n")
    return rundir


def parse_energies(text):
    """The last value of every `# NAME = value A.U.` line."""
    energies = {}
    for line in text.splitlines():
        m = ENERGY_RE.match(line)
        if m:
            try:
                energies[m.group(1).strip()] = float(m.group(2))
            except ValueError:            # e.g. NaN or ****** printed by Fortran
                energies[m.group(1).strip()] = float("nan")
    return energies


def parse_forces(path):
    """All force vectors in atom_force.dat, flattened, or None."""
    if not os.path.exists(path):
        return None
    rows = [l.split() for l in open(path) if l.strip()]
    vals, i = [], 0
    while i < len(rows):
        nat = int(rows[i][0])
        for row in rows[i + 2:i + 2 + nat]:
            vals.extend(float(x) for x in row[1:4])
        i += 2 + nat
    return vals or None


def parse_md_energy(path):
    """Potential-energy column of MD_ENERGY.dat, or None."""
    if not os.path.exists(path):
        return None
    vals = [float(p[2]) for p in (l.split() for l in open(path)) if len(p) >= 3]
    return vals or None


def parse_eigenvalues(path):
    """Eigenvalues (Ha) of EIGENVALUES.dat (TASK: BANDS), or None."""
    if not os.path.exists(path):
        return None
    vals = [float(l.split()[7]) for l in open(path) if l.strip() and not l.startswith("#")]
    return vals or None


def parse_dos(path):
    """For every column of DOS.dat or PDOS_atoms.dat (and every spin) the sum
    and the first moment over the energy grid, or None."""
    if not os.path.exists(path):
        return None
    vals = []
    for block in open(path).read().split("\n\n\n"):
        rows = [[float(x) for x in l.split()] for l in block.splitlines()
                if l.strip() and not l.startswith("#")]
        step = rows[1][0] - rows[0][0]
        for col in range(1, len(rows[0])):
            vals.append(round(step * sum(r[col] for r in rows), 6))
            vals.append(round(step * sum(r[0] * r[col] for r in rows), 6))
    return vals


def run_one(entry, exe, mpirun, workdir, timeout):
    """One run. A case with input_scf.yaml runs that input first, in the same
    directory: it writes the density that input.yaml (TASK: BANDS) reads, or the
    restart files of a stopped cell optimization."""
    rundir = prepare(entry, workdir)
    t0 = time.time()
    if os.path.exists(os.path.join(rundir, "input_scf.yaml")):
        rc = launch(entry, exe, mpirun, rundir, timeout, "input_scf.yaml", "scf")
        if rc != 0:
            return {"returncode": rc, "finished": False, "energies": {},
                    "wall_s": round(time.time() - t0, 1)}
    rc = launch(entry, exe, mpirun, rundir, timeout, "input.yaml", "amdkiit")
    res = collect(rundir, rc, t0)
    # A run may name a line that its output must contain ("expect" in the matrix).
    if "expect" in entry:
        with open(os.path.join(rundir, "amdkiit.out")) as f:
            if entry["expect"] not in f.read():
                res["missing"] = entry["expect"]
    # An input that must be refused names its message ("stops" in the matrix).
    if "stops" in entry:
        with open(os.path.join(rundir, "amdkiit.out")) as f:
            res["stopped"] = entry["stops"] in f.read()
    return res


def launch(entry, exe, mpirun, rundir, timeout, inp, stem):
    cmd = mpirun.split() + ["-n", str(entry["np"]), exe, inp]
    with open(os.path.join(rundir, stem + ".out"), "w") as out, \
         open(os.path.join(rundir, stem + ".err"), "w") as err:
        proc = subprocess.Popen(cmd, cwd=rundir, stdout=out, stderr=err,
                                stdin=subprocess.DEVNULL, start_new_session=True)
        try:
            rc = proc.wait(timeout=timeout)
        except subprocess.TimeoutExpired:
            os.killpg(proc.pid, signal.SIGKILL)
            proc.wait()
            rc = 124
            err.write(f"run_regtest: killed after {timeout}s\n")
    return rc


def collect(rundir, rc, t0):
    text = open(os.path.join(rundir, "amdkiit.out")).read()
    result = {
        "returncode": rc,
        "finished": END_RE.search(text) is not None,
        "wall_s": round(time.time() - t0, 1),
        "energies": parse_energies(text),
    }
    forces = parse_forces(os.path.join(rundir, "atom_force.dat"))
    if forces is not None:
        result["forces"] = forces
    md = parse_md_energy(os.path.join(rundir, "MD_ENERGY.dat"))
    if md is not None:
        result["md_energy"] = md
    eig = parse_eigenvalues(os.path.join(rundir, "EIGENVALUES.dat"))
    if eig is not None:
        result["eigenvalues"] = eig
    for key, name in (("dos", "DOS.dat"), ("pdos", "PDOS_atoms.dat")):
        dos = parse_dos(os.path.join(rundir, name))
        if dos is not None:
            result[key] = dos
    return result


def sanity(res):
    """Checks that need no reference: the run finished and printed finite energies."""
    problems = []
    if "stopped" in res:            # the input must be refused with a message
        if res["returncode"] in (0, 124):
            problems.append(f"exit code {res['returncode']}, expected an error stop")
        if not res["stopped"]:
            problems.append("expected message is missing")
        if res["energies"]:
            problems.append("energies printed")
        return problems
    if res["returncode"] != 0:
        problems.append(f"exit code {res['returncode']}")
    if not res["finished"]:
        problems.append("no 'Program ended' line")
    if "missing" in res:
        problems.append(f"no line '{res['missing']}'")
    etot = res["energies"].get("TOTAL ENERGY")
    if etot is None and "eigenvalues" not in res:   # TASK: BANDS prints no energy
        problems.append("no TOTAL ENERGY printed")
    bad = [k for k, v in res["energies"].items() if not math.isfinite(v)]
    if bad:
        problems.append("non-finite: " + ", ".join(bad))
    return problems


def compare(ref, new, etol, ftol):
    """Total energy, forces and MD energies against the reference.

    The individual energy terms are recorded but not compared: they can move
    at the 1e-5 Ha level between identical runs while the total stays put.
    """
    problems = []
    rv = ref["energies"].get("TOTAL ENERGY")
    nv = new["energies"].get("TOTAL ENERGY")
    if rv is not None and not abs(nv - rv) <= etol:
        problems.append(f"TOTAL ENERGY: {nv:.8f} vs ref {rv:.8f} ({nv - rv:+.1e})")
    if "forces" in ref:
        got = new.get("forces")
        if got is None or len(got) != len(ref["forces"]):
            problems.append("forces missing or different length")
        else:
            d = max(abs(a - b) for a, b in zip(ref["forces"], got))
            if not d <= ftol:
                problems.append(f"force diff {d:.1e}")
    if "md_energy" in ref:
        got = new.get("md_energy")
        if got is None or len(got) != len(ref["md_energy"]):
            problems.append("MD_ENERGY.dat missing or different length")
        else:
            d = max(abs(a - b) for a, b in zip(ref["md_energy"], got))
            if not d <= etol:
                problems.append(f"MD energy diff {d:.1e}")
    if "eigenvalues" in ref:
        got = new.get("eigenvalues")
        if got is None or len(got) != len(ref["eigenvalues"]):
            problems.append("EIGENVALUES.dat missing or different length")
        else:
            d = max(abs(a - b) for a, b in zip(ref["eigenvalues"], got))
            if not d <= etol:
                problems.append(f"eigenvalue diff {d:.1e}")
    for key in ("dos", "pdos"):
        if key not in ref:
            continue
        got = new.get(key)
        if got is None or len(got) != len(ref[key]):
            problems.append(f"{key} missing or different length")
        else:
            d = max(abs(a - b) for a, b in zip(ref[key], got))
            if not d <= DOS_TOL:
                problems.append(f"{key} diff {d:.1e}")
    return problems


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--exe", required=True, help="path to amdkiit2.x")
    ap.add_argument("--matrix", default=os.path.join(HERE, "matrix.json"))
    ap.add_argument("--only", nargs="*", help="run only these case names")
    ap.add_argument("--max-np", type=int, help="skip runs with more MPI ranks")
    ap.add_argument("--mpirun", default="mpirun",
                    help='MPI launcher, e.g. "mpirun --oversubscribe" or "srun"')
    ap.add_argument("-j", "--jobs", type=int, default=1,
                    help="number of runs started at the same time")
    ap.add_argument("--workdir", default=os.path.join(HERE, "_runs"))
    ap.add_argument("--timeout", type=int, default=600, help="seconds per run")
    ap.add_argument("--compare", help="reference JSON (e.g. regtest/reference.json)")
    ap.add_argument("--record", help="write the results to this JSON file")
    ap.add_argument("--etol", type=float, default=DEFAULT_ETOL, help="energy tolerance (Ha)")
    ap.add_argument("--ftol", type=float, default=DEFAULT_FTOL, help="force tolerance (Ha/bohr)")
    args = ap.parse_args()

    exe = os.path.abspath(args.exe)
    if not os.access(exe, os.X_OK):
        sys.exit(f"error: {exe} is not an executable")
    runs = json.load(open(args.matrix))["runs"]
    if args.only:
        runs = [r for r in runs if r["case"] in args.only]
    if args.max_np:
        runs = [r for r in runs if r["np"] <= args.max_np]
    reference = json.load(open(args.compare))["results"] if args.compare else None

    results, failed = {}, []
    with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, args.jobs)) as pool:
        futures = {pool.submit(run_one, e, exe, args.mpirun, args.workdir, args.timeout): e
                   for e in runs}
        for fut in concurrent.futures.as_completed(futures):
            rid = run_id(futures[fut])
            res = fut.result()
            results[rid] = res
            problems = sanity(res)
            if reference is not None and not problems and "stopped" not in res:
                if rid in reference:
                    # A run may set its own "etol" in the matrix (see README).
                    etol = futures[fut].get("etol", args.etol)
                    problems = compare(reference[rid], res, etol,
                                       futures[fut].get("ftol", args.ftol))
                else:
                    problems = ["no reference entry"]
            status = "PASS" if not problems else "FAIL: " + "; ".join(problems)
            etot = res["energies"].get("TOTAL ENERGY")
            etxt = f"{etot:.8f}" if etot is not None else "-"
            print(f"{rid:30s} E={etxt:>16s} {res['wall_s']:6.1f}s  {status}", flush=True)
            if problems:
                failed.append(rid)

    if args.record:
        with open(args.record, "w") as f:
            json.dump({"results": dict(sorted(results.items()))}, f, indent=1)
            f.write("\n")
    print(f"\n{len(runs) - len(failed)}/{len(runs)} passed"
          + (f" (etol={args.etol:g} Ha, ftol={args.ftol:g} Ha/bohr)" if reference else ""))
    if failed:
        print("Failed: " + " ".join(sorted(failed)))
        print(f"Outputs are in {args.workdir}/<run>/amdkiit.out")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
