#!/usr/bin/env python3
"""Check the timing report that AMDKIIT prints at the end of a run.

Reads the standard output of one run and checks that the report is
consistent:
  * the "TIMING SUMMARY" block and its call tree are present
  * every section has a call count and non-negative times, self <= inclusive
  * the sections called by a section do not take longer than the section
  * the self times of the call tree add up to the run time
  * no timer start/stop mismatch and no incomplete call tree was reported
  * the named sections were called (optional, --expect NAME ...)
  * with --csv, the same checks on the complete call tree in the CSV file

Usage:
  python3 tools/timing_check.py run.log [--csv timings.csv] [--expect eval_density apply_H]

Sections below 0.1 % of the run time are not printed; use --csv to look for
them with --expect.

Exit status 0 when all checks pass, 1 otherwise. Python 3 standard library only.
"""

import argparse
import csv
import re
import sys

HEAD = "TIMING SUMMARY  (wall-clock time in seconds)"
# label (indented by 2 per level), calls, incl, self, %total, avg/call, max self, imbal
ROW = re.compile(
    r"^ (\s*\S.*?)\s+(\d+)\s+(-?[\d.]+)\s+(-?[\d.]+)\s+(-?[\d.]+)\s+(\S+)\s+(-?[\d.]+)\s+(-?[\d.]+)\s*$"
)
HIDDEN = re.compile(r"Not shown: \d+ sections .* together\s+([\d.]+) s")


def parse_log(path):
    """Rows (depth, name, calls, incl, self) of the printed tree, hidden time, problems."""
    with open(path, errors="replace") as f:
        text = f.read()
    if HEAD not in text:
        return [], 0.0, ["no timing summary in " + path]
    report = text.split(HEAD, 1)[1]
    problems = [w + " reported" for w in ("mismatches were repaired", "call tree is incomplete") if w in report]
    if "\n Call tree" not in report:
        return [], 0.0, problems + ["no call tree in " + path]
    rows, hidden = [], 0.0
    for line in report.split("\n Call tree", 1)[1].splitlines()[1:]:
        if line.startswith((" ---", " ===")):
            break
        m = ROW.match(line)
        h = HIDDEN.search(line)
        if m:
            depth = (len(m[1]) - len(m[1].lstrip())) // 2
            rows.append((depth, m[1].strip(), int(m[2]), float(m[3]), float(m[4])))
        elif h:
            hidden = float(h[1])
    return rows, hidden, problems


def parse_csv(path):
    with open(path) as f:
        return [
            (int(r["depth"]), r["name"], int(r["calls"]), float(r["incl_avg_s"]), float(r["self_avg_s"]))
            for r in csv.DictReader(f)
        ]


def check(rows, hidden, unit, where):
    """Consistency of one call tree; unit = rounding error of one printed time."""
    if not rows or rows[0][:2] != (0, "total"):
        return [f"{where}: the call tree does not start with 'total'"]
    problems = []
    for i, (depth, name, calls, incl, self_) in enumerate(rows):
        if calls <= 0:
            problems.append(f"{where}: {name}: call count {calls}")
        if incl < 0.0 or self_ < 0.0:
            problems.append(f"{where}: {name}: negative time")
        if self_ > incl + 2 * unit:
            problems.append(f"{where}: {name}: self {self_} > inclusive {incl}")
        children = []
        for row in rows[i + 1:]:
            if row[0] <= depth:
                break
            if row[0] == depth + 1:
                children.append(row[3])
        if sum(children) > incl + (len(children) + 1) * unit:
            problems.append(f"{where}: {name}: its sections take {sum(children):.3f} s, more than its {incl} s")
    total = rows[0][3]
    summed = sum(r[4] for r in rows) + hidden
    if abs(summed - total) > (len(rows) + 2) * unit:
        problems.append(f"{where}: self times add up to {summed:.3f} s, but the run took {total:.3f} s")
    return problems


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("log")
    ap.add_argument("--csv")
    ap.add_argument("--expect", nargs="*", default=[])
    args = ap.parse_args()

    rows, hidden, problems = parse_log(args.log)
    if rows or not problems:
        problems += check(rows, hidden, 0.0005, "report")
    names = {r[1] for r in rows}
    if args.csv:
        full = parse_csv(args.csv)
        # CSV times have 7 significant digits
        problems += check(full, 0.0, 1e-6 * max([1.0] + [r[3] for r in full]), "CSV")
        csv_names = {r[1] for r in full}
        if names - csv_names:
            problems.append("printed sections missing from the CSV: " + ", ".join(sorted(names - csv_names)))
        names |= csv_names
    for name in args.expect:
        if name not in names:
            problems.append(f"expected section not reported: {name}")
    if problems:
        print("FAIL")
        for p in problems:
            print("  " + p)
        return 1
    print(f"PASS  {len(rows)} sections")
    return 0


if __name__ == "__main__":
    sys.exit(main())
