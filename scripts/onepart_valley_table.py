#!/usr/bin/env python3
"""Prints the valley table from readout files, counting from the rows.

Usage: onepart_valley_table.py <tag>=<dir> ...   (files are <dir>/<tag>-<precision>-<jitter>.txt)

Two sheets within eps of each other may come out crossing or not, so a self-crossing no deeper than the mesh's eps is a pass. A deeper one is a failure. Each cell is ok/eps/xeps/XDEEP/fail/wrong:
  ok     closed, no crossing, inside the strict band                    pass
  eps    closed, no crossing, inside eps times the truth's area         pass
  xeps   closed, crosses itself no deeper than eps, inside that band    pass
  XDEEP  closed, crosses itself deeper than eps                         failure
  fail   open, unresolved, raised, non-manifold or unread               failure
  wrong  closed, called resolved, outside eps times the area            wrong
then (pass) = ok + eps + xeps.
Older readouts have no word for a crossing: there a crossing row graded `eps` is
xeps and one graded `fail` is XDEEP.
"""
import os
import re
import sys

ROW = re.compile(
    r"^(\S+)\s+(\d+)\s+(\S+)\s+(-?[\d.]+)\s+(-?[\d.]+)\s+(\S+)\s+([\d.]+)\s+"
    r"(ok|eps|xeps|XDEEP|fail|WRONG)\b(.*)$")
NAME = re.compile(r"^([0-9.]+(?:e-?\d+)?)-(.+)$")
KEYS = ["ok", "eps", "xeps", "xdeep", "fail", "wrong"]


def cell(path):
    if not os.path.exists(path):
        return None
    counts = dict.fromkeys(KEYS, 0)
    done = False
    with open(path, errors="replace") as f:
        for line in f:
            if "PASSED" in line or "FAILED" in line:
                done = True
            m = ROW.match(line)
            if not m:
                continue
            grade = m.group(8).lower()
            if "crosses" in m.group(9):
                grade = {"eps": "xeps", "fail": "xdeep"}.get(grade, grade)
            counts[grade] += 1
    if not done:
        return None
    return counts


def main():
    tags = [a.split("=", 1) for a in sys.argv[1:]]
    cells = set()
    for tag, d in tags:
        for name in os.listdir(d):
            if name.startswith(tag + "-") and name.endswith(".txt"):
                m = NAME.match(name[len(tag) + 1:-4])
                if m:
                    cells.add((float(m.group(1)), m.group(1),
                               float(m.group(2)), m.group(2)))
    print("cells are ok/eps/xeps/XDEEP/fail/wrong, "
          "then (pass = ok + eps + xeps) of 129")
    for _, rel in sorted({(c[0], c[1]) for c in cells}):
        print("\nrelative precision %s" % rel)
        print("| jitter | " + " | ".join(t for t, _ in tags) + " |")
        print("|---|" + "---|" * len(tags))
        for _, jit in sorted({(c[2], c[3]) for c in cells if c[1] == rel}):
            row = []
            for tag, d in tags:
                c = cell(os.path.join(d, "%s-%s-%s.txt" % (tag, rel, jit)))
                if c is None:
                    row.append("-")
                    continue
                total = sum(c.values())
                text = "/".join(str(c[k]) for k in KEYS)
                text += " (%d)" % (c["ok"] + c["eps"] + c["xeps"])
                if total != 129:
                    text += " of %d" % total
                row.append(text)
            print("| %s | " % jit + " | ".join(row) + " |")


if __name__ == "__main__":
    main()
