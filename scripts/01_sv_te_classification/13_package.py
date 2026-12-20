#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Assemble the FIG3-001 v002 delivery package from the analysis directory.

Copies code, summary tables, logs and documents into a staging tree, and writes
a 2,000-per-class sample of the event table (the full table is 118 MB and stays
in the analysis directory, listed in inputs.csv by path and SHA256).

Usage:
  python 13_package.py --dst <target dir>
"""
import argparse
import collections
import csv
import hashlib
import json
import os
import shutil

ROOT = r"A:/Populus_TE/09_Analysis_Results/TE_SV_DS"
SD = os.path.join(ROOT, "02_Source_Data_v002")
SCR = os.path.join(ROOT, "01_Scripts")
REP = os.path.join(ROOT, "04_Report")
CLASSES = ["single_element_boundary", "element_partial", "multi_element_segment",
           "te_within_larger_event", "no_te_detected"]


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest().upper()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dst", required=True)
    ap.add_argument("--per-class", type=int, default=2000)
    a = ap.parse_args()
    dst = a.dst
    for sub in ("code/tests", "data", "logs", "figures"):
        os.makedirs(os.path.join(dst, sub), exist_ok=True)

    # ---- code ----
    for f in sorted(os.listdir(SCR)):
        if f.endswith(".py") or f.endswith(".awk"):
            shutil.copy2(os.path.join(SCR, f), os.path.join(dst, "code", f))
    for f in sorted(os.listdir(os.path.join(SCR, "tests"))):
        if f.endswith(".py"):
            shutil.copy2(os.path.join(SCR, "tests", f),
                         os.path.join(dst, "code", "tests", f))

    # ---- data ----
    # the full event tables (118 MB each) and the loose-rule breakpoint table
    # stay in the analysis directory; they are listed in inputs.csv by path
    skip = {"event_te_strict.tsv", "event_te_loose.tsv",
            "breakpoints_loose.tsv", "event_te_sample_2000per_class.tsv"}
    for f in sorted(os.listdir(SD)):
        p = os.path.join(SD, f)
        if not os.path.isfile(p) or f in skip or f.startswith("fai"):
            continue
        if f.endswith((".tsv", ".json", ".csv", ".md")):
            if f in ("response.md", "methods.md", "run.md", "handoff.md"):
                shutil.copy2(p, os.path.join(dst, f))
            else:
                shutil.copy2(p, os.path.join(dst, "data", f))
    shutil.copy2(os.path.join(REP, "validation_report_v002.md"),
                 os.path.join(dst, "validation_report.md"))
    shutil.copy2(os.path.join(REP, "计算汇报_v002.md"),
                 os.path.join(dst, "计算汇报_v002.md"))
    stale = os.path.join(dst, "计算汇报_v001.md")
    if os.path.exists(stale):
        os.remove(stale)

    # ---- event table sample ----
    src = os.path.join(SD, "event_te_strict.tsv")
    with open(src) as f:
        rd = csv.reader(f, delimiter="\t")
        head = next(rd)
        buckets = collections.defaultdict(list)
        for row in rd:
            cls = row[head.index("structure_class")] or "unresolved"
            if len(buckets[cls]) < a.per_class:
                buckets[cls].append(row)
    n = 0
    with open(os.path.join(dst, "data", "event_te_sample.tsv"), "w",
              newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(head)
        for cls in sorted(buckets):
            for row in buckets[cls]:
                w.writerow(row)
                n += 1
    print("event table sample: %d rows" % n)

    # ---- logs ----
    for f in sorted(os.listdir(os.path.join(ROOT, "02_Source_Data"))):
        if f.startswith("log_v002"):
            shutil.copy2(os.path.join(ROOT, "02_Source_Data", f),
                         os.path.join(dst, "logs", f))

    # drop files left over from a previous staging run
    for f in ("data/event_te_sample_2000per_class.tsv", "data/breakpoints_loose.tsv"):
        p = os.path.join(dst, f)
        if os.path.exists(p):
            os.remove(p)

    # ---- manifest ----
    man = {}
    for base, _, files in os.walk(dst):
        for f in sorted(files):
            if f == "manifest.json":
                continue
            p = os.path.join(base, f)
            man[os.path.relpath(p, dst).replace("\\", "/")] = {
                "bytes": os.path.getsize(p), "sha256": sha(p)}
    json.dump({"files": man, "n_files": len(man)},
              open(os.path.join(dst, "manifest.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)
    print("package: %d files, %d bytes"
          % (len(man), sum(v["bytes"] for v in man.values())))
    for k in sorted(man):
        print("  %-46s %10d" % (k, man[k]["bytes"]))


if __name__ == "__main__":
    main()
