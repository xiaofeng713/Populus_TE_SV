#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Compare the strict and loose TE reconstruction rules (FIG3-001 v002).

Decision rule from plan.md 4.3:
  if max class shift < 5 percentage points and unresolved difference < 3 points
     -> strict becomes the main result, loose is the sensitivity analysis
  otherwise -> report both and ask the user

Writes 02_Source_Data_v002/rule_comparison.tsv
"""
import collections
import csv
import os

ROOT = r"A:/Populus_TE/09_Analysis_Results/TE_SV_DS"
SD = os.path.join(ROOT, "02_Source_Data_v002")
CLASSES = ["single_element_boundary", "element_partial", "multi_element_segment",
           "te_within_larger_event", "no_te_detected"]


def load(rule):
    p = os.path.join(SD, "event_te_%s.tsv" % rule)
    out = {}
    with open(p) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            out[r["record_id"]] = r
    return out


def main():
    a = load("strict")
    b = load("loose")
    keys = [k for k in a if k in b]
    main_a = [a[k] for k in keys
              if a[k]["svtype"] != "INV" and a[k]["resolution_status"] == "resolved"]
    main_b = [b[k] for k in keys
              if b[k]["svtype"] != "INV" and b[k]["resolution_status"] == "resolved"]

    rows = []
    max_shift = 0.0
    for c in CLASSES:
        na = sum(1 for r in main_a if r["structure_class"] == c)
        nb = sum(1 for r in main_b if r["structure_class"] == c)
        pa, pb = 100 * na / len(main_a), 100 * nb / len(main_b)
        rows.append([c, na, "%.2f" % pa, nb, "%.2f" % pb, "%.2f" % (pb - pa)])
        max_shift = max(max_shift, abs(pb - pa))

    agree = sum(1 for k in keys
                if a[k]["structure_class"] == b[k]["structure_class"])
    unres = [sum(1 for r in x if r["resolution_status"] != "resolved")
             for x in (main_a, main_b)]

    with open(os.path.join(SD, "rule_comparison.tsv"), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["structure_class", "n_strict", "pct_strict",
                    "n_loose", "pct_loose", "shift_pp"])
        w.writerows(rows)
        w.writerow(["same_class_records", agree,
                    "%.2f%%" % (100 * agree / len(keys)), "", "", ""])
        w.writerow(["unresolved", unres[0], "", unres[1], "", ""])

    print("%-26s %9s %8s %9s %8s %8s" % ("class", "strict", "pct", "loose", "pct", "shift"))
    for r in rows:
        print("%-26s %9s %7s%% %9s %7s%% %7s" % tuple(r))
    print("\nsame class: %d / %d (%.2f%%)" % (agree, len(keys), 100 * agree / len(keys)))
    print("unresolved: %d vs %d" % (unres[0], unres[1]))
    print("max class shift: %.2f pp -> %s" %
          (max_shift, "strict as main, loose as sensitivity"
           if max_shift < 5 else "report both"))


if __name__ == "__main__":
    main()
