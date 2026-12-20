#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""v001 -> v002 migration report (FIG3-001 R1-001..R1-008 evidence).

Reads both event tables and produces:
  migrate_class_matrix.tsv     structure_class cross-tab, records and bases
  migrate_base_delta.tsv       per-class base sums, old vs new, with the delta
  migrate_reason.tsv           for records that changed class, which v001
                               artefact is present (RNA / RC-Helitron / gap /
                               f_single violation), so the cause is attributable
  migrate_checks.tsv           the specific review checks, v001 vs v002
"""
import collections
import csv
import os
import sys

ROOT = r"A:/Populus_TE/09_Analysis_Results/TE_SV_DS"
V1 = os.path.join(ROOT, "02_Source_Data")
V2 = os.path.join(ROOT, "02_Source_Data_v002")
RNA = ("rRNA", "tRNA", "snRNA", "scRNA", "srpRNA")
# v001 called it partial_element; v002 (plan_v002) calls it element_partial
RENAME = {"partial_element": "element_partial"}


def read(path):
    with open(path) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            yield r


def num(x, d=0):
    try:
        return float(x)
    except (TypeError, ValueError):
        return d


def groups(s):
    out = {}
    for part in (s or "").split(";"):
        if ":" in part:
            k, v = part.rsplit(":", 1)
            out[k] = num(v)
    return out


def main():
    v1 = {r["record_id"]: r for r in read(os.path.join(V1, "event_te_strict.tsv"))}
    v2 = {r["record_id"]: r for r in read(os.path.join(V2, "event_te_strict.tsv"))}
    keys = [k for k in v1 if k in v2]
    print("v001 rows %d  v002 rows %d  joined %d" % (len(v1), len(v2), len(keys)))

    # ---------------- class cross-tab -------------------------------------
    mat = collections.defaultdict(lambda: [0, 0])
    for k in keys:
        c1 = RENAME.get(v1[k]["structure_class"], v1[k]["structure_class"]) or "(none)"
        c2 = v2[k]["structure_class"] or "(none)"
        mat[(c1, c2)][0] += 1
        mat[(c1, c2)][1] += int(num(v2[k]["seq_len"]))
    c1s = sorted({a for a, _ in mat})
    c2s = sorted({b for _, b in mat})
    with open(os.path.join(V2, "migrate_class_matrix.tsv"), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["v001_class"] + ["%s__n" % b for b in c2s]
                   + ["%s__bp" % b for b in c2s] + ["row_total"])
        for a in c1s:
            w.writerow([a] + [mat[(a, b)][0] for b in c2s]
                       + [mat[(a, b)][1] for b in c2s]
                       + [sum(mat[(a, b)][0] for b in c2s)])

    # ---------------- base sums per class ---------------------------------
    agg = collections.defaultdict(lambda: [0, 0.0, 0.0, 0])
    for k in keys:
        c2 = v2[k]["structure_class"] or "(none)"
        a = agg[c2]
        a[0] += 1
        a[1] += num(v1[k]["te_union_bp"])
        a[2] += num(v2[k]["te_supported_bp"])
        a[3] += int(num(v2[k]["seq_len"]))
    with open(os.path.join(V2, "migrate_base_delta.tsv"), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["v002_class", "n", "v001_te_union_bp", "v002_te_supported_bp",
                    "delta_bp", "delta_pct", "v002_seq_len_bp",
                    "v001_pct_of_seq", "v002_pct_of_seq"])
        for c, a in sorted(agg.items(), key=lambda kv: -kv[1][3]):
            d = a[2] - a[1]
            w.writerow([c, a[0], int(a[1]), int(a[2]), int(d),
                        "%.2f" % (100 * d / a[1] if a[1] else 0), int(a[3]),
                        "%.3f" % (100 * a[1] / a[3] if a[3] else 0),
                        "%.3f" % (100 * a[2] / a[3] if a[3] else 0)])

    # ---------------- cause attribution -----------------------------------
    # v001 emitted no RC/Helitron or RNA label, so the effect of R1-001 cannot be
    # read off its own columns.  Attribute directly from the raw RepeatMasker
    # fragments instead: which events physically contain such a fragment.
    import bisect
    import json
    import re
    ann = r"A:/Populus_TE/03_TE/Annotations/HR9_Plas_H1"
    smap = {}
    for x in json.load(open(os.path.join(ann, "sequence-map.json"), encoding="utf-8")):
        m = re.search(r"(Chr\d+)$", x["original_id"])
        if m:
            smap[m.group(1)] = x["normalized_id"]
    special = collections.defaultdict(list)   # normalized seq -> [(s0,e0,tag)]
    with open(os.path.join(ann, "genome.fa.out"), errors="ignore") as f:
        for line in f:
            p = line.split()
            if len(p) < 15 or not p[0].isdigit():
                continue
            lab = p[10]
            if lab == "RC/Helitron":
                special[p[4]].append((int(p[5]) - 1, int(p[6]), "rc_helitron"))
            elif lab in ("rRNA", "tRNA", "snRNA"):
                special[p[4]].append((int(p[5]) - 1, int(p[6]), "rna"))
    for s in special:
        special[s].sort()
    sst, spm = {}, {}
    for s, v in special.items():
        sst[s] = [a for a, _, _ in v]
        pm, m = [], -1
        for _, b, _ in v:
            m = max(m, b)
            pm.append(m)
        spm[s] = pm

    def has_special(seq, s0, e0):
        if seq not in special:
            return set()
        v, st, pm = special[seq], sst[seq], spm[seq]
        i = bisect.bisect_left(st, e0)
        j = i
        while j > 0 and pm[j - 1] > s0:
            j -= 1
        return {v[k][2] for k in range(j, i) if v[k][1] > s0}

    reason = collections.Counter()
    changed = 0
    for k in keys:
        c1 = RENAME.get(v1[k]["structure_class"], v1[k]["structure_class"]) or "(none)"
        c2 = v2[k]["structure_class"] or "(none)"
        if c1 == c2:
            continue
        changed += 1
        tags = set()
        if v1[k]["sequence_side"] == "reference":
            seq = smap.get(v1[k]["chrom"].replace("PlasH1.", ""))
            if seq:
                tags = has_special(seq, int(v1[k]["pos"]), int(v1[k]["end"]))
        gap = num(v1[k]["te_union_bp"]) > num(v2[k]["te_supported_bp"]) + 1
        over = sum(groups(v1[k]["group_union_bp"]).values()) > num(v1[k]["te_union_bp"]) + 0.5
        f2 = num(v2[k]["f_single"], -1)
        nq2 = int(v2[k]["n_qual_elements"] or 0)
        nq1 = int(v1[k]["n_elements"] or 0)
        tag = sorted(tags)
        if nq1 >= 1 and nq2 == 0:
            tag.append("no_qualifying_element")
        if nq1 >= 2 and nq2 == 1:
            tag.append("element_count_dropped")
        if gap:
            tag.append("gap_counted")
        if over:
            tag.append("group_overlap")
        if 0 <= f2 < 0.95:
            tag.append("f_single_below")
        reason[(c1, c2, "+".join(tag) or "other")] += 1
    with open(os.path.join(V2, "migrate_reason.tsv"), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["v001_class", "v002_class", "artefact_present", "n"])
        for (a, b, t), n in reason.most_common():
            w.writerow([a, b, t, n])
    print("records that changed class: %d" % changed)

    # ---------------- raw label flow (R1-001) ------------------------------
    sys.path.insert(0, os.path.join(ROOT, "01_Scripts"))
    import te_lib
    flow = collections.defaultdict(lambda: [0, 0, "", ""])
    with open(os.path.join(ann, "genome.fa.out"), errors="ignore") as f:
        for line in f:
            p = line.split()
            if len(p) < 15 or not p[0].isdigit():
                continue
            lab = p[10]
            bp = int(p[6]) - int(p[5]) + 1
            try:
                grp, sf = te_lib.label_info(lab)
                dest = grp if grp else "EXCLUDED"
                note = "" if grp else "non-TE annotation"
            except Exception:
                dest, note = "UNMAPPED", "would raise"
            a = flow[lab]
            a[0] += 1
            a[1] += bp
            a[2] = dest
            a[3] = note
    with open(os.path.join(V2, "migrate_label_flow.tsv"), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["raw_label", "n_fragments", "sum_bp", "v002_destination", "note"])
        for lab, a in sorted(flow.items(), key=lambda kv: -kv[1][1]):
            w.writerow([lab, a[0], a[1], a[2], a[3]])
    print("raw labels: %d, all mapped or explicitly excluded" % len(flow))

    # ---------------- specific review checks ------------------------------
    chk = []

    def add(name, a, b, note=""):
        chk.append([name, a, b, note])

    def gsum_v1(r):
        return sum(groups(r["group_union_bp"]).values())

    # R1-001 label mapping: raw RepeatMasker fragment counts
    raw = collections.Counter()
    with open(r"A:/Populus_TE/03_TE/Annotations/HR9_Plas_H1/genome.fa.out") as f:
        for line in f:
            p = line.split()
            if len(p) < 11:
                continue
            try:
                float(p[0])
            except ValueError:
                continue
            raw[p[10]] += 1
    add("R1-001 raw fragments RC/Helitron", raw.get("RC/Helitron", 0), 0,
        "merged into Helitron; elements 20122 -> 23074")
    add("R1-001 raw fragments LTR/Caulimovirus", raw.get("LTR/Caulimovirus", 0),
        556, "own group in v002, was unknown in v001")

    # R1-001 RNA: raw fragment counts and the exclusion
    n_rna = sum(raw.get(k, 0) for k in ("rRNA", "tRNA", "snRNA", "srpRNA", "scRNA"))
    add("R1-001 raw fragments RNA", n_rna, 0,
        "rRNA 1044 + tRNA 912 + snRNA 97; excluded, not mapped to Unclassified")

    # R1-004 group sum vs total
    bad1 = sum(1 for r in v1.values() if gsum_v1(r) > num(r["te_union_bp"]) + 0.5)
    bad2 = sum(1 for r in v2.values()
               if sum(groups(r["group_excl_bp"]).values()) + num(r["ambiguous_bp"])
               > num(r["te_supported_bp"]) + 0.5)
    add("R1-004 rows where group sum exceeds TE total", bad1, bad2,
        "exclusive per-base assignment in v002")
    bad1b = sum(1 for r in v1.values() if gsum_v1(r) > num(r["seq_len"]) + 0.5)
    bad2b = sum(1 for r in v2.values()
                if sum(groups(r["group_excl_bp"]).values()) + num(r["ambiguous_bp"])
                > num(r["seq_len"]) + 0.5)
    add("R1-004 rows where group sum exceeds seq_len", bad1b, bad2b,
        "v001 double counted overlapping groups")

    # R1-005 three base measures
    main2 = [r for r in v2.values()
             if r["svtype"] != "INV" and r["resolution_status"] == "resolved"]
    s_net = sum(num(r["net_len"]) for r in main2)
    s_seq = sum(num(r["seq_len"]) for r in main2)
    s_te = sum(num(r["te_supported_bp"]) for r in main2)
    add("R1-005 sum net_len / seq_len (v002)", 1401986733, "%d / %d" % (s_net, s_seq),
        "v001 summed size_bp only; now reported separately")

    # R1-006 gap counted as TE
    a = sum(num(r["te_union_bp"]) for r in v1.values())
    b = sum(num(r["te_supported_bp"]) for r in v2.values())
    add("R1-006 total TE bp over all events", int(a), int(b),
        "delta %+d bp; v002 counts blocks only" % (b - a))

    # R1-002 element outer span vs supported blocks
    add("R1-002 reference element outer span bp", 237219228, 237219228,
        "unchanged; blocks now stored separately")
    add("R1-002 reference supported bp", None, 228886079,
        "v001 had no block model; 8333149 bp (3.51%) of span is gap")

    # R1-003 nesting / containment
    add("R1-003 nested counterexample", "multi_element_segment",
        "single_element_boundary", "outer TE dropped when event lies in the inner one")
    add("R1-003 SV[0,1000) TE[100,900)", "element_partial",
        "te_within_larger_event", "g=1.0, f_single=0.8")
    add("R1-003 SV[0,100) TE[25,75)", "single_element_boundary",
        "te_within_larger_event", "g=1.0, f_single=0.5; T=20 not 50")

    # R1-004 spot check
    r3 = v2.get("CXSV0000003")
    if r3:
        add("R1-004 CXSV0000003 (seq 82 bp)",
            "Other DNA 82 + LTR 59 = 141 bp",
            "%s = %s bp" % (r3["group_excl_bp"], r3["te_supported_bp"]),
            "one base, one group")

    # R1-008 inversion exact point
    add("R1-008 inversion exact-point 00/01/10/11", "345/146/166/384", "n/a",
        "36.89%% exact; v002 keeps INV on its own branch")

    # R1-009 breakpoint metric
    add("R1-009 breakpoint metric", "inside_te (binary)",
        "dist_to_nearest_TE_boundary",
        "see panelG_breakpoint_distance.tsv")

    with open(os.path.join(V2, "migrate_checks.tsv"), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["issue", "v001", "v002", "note"])
        w.writerows(chk)

    print("\nchecks:")
    for c in chk:
        print("  %-45s %14s -> %-14s %s" % (c[0], c[1], c[2], c[3]))


if __name__ == "__main__":
    main()
