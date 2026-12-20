#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Panel source tables for FIG3-001 v002 (review R1-004, R1-005, R1-009).

Three base measures are kept apart:
  net_len         net allele-length change (SVLEN)
  seq_len         the analysed sequence interval
  te_supported_bp TE bases actually supported inside the event

Group composition uses the exclusive per-base assignment, so the group shares
sum to te_supported_bp (plus an explicit ambiguous part).
"""
import collections
import csv
import json
import os

ROOT = r"A:/Populus_TE/09_Analysis_Results/TE_SV_DS"
SD = os.path.join(ROOT, "02_Source_Data_v002")
FIG2 = r"A:/Populus_TE/09_Analysis_Results/SV_DS/02_Source_Data/fig2_26/summary.json"

CLASSES = ["single_element_boundary", "element_partial", "multi_element_segment",
           "te_within_larger_event", "no_te_detected"]
GROUPS = ["LTR", "LINE", "SINE", "Helitron", "Other DNA transposon",
          "Unclassified TE", "Caulimovirus"]
SAMPLES = ["Pade", "Palb", "Pdav", "Pdel", "Peup", "PeupH2", "Pili", "Pkor",
           "Plas", "PlasH2", "PnigH1", "PnigH2", "Ppru", "Ppse", "Ppyr", "Pqio",
           "Prot", "Psim", "Psze", "Ptre", "Ptri", "PtriH1", "PtriH2", "Pwua",
           "Pyun", "PeupH1"]


def load(rule="strict"):
    return list(csv.DictReader(open(os.path.join(SD, "event_te_%s.tsv" % rule)),
                               delimiter="\t"))


def out(name, rule):
    """Main rule writes the plain name; the sensitivity rule gets a suffix."""
    if rule == "strict":
        return os.path.join(SD, name)
    base, ext = os.path.splitext(name)
    return os.path.join(SD, "%s_%s%s" % (base, rule, ext))


def group_bp(row):
    out = {}
    for part in (row["group_excl_bp"] or "").split(";"):
        if part:
            g, bp = part.rsplit(":", 1)
            out[g] = int(bp)
    return out


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--rule", choices=["strict", "loose"], default="strict")
    args = ap.parse_args()
    rows = load(args.rule)
    carr = {}
    with open(r"A:/Populus_TE/09_Analysis_Results/TE_SV_DS/02_Source_Data/record_carriers.tsv") as f:
        for line in f:
            a, b = line.rstrip("\n").split("\t")
            carr[a] = b

    n_all = len(rows)
    inv = [r for r in rows if r["svtype"] == "INV"]
    main = [r for r in rows if r["svtype"] != "INV"]
    res = [r for r in main if r["resolution_status"] == "resolved"]
    unres = [r for r in main if r["resolution_status"] != "resolved"]
    te_hit = [r for r in res if int(r["te_supported_bp"] or 0) > 0]

    # ---------------- B: layers ----------------
    rec_total = json.load(open(FIG2))["filter_log"]["records"]
    layers = [
        ["all VCF records", rec_total, "", ""],
        ["four types, carried, length filter", n_all, rec_total - n_all, "Fig.2 filter"],
        ["non-inversion", len(main), len(inv), "INV has no differential sequence"],
        ["resolved", len(res), len(unres), "coordinate + annotation + element identity"],
        ["TE supported > 0", len(te_hit), len(res) - len(te_hit),
         "at least 1 bp of supporting TE blocks inside the event"],
    ]
    with open(out("panelB_layers.tsv", args.rule), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["layer", "n_records", "n_dropped", "note"])
        w.writerows(layers)

    # ---------------- C: five classes ----------------
    sum_seq = sum(int(r["seq_len"]) for r in res)
    sum_te = sum(int(r["te_supported_bp"]) for r in res)
    sum_net = sum(int(r["net_len"]) for r in res)
    comp = []
    for c in CLASSES:
        sub = [r for r in res if r["structure_class"] == c]
        seq = sum(int(r["seq_len"]) for r in sub)
        te = sum(int(r["te_supported_bp"]) for r in sub)
        comp.append([c, len(sub), round(100 * len(sub) / len(res), 2),
                     seq, round(100 * seq / sum_seq, 2),
                     te, round(100 * te / sum_te, 2) if sum_te else ""])
    with open(out("panelC_classes.tsv", args.rule), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["structure_class", "n_records", "pct_records",
                    "sum_seq_bp", "pct_seq_bp", "sum_te_bp", "pct_te_bp"])
        w.writerows(comp)

    # ---------------- C: by type ----------------
    bt = []
    for t in ("DEL", "INS", "CXSV"):
        sub = [r for r in res if r["svtype"] == t]
        row = [t, len(sub), sum(int(r["seq_len"]) for r in sub)]
        for c in CLASSES:
            k = sum(1 for r in sub if r["structure_class"] == c)
            row += [k, round(100 * k / len(sub), 2)]
        bt.append(row)
    with open(out("panelC_by_type.tsv", args.rule), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        hdr = ["svtype", "n", "sum_seq_bp"]
        for c in CLASSES:
            hdr += ["n_" + c, "pct_" + c]
        w.writerow(hdr)
        w.writerows(bt)

    # ---------------- D: group x class (exclusive bp) ----------------
    d = []
    for g in GROUPS:
        sub = [r for r in res if group_bp(r).get(g, 0) > 0]
        row = [g, len(sub), sum(group_bp(r).get(g, 0) for r in sub)]
        for c in CLASSES:
            row.append(sum(1 for r in sub if r["structure_class"] == c))
        d.append(row)
    with open(out("panelD_group_class.tsv", args.rule), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["group", "n_records", "excl_bp"] + CLASSES)
        w.writerows(d)

    # ---------------- E: per assembly ----------------
    e = []
    for i, s in enumerate(SAMPLES):
        sub = [r for r in res if carr.get(r["record_id"], "." * 26)[i] == "1"]
        row = [s, len(sub)]
        for c in CLASSES:
            row.append(sum(1 for r in sub if r["structure_class"] == c))
        e.append(row)
    with open(out("panelE_material_class.tsv", args.rule), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["sample", "n_records"] + CLASSES)
        w.writerows(e)

    # ---------------- F: inversion ----------------
    inv_rows = [["n_inversions", "", len(inv), 100.0]]
    sb = collections.Counter()
    for r in inv:
        s = int(r["net_len"])
        b = "<10 kb" if s < 10000 else ("10-100 kb" if s < 100000 else
                                        ("100 kb-1 Mb" if s < 1000000 else ">=1 Mb"))
        sb[b] += 1
    for k in ["<10 kb", "10-100 kb", "100 kb-1 Mb", ">=1 Mb"]:
        if sb[k]:
            inv_rows.append(["size_class", k, sb[k], round(100 * sb[k] / len(inv), 2)])
    with open(out("panelF_inv_summary.tsv", args.rule), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["category", "value", "n", "pct"])
        w.writerows(inv_rows)

    # ---------------- ambiguous accounting ----------------
    amb = sum(int(r["ambiguous_bp"] or 0) for r in res)
    gsum_bad = sum(1 for r in res
                   if sum(group_bp(r).values()) + int(r["ambiguous_bp"] or 0)
                   != int(r["te_supported_bp"] or 0))

    summary = {
        "rule": args.rule + (" (main)" if args.rule == "strict" else " (sensitivity)"),
        "n_records": n_all, "n_non_inv": len(main),
        "n_resolved": len(res), "n_unresolved": len(unres),
        "n_te_supported": len(te_hit),
        "sum_net_len": sum_net, "sum_seq_len": sum_seq, "sum_te_bp": sum_te,
        "ambiguous_bp": amb,
        "rows_with_group_sum_mismatch": gsum_bad,
        "classes": {c: sum(1 for r in res if r["structure_class"] == c)
                    for c in CLASSES},
    }
    json.dump(summary, open(out("summary.json", args.rule), "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)

    print(json.dumps(summary, ensure_ascii=False, indent=1))
    print("\n%-26s %9s %8s %14s %8s" % ("class", "records", "pct", "sum_seq_bp", "pct_seq"))
    for r in comp:
        print("%-26s %9d %7.2f%% %14d %7.2f%%" % (r[0], r[1], r[2], r[3], r[4]))


if __name__ == "__main__":
    main()
