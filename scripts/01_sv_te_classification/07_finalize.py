#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Per-window composition and acceptance checks (FIG3-001 v002, R1-009).

R1-009: the A-panel window denominator included inversions while the five-class
columns did not, and the 15 unresolved records were dropped without a column, so
the stack could not close against its own denominator.  Here every window
reports the five classes, an explicit inversion count and an explicit unresolved
count, and the identity

    n_records = sum(five classes) + n_inversion + n_unresolved

is checked for every window and for the whole table.

Window assignment uses the 0-based half-open event start (`start0`), not the
1-based POS, so a record whose start is exactly 1,000,000 falls in window 1.

Writes 02_Source_Data_v002/panelA_windows.tsv
       04_Report/validation_report_v002.md
"""
import collections
import csv
import os

ROOT = r"A:/Populus_TE/09_Analysis_Results/TE_SV_DS"
SD = os.path.join(ROOT, "02_Source_Data_v002")
REP = os.path.join(ROOT, "04_Report")
CHRS = r"A:/Populus_TE/07_Panagram/k21/anchor/Plas_hap1/chrs.tsv"
CLASSES = ["single_element_boundary", "element_partial", "multi_element_segment",
           "te_within_larger_event", "no_te_detected"]
WIN = 1_000_000


def main():
    rows = list(csv.DictReader(open(os.path.join(SD, "event_te_strict.tsv")),
                               delimiter="\t"))
    os.makedirs(REP, exist_ok=True)

    chrs = []
    with open(CHRS) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            chrs.append((r["name"].replace("Plas#1#", "PlasH1."), int(r["size"]) + 20))
    chrs.sort()

    # window from the 0-based event start, identical for every SV type
    win = collections.defaultdict(lambda: collections.Counter())
    for r in rows:
        c = win[(r["chrom"], int(r["pos"]) // WIN)]
        c["n_records"] += 1
        if r["resolution_status"] != "resolved":
            c["n_unresolved"] += 1
        elif r["svtype"] == "INV":
            c["n_inversion"] += 1
        else:
            c[r["structure_class"]] += 1

    bad = 0
    with open(os.path.join(SD, "panelA_windows.tsv"), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["chrom", "win", "start0", "end0", "n_records",
                    "n_unresolved", "n_inversion"] + CLASSES
                   + ["n_te_involved", "frac_te_involved", "identity_ok"])
        for chrom, L in chrs:
            for i in range((L + WIN - 1) // WIN):
                c = win.get((chrom, i), collections.Counter())
                n = c["n_records"]
                five = sum(c[k] for k in CLASSES)
                ok = (five + c["n_inversion"] + c["n_unresolved"]) == n
                if not ok:
                    bad += 1
                te = five - c["no_te_detected"]
                w.writerow([chrom, i, i * WIN, min((i + 1) * WIN, L), n,
                            c["n_unresolved"], c["n_inversion"]]
                           + [c[k] for k in CLASSES]
                           + [te, "%.4f" % (te / five) if five else "", int(ok)])
    print("panelA_windows.tsv: %d occupied windows, identity failures: %d"
          % (len(win), bad))

    # ---------------- acceptance checks ----------------
    n_all = len(rows)
    inv = [r for r in rows if r["svtype"] == "INV"]
    unres = [r for r in rows if r["resolution_status"] != "resolved"]
    main_rows = [r for r in rows
                 if r["svtype"] != "INV" and r["resolution_status"] == "resolved"]
    cls = collections.Counter(r["structure_class"] for r in main_rows)

    def gsum(r):
        return sum(int(p.rsplit(":", 1)[1])
                   for p in (r["group_excl_bp"] or "").split(";") if ":" in p)

    gsum_ok = all(gsum(r) + int(r["ambiguous_bp"] or 0) == int(r["te_supported_bp"] or 0)
                  for r in main_rows)
    len_ok = all(int(r["te_supported_bp"] or 0) <= int(r["seq_len"] or 0)
                 for r in main_rows)
    frac_ok = all(0 <= float(r["te_frac"] or 0) <= 1 for r in main_rows)

    chk = [
        ["五类之和 + 倒位 + 未解析 = 总记录",
         sum(cls.values()) + len(inv) + len(unres) == n_all,
         "%d + %d + %d = %d" % (sum(cls.values()), len(inv), len(unres), n_all)],
        ["每行 各组互斥覆盖 + ambiguous = TE 支持碱基", gsum_ok,
         "0 例外" if gsum_ok else "存在例外"],
        ["TE 支持碱基 <= 差异序列长度", len_ok, "0 例外" if len_ok else "存在例外"],
        ["te_frac 在 [0,1]", frac_ok, "0 例外" if frac_ok else "存在例外"],
        ["未解析均有原因字段",
         all(r["unresolved_reason"] for r in unres),
         ", ".join(sorted({r["unresolved_reason"] for r in unres}))],
        ["每个窗口恒等式成立", bad == 0, "%d 个有记录窗口" % len(win)],
    ]

    # INS sequence spot check, if it has been run
    isc = os.path.join(SD, "ins_sequence_check.tsv")
    if os.path.exists(isc):
        chk_rows = list(csv.DictReader(open(isc), delimiter="\t"))
        ok = sum(1 for r in chk_rows if r["verdict"] in ("forward", "revcomp"))
        chk.append(["INS 查询区间与 VCF ALT 逐碱基一致", ok == len(chk_rows),
                    "%d / %d 抽样记录" % (ok, len(chk_rows))])

    with open(os.path.join(REP, "validation_report_v002.md"), "w",
              encoding="utf-8") as f:
        f.write("# FIG3-001 v002 验收检查\n\n")
        f.write("数据：`02_Source_Data_v002/event_te_strict.tsv`（%d 行）。\n\n" % n_all)
        f.write("| 检查 | 结果 | 证据 |\n|---|---|---|\n")
        for name, ok, ev in chk:
            f.write("| %s | %s | %s |\n" % (name, "PASS" if ok else "FAIL", ev))

    print("\nacceptance:")
    for name, ok, ev in chk:
        print("  %-42s %s  %s" % (name, "PASS" if ok else "FAIL", ev))


if __name__ == "__main__":
    main()
