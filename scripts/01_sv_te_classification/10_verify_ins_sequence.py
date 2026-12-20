#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""INS sequence spot check (FIG3-001 R1-008).

R1-008: `resolved` only checked a length identity; the query-side sequence was
never compared with the VCF ALT, and element identity was never verified
independently.  This script does the sampled check the review asks for.

For every sampled INS record
  * pull REF and ALT from the SV VCF,
  * read the query assembly interval [query_start0, query_end0) from the FASTA
    using the .fai index,
  * compare it with ALT minus the REF allele (forward and reverse complement),
  * check the anchor base immediately left of the interval against REF.

Strata: REF=1 vs REF>1, and forward vs reverse-complement match.

Writes 02_Source_Data_v002/ins_sequence_check.tsv (per record)
       02_Source_Data_v002/ins_sequence_check_summary.tsv
"""
import argparse
import collections
import csv
import json
import os
import random
import re

ROOT = r"A:/Populus_TE/09_Analysis_Results/TE_SV_DS"
SD = os.path.join(ROOT, "02_Source_Data_v002")
VCF = r"A:/Populus_TE/04_SV/PlasH1/out/08_vcf/All.SV.vg.vcf"
SAMPLES = r"A:/Populus_TE/07_Panagram/Inputs/samples.tsv"
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def rc(s):
    return s.translate(COMP)[::-1].upper()


def sample_key(name):
    """samples.tsv uses Peup_hap1, the VCF uses PeupH1."""
    if "_hap" in name:
        a, b = name.split("_hap")
        return a + "H" + b
    return name


FAI_CACHE = os.path.join(ROOT, "02_Source_Data_v002", "fai")


def fai_for(fasta):
    """Use the shipped .fai, or build one into the analysis cache directory."""
    if os.path.exists(fasta + ".fai"):
        return fasta + ".fai"
    os.makedirs(FAI_CACHE, exist_ok=True)
    dst = os.path.join(FAI_CACHE, os.path.basename(fasta) + ".fai")
    if os.path.exists(dst):
        return dst
    print("  building .fai for %s" % os.path.basename(fasta))
    with open(fasta, "rb") as f, open(dst, "w") as w:
        name = None
        length = 0
        offset = 0
        lb = lw = 0
        while True:
            pos = f.tell()
            line = f.readline()
            if not line:
                if name:
                    w.write("%s\t%d\t%d\t%d\t%d\n" % (name, length, offset, lb, lw))
                break
            if line[0] == 62:      # '>'
                if name:
                    w.write("%s\t%d\t%d\t%d\t%d\n" % (name, length, offset, lb, lw))
                name = line[1:].split()[0].decode()
                length = 0
                offset = f.tell()
                lb = lw = 0
            else:
                n = len(line.rstrip(b"\r\n"))
                if lb == 0:
                    lb = n
                    lw = len(line)
                length += n
    return dst


class Fasta:
    def __init__(self, path):
        self.f = open(path, "rb")
        self.idx = {}
        for line in open(fai_for(path)):
            p = line.split("\t")
            self.idx[p[0]] = (int(p[1]), int(p[2]), int(p[3]), int(p[4]))
        # assemblies name chromosomes differently (Plas#1#Chr01 / Pade-Chr01),
        # while record IDs only carry ChrNN
        self.by_chr = {}
        for k in self.idx:
            m = re.search(r"Chr(\d+)$", k)
            if m:
                self.by_chr["Chr" + m.group(1)] = k

    def get(self, chrom, s, e):
        if chrom not in self.idx:
            chrom = self.by_chr.get(chrom)
            if chrom is None:
                return None
        ln, off, lb, lw = self.idx[chrom]
        s = max(0, s)
        e = min(ln, e)
        if e <= s:
            return ""
        b0 = off + (s // lb) * lw + (s % lb)
        need = e - s
        self.f.seek(b0)
        chunk = self.f.read(need + need // lb * 2 + lw + 16)
        seq = chunk.replace(b"\n", b"").replace(b"\r", b"")
        return seq[:need].decode("ascii", "replace").upper()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--per-stratum", type=int, default=50)
    ap.add_argument("--seed", type=int, default=20261108)
    a = ap.parse_args()
    rng = random.Random(a.seed)

    fasta = {}
    for r in csv.DictReader(open(SAMPLES), delimiter="\t"):
        k = sample_key(r["name"])
        if os.path.exists(r["fasta"]):
            fasta[k] = r["fasta"]
    print("assemblies with FASTA: %d" % len(fasta))

    # ---- choose the sample ------------------------------------------------
    strata = collections.defaultdict(list)
    rows = []
    for r in csv.DictReader(open(os.path.join(SD, "event_te_strict.tsv")), delimiter="\t"):
        if r["svtype"] != "INS" or r["resolution_status"] != "resolved":
            continue
        rows.append(r)
        k = (r["query_assembly"],
             "ref_gt1" if "ref_replacement" in (r["notes"] or "") else "ref_eq1")
        strata[k].append(r)
    print("resolved INS records: %d, strata: %d" % (len(rows), len(strata)))

    target = {}
    for k, v in strata.items():
        take = min(a.per_stratum, len(v))
        for r in rng.sample(v, take):
            target[r["record_id"]] = r
    print("sampled: %d" % len(target))

    # ---- scan the VCF for REF/ALT ----------------------------------------
    want = set(target)
    alleles = {}
    n = 0
    with open(VCF, "rb") as f:
        for line in f:
            if line[0] == 35:      # '#'
                continue
            n += 1
            p = line.split(b"\t", 6)
            if len(p) < 5:
                continue
            rid = p[2].decode()
            if rid in want:
                alleles[rid] = (p[3].decode().upper(), p[4].decode().upper())
                if len(alleles) == len(want):
                    break
    print("VCF records scanned: %d, alleles captured: %d" % (n, len(alleles)))

    # ---- verify ------------------------------------------------------------
    out = []
    fh_cache = {}
    for rid, r in target.items():
        if rid not in alleles:
            out.append([rid, r["query_assembly"], "", "", "", "", "", "alt_missing"])
            continue
        ref, alt = alleles[rid]
        chrom = r["query_chrom"]
        s0, e0 = int(r["query_start0"]), int(r["query_end0"])
        fa = fasta.get(r["query_assembly"])
        if fa is None:
            out.append([rid, r["query_assembly"], chrom, s0, e0, len(alt) - len(ref),
                        "", "no_fasta"])
            continue
        fh = fh_cache.get(fa)
        if fh is None:
            fh = Fasta(fa)
            fh_cache[fa] = fh
        seq = fh.get(chrom, s0, e0)
        anchor = fh.get(chrom, s0 - 1, s0)
        # SVGAP writes ALT as one anchor base + the whole query segment, so the
        # query interval [start0, end0) corresponds to ALT[1:] whether or not
        # REF is longer than one base (REF>1 replaces a reference segment).
        expect = alt[1:]
        if seq is None:
            verdict = "chrom_missing"
        elif len(seq) != len(expect):
            verdict = "length_mismatch"
        elif seq == expect:
            verdict = "forward"
        elif seq == rc(expect):
            verdict = "revcomp"
        else:
            verdict = "mismatch"
        a_ok = "na"
        a_alt = "na"
        if anchor:
            if ref:
                a_ok = "yes" if anchor.upper() == ref[0].upper() else "no"
            if alt:
                a_alt = "yes" if anchor.upper() == alt[0].upper() else "no"
        out.append([rid, r["query_assembly"], chrom, s0, e0, len(expect), a_ok, verdict,
                    len(ref), a_alt])

    with open(os.path.join(SD, "ins_sequence_check.tsv"), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["record_id", "query_assembly", "query_chrom", "query_start0",
                    "query_end0", "expected_len", "anchor_matches_ref", "verdict",
                    "ref_allele_len", "anchor_matches_alt0"])
        w.writerows(out)

    # ---- summary -----------------------------------------------------------
    summ = collections.Counter()
    for o in out:
        summ[(o[1], "REF>1" if o[8] > 1 else "REF=1", o[7])] += 1
    with open(os.path.join(SD, "ins_sequence_check_summary.tsv"), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["query_assembly", "stratum", "verdict", "n"])
        for k, v in sorted(summ.items()):
            w.writerow([k[0], k[1], k[2], v])

    tot = collections.Counter(o[7] for o in out)
    print("\nverdicts: %s" % dict(tot))
    ok = tot["forward"] + tot["revcomp"]
    print("sequence verified: %d / %d (%.2f%%)" % (ok, len(out), 100 * ok / len(out)))
    anc = collections.Counter(o[6] for o in out if o[6] != "na")
    print("anchor base matches REF: %s" % dict(anc))


if __name__ == "__main__":
    main()
