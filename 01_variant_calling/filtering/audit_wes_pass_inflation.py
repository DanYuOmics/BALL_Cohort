#!/usr/bin/env python3
"""
Inspect one *_wes.hg38_multianno.txt file to diagnose why GATK4 PASS
yields ~424k variants per sample (off-target / low-depth noise vs column shift).
Code annotations are written in English for reproducibility.
"""

import csv
import glob
import os
from collections import Counter

ANNOVAR_DIR = "/data/BALL_processed/somatic_annovar_output"
wes_files = sorted(glob.glob(os.path.join(ANNOVAR_DIR, "*_wes.hg38_multianno.txt")))
fpath = wes_files[0]
print(f"Inspecting: {os.path.basename(fpath)} (out of {len(wes_files)} WES files)")

func_counts = Counter()
dp_bins = Counter()
alt_bins = Counter()
flt_counts = Counter()
n_total = n_pass = 0
sample_rows = []

with open(fpath, "r", encoding="utf-8", errors="replace") as fh:
    reader = csv.reader(fh, delimiter="\t")
    hdr = next(reader)
    idx = {c: i for i, c in enumerate(hdr)}
    print("Otherinfo preview (first row values):")
    first_row = next(reader)
    for k in ["Otherinfo10", "Otherinfo11", "Otherinfo12", "Otherinfo13"]:
        if k in idx:
            print(f"  {k}: {first_row[idx[k]][:120]}")

    for row in [first_row] + list(reader):
        n_total += 1
        flt = row[idx["Otherinfo10"]]
        flt_counts[flt] += 1
        if flt != "PASS":
            continue
        n_pass += 1
        func_counts[row[idx["Func.refGene"]]] += 1
        kv = dict(zip(row[idx["Otherinfo12"]].split(":"), row[idx["Otherinfo13"]].split(":")))
        ad = kv.get("AD", "0,0").split(",")
        try:
            alt = int(ad[1]) if len(ad) > 1 else 0
            ref = int(ad[0])
        except ValueError:
            ref, alt = 0, 0
        dp = ref + alt
        if "DP" in kv and kv["DP"].isdigit():
            dp = max(dp, int(kv["DP"]))

        if dp < 10:
            dp_bins["<10"] += 1
        elif dp < 20:
            dp_bins["10-19"] += 1
        elif dp < 30:
            dp_bins["20-29"] += 1
        elif dp < 50:
            dp_bins["30-49"] += 1
        else:
            dp_bins[">=50"] += 1

        if alt < 5:
            alt_bins["<5"] += 1
        elif alt < 10:
            alt_bins["5-9"] += 1
        else:
            alt_bins[">=10"] += 1

        if len(sample_rows) < 5:
            sample_rows.append((row[idx["Chr"]], row[idx["Start"]], row[idx["Func.refGene"]], dp, alt, kv.get("AF", "")))

print(f"\nTotal rows: {n_total:,} | PASS rows: {n_pass:,}")
print("\nTop 8 FILTER values:")
for k, v in flt_counts.most_common(8):
    print(f"  {k:<30} : {v:,}")
print("\nFunc.refGene among PASS:")
for k, v in func_counts.most_common(10):
    print(f"  {k:<25} : {v:,} ({100*v/max(n_pass,1):.1f}%)")
print("\nDP distribution among PASS:")
for k in ["<10", "10-19", "20-29", "30-49", ">=50"]:
    print(f"  DP {k:<6} : {dp_bins[k]:,} ({100*dp_bins[k]/max(n_pass,1):.1f}%)")
print("\nAlt read distribution among PASS:")
for k in ["<5", "5-9", ">=10"]:
    print(f"  Alt {k:<5} : {alt_bins[k]:,} ({100*alt_bins[k]/max(n_pass,1):.1f}%)")
