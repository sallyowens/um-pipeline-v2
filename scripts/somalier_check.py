#!/usr/bin/env python3
"""Sample-identity check from `somalier relate` output.

Flags:
  OWN_PAIR_LOW   tumour and its own normal look unrelated  -> swap / mislabel
  OTHER_PAIR_HIGH two different patient IDs look like the same person -> duplicate patient
                  (e.g. primary + recurrence under different IDs) or contamination
Tumour-vs-normal relatedness is lower than normal-vs-normal because of LOH (monosomy 3!),
so the threshold is deliberately moderate (0.6). Look at anything flagged in IGV / clinically.

  python3 somalier_check.py --pairs relate.pairs.tsv --samples relate.samples.tsv \
          --sm-dir $OUT/sm --out $OUT/somalier/identity_check.tsv
"""
import argparse, csv, glob, os, re

ap = argparse.ArgumentParser()
ap.add_argument("--pairs", required=True)
ap.add_argument("--samples", required=True)
ap.add_argument("--sm-dir", required=True)
ap.add_argument("--min-same", type=float, default=0.6)
ap.add_argument("--out", required=True)
a = ap.parse_args()

sm2name = {open(f).read().strip(): os.path.basename(f)[:-4] for f in glob.glob(os.path.join(a.sm_dir, "*.txt"))}
pid = lambda n: re.sub(r"\.final$", "", n[2:]) if re.match(r"^[TB]_", n) else n

out = []
with open(a.pairs) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        sa, sb = r["#sample_a"], r["sample_b"]
        na, nb = sm2name.get(sa, sa), sm2name.get(sb, sb)
        rel = float(r["relatedness"])
        same = pid(na) == pid(nb)
        if same and rel < a.min_same:
            out.append([na, nb, f"{rel:.2f}", r.get("ibs0", ""), "OWN_PAIR_LOW"])
        elif not same and rel >= a.min_same:
            out.append([na, nb, f"{rel:.2f}", r.get("ibs0", ""), "OTHER_PAIR_HIGH"])

sex = []
with open(a.samples) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        try:
            y = float(r["Y_depth_mean"]) / max(float(r["gt_depth_mean"]), 1e-9)
            x = float(r["X_depth_mean"]) / max(float(r["gt_depth_mean"]), 1e-9)
        except (KeyError, ValueError):
            continue
        sex.append([sm2name.get(r["sample_id"], r["sample_id"]), f"{x:.2f}", f"{y:.2f}",
                    "male" if y > 0.2 else "female_or_Y_loss"])

with open(a.out, "w") as fh:
    fh.write("sample_a\tsample_b\trelatedness\tibs0\tflag\n")
    for r in out:
        fh.write("\t".join(r) + "\n")
with open(a.out.replace(".tsv", "_sex.tsv"), "w") as fh:
    fh.write("sample\tX_ratio\tY_ratio\tinferred\n")
    for r in sex:
        fh.write("\t".join(r) + "\n")
print(f"{len(out)} flagged pairs -> {a.out}")
print("Note: tumours can lose chrY - compare each tumour with its NORMAL's inferred sex and with clinical sex.")
for r in out:
    print("  ", *r)
