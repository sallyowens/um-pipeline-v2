#!/usr/bin/env python3
"""Combine per-tumour MAFs into one cohort MAF with extra columns:
   mode (paired / tumour_only), VAF, callers (both = Mutect2 + Strelka2, mutect2_only,
   or mutect2 when Strelka2 wasn't run, e.g. tumour-only), adjacent_flag (another variant <=5 bp away in the
   same tumour -> probably one complex event split in two, e.g. a GNA11 or BAP1 indel split into two records;
   check in IGV and merge by hand).

   python3 combine_maf.py --samples config/samples_wgs.tsv --maf-dir $OUT/maf --out $OUT/cohort.maf
"""
import argparse, csv, glob, os, sys

ap = argparse.ArgumentParser()
ap.add_argument("--samples", required=True)
ap.add_argument("--maf-dir", required=True)
ap.add_argument("--out", required=True)
a = ap.parse_args()

mode = {}
for r in csv.reader(open(a.samples), delimiter="\t"):
    if r and not r[0].startswith("#"):
        mode[r[0]] = r[3]

rows, header = [], None
for f in sorted(glob.glob(os.path.join(a.maf_dir, "*.maf"))):
    pid = os.path.basename(f)[:-4]
    with open(f) as fh:
        lines = [l for l in fh if not l.startswith("#")]
    rd = csv.DictReader(lines, delimiter="\t")
    header = header or rd.fieldnames
    for r in rd:
        r["patient"] = pid
        has_tag = "CALLERS" in rd.fieldnames
        r["callers"] = ("both" if r.get("CALLERS") == "both" else "mutect2_only") if has_tag else "mutect2"
        r["mode"] = mode.get(pid, "unknown")
        try:
            r["VAF"] = f"{int(r['t_alt_count']) / int(r['t_depth']):.3f}"
        except (ValueError, ZeroDivisionError, KeyError):
            r["VAF"] = "NA"
        rows.append(r)
if not rows:
    sys.exit("no MAF rows found")

rows.sort(key=lambda r: (r["patient"], r["Chromosome"], int(r["Start_Position"])))
for i, r in enumerate(rows):
    r["adjacent_flag"] = ""
    for j in (i - 1, i + 1):
        if 0 <= j < len(rows):
            q = rows[j]
            if q["patient"] == r["patient"] and q["Chromosome"] == r["Chromosome"] \
               and abs(int(q["Start_Position"]) - int(r["Start_Position"])) <= 5:
                r["adjacent_flag"] = "check_IGV_complex_event"

cols = [c for c in header if c != "CALLERS"] + ["patient", "mode", "VAF", "callers", "adjacent_flag"]
with open(a.out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
    w.writeheader(); w.writerows(rows)
print(f"{len(rows)} variants from {len({r['patient'] for r in rows})} tumours -> {a.out}; "
      f"{sum(1 for r in rows if r['adjacent_flag'])} flagged adjacent", file=sys.stderr)
