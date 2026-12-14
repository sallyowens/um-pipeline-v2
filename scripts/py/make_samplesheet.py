#!/usr/bin/env python3
"""Build the sample sheet from a list of BAM file names (T_<id>*.bam / B_<id>*.bam).

    ls /Volumes/Expansion/WGS/bam/*.bam > bams.txt          # on the Mac
    python3 make_samplesheet.py bams.txt --batch-size 4 --exclude T_<id> > config/samples_wgs.tsv
    # after somalier shows tumour/blood mismatches:
    python3 make_samplesheet.py bams.txt --exclude T_<id> --unpair <id1> <id2> ...

Pairs are grouped into batches of --batch-size pairs (each batch must fit the
storage quota). Tumour-only and normal-only samples are spread over the batches.
Check the output by eye before running anything.
"""
import argparse, os, re, sys

ap = argparse.ArgumentParser()
ap.add_argument("bam_list")
ap.add_argument("--batch-size", type=int, default=4, help="patients per batch")
ap.add_argument("--exclude", nargs="*", default=[], help="sample names to drop, e.g. T_<id>")
ap.add_argument("--last", nargs="*", default=[],
                help="patient IDs to put in the final batch(es), e.g. pairs still under investigation")
ap.add_argument("--unpair", nargs="*", default=[],
                help="patient IDs whose blood does NOT match the tumour (somalier): tumour -> tumour_only, "
                     "blood -> separate normal_only row '<id>_blood' (still used for the PoN)")
a = ap.parse_args()

pat = re.compile(r"^([TB])_(.+?)(\.final)?\.bam$")
samples = {}
for line in open(a.bam_list):
    name = os.path.basename(line.strip())
    if not name.endswith(".bam"):
        continue
    m = pat.match(name)
    if not m:
        sys.exit(f"cannot parse {name}: expected T_<id>.bam or B_<id>.bam")
    kind, pid = m.group(1), m.group(2)
    if f"{kind}_{pid}" in a.exclude:
        print(f"# excluded {kind}_{pid}", file=sys.stderr)
        continue
    samples.setdefault(pid, {})[kind] = name

rows = []
for pid in a.unpair:
    if pid in samples and "B" in samples[pid]:
        samples[pid + "_blood"] = {"B": samples[pid].pop("B")}
        print(f"# unpaired {pid}: tumour_only + {pid}_blood normal_only", file=sys.stderr)
for pid in sorted(samples):
    s = samples[pid]
    t, n = s.get("T", "-"), s.get("B", "-")
    mode = "paired" if t != "-" and n != "-" else ("tumour_only" if t != "-" else "normal_only")
    rows.append([pid, t, n, mode])

late = set(a.last) | {p + "_blood" for p in a.last}
first = [r for r in rows if r[0] not in late]
ordered = ([r for r in first if r[3] == "paired"] + [r for r in first if r[3] != "paired"]
           + [r for r in rows if r[0] in late])
print("#patient\ttumour_bam\tnormal_bam\tmode\tbatch")
for i, r in enumerate(ordered):
    print("\t".join(r + [f"b{i // a.batch_size + 1:02d}"]))

counts = {m: sum(r[3] == m for r in rows) for m in ("paired", "tumour_only", "normal_only")}
print(f"# {counts} -> {-(-len(rows) // a.batch_size)} batches", file=sys.stderr)
