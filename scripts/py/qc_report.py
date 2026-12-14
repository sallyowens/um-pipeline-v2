#!/usr/bin/env python3
"""QC table (same layout as the WGS slide) + usable-sample counts.

Works on the new pipeline output AND on your existing WES output:
  flagstat : *.flagstat.tsv (samtools -O tsv) or plain-text *.flagstat / *.flagstat.txt
  depth    : *.mosdepth.summary.txt (uses 'total_region' row if present, else 'total')
  breadth  : *.thresholds.bed.gz (optional)
  --depth-tsv : optional 2-column file (sample <tab> mean_depth) overriding mosdepth

  python3 qc_report.py --qc-dir $OUT/qc --mosdepth-dir $OUT/mosdepth --platform wgs --out $OUT/qc_report
  # existing WES on the DCU server, e.g.:
  python3 qc_report.py --qc-dir ~/wes/bam_qc/stats --mosdepth-dir ~/wes/coverage_qc/mosdepth_out \
          --platform wes --out ~/wes/qc_report

Sample type comes from the T_/B_ prefix; patient = name without prefix (and without '.final').
Thresholds: tumour >= 30x, normal >= 20x (deduplicated depth), mapped >= 95%.
Duplicate rate is reported and flagged (> 50%) but is NOT an exclusion criterion,
because mosdepth depth already excludes duplicates.
"""
import argparse, glob, gzip, os, re, statistics as st

ap = argparse.ArgumentParser()
ap.add_argument("--qc-dir", required=True)
ap.add_argument("--mosdepth-dir", required=True)
ap.add_argument("--platform", choices=["wgs", "wes"], required=True)
ap.add_argument("--depth-tsv")
ap.add_argument("--exclude", nargs="*", default=[])
ap.add_argument("--min-tumour", type=float, default=30)
ap.add_argument("--min-normal", type=float, default=20)
ap.add_argument("--min-mapped", type=float, default=95)
ap.add_argument("--warn-dup", type=float, default=50)
ap.add_argument("--out", required=True)
a = ap.parse_args()

def sname(path, suffixes):
    b = os.path.basename(path)
    for s in suffixes:
        if b.endswith(s):
            return b[: -len(s)]
    return b

data = {}
def rec(s):
    return data.setdefault(s, {})

# ---- flagstat ----
for f in glob.glob(os.path.join(a.qc_dir, "*flagstat*")):
    s = sname(f, [".flagstat.tsv", ".flagstat.txt", ".flagstat"])
    r = rec(s); txt = open(f).read()
    if f.endswith(".tsv"):
        d = {}
        for line in txt.splitlines():
            p = line.split("\t")
            if len(p) >= 3:
                d[p[2]] = p[0]
        num = lambda k: float(d[k].rstrip("%")) if k in d and d[k] not in ("N/A", "") else None
        r["mapped"] = num("mapped %")
        r["proper"] = num("properly paired %")
        prim, pdup = num("primary"), num("primary duplicates")
        tot, dup = num("total (QC-passed reads + QC-failed reads)"), num("duplicates")
        r["dup"] = 100 * pdup / prim if prim and pdup is not None else (100 * dup / tot if tot else None)
    else:
        g = lambda pat: re.search(pat, txt, re.M)
        m = g(r"^\d+ \+ \d+ mapped \(([\d.]+)%"); r["mapped"] = float(m.group(1)) if m else None
        m = g(r"^\d+ \+ \d+ properly paired \(([\d.]+)%"); r["proper"] = float(m.group(1)) if m else None
        tot = g(r"^(\d+) \+ \d+ in total"); dup = g(r"^(\d+) \+ \d+ duplicates")
        r["dup"] = 100 * int(dup.group(1)) / int(tot.group(1)) if tot and dup and int(tot.group(1)) else None

# ---- depth ----
for f in glob.glob(os.path.join(a.mosdepth_dir, "*.mosdepth.summary.txt")):
    s = sname(f, [".mosdepth.summary.txt"]); rows = {}
    for line in open(f):
        p = line.rstrip("\n").split("\t")
        if p[0] != "chrom":
            rows[p[0]] = float(p[3])
    rec(s)["depth"] = rows.get("total_region", rows.get("total"))
if a.depth_tsv:
    for line in open(a.depth_tsv):
        p = line.split()
        if len(p) >= 2:
            try:
                rec(p[0])["depth"] = float(p[1])
            except ValueError:
                pass

# ---- breadth ----
for f in glob.glob(os.path.join(a.mosdepth_dir, "*.thresholds.bed.gz")):
    s = sname(f, [".thresholds.bed.gz"]); L = c1 = c30 = 0
    with gzip.open(f, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.split("\t"); n = int(p[2]) - int(p[1])
            L += n; c1 += int(p[4]); c30 += int(p[7])
    if L:
        rec(s)["breadth1"] = 100 * c1 / L; rec(s)["breadth30"] = 100 * c30 / L

# ---- classify ----
samples = []
for s, r in sorted(data.items()):
    if not re.match(r"^[TB]_", s) or s in a.exclude:
        continue
    typ = "tumour" if s.startswith("T_") else "normal"
    pid = re.sub(r"\.final$", "", s[2:])
    min_d = a.min_tumour if typ == "tumour" else a.min_normal
    fails = []
    if r.get("depth") is None or r["depth"] < min_d:
        fails.append("lowdepth")
    if r.get("mapped") is not None and r["mapped"] < a.min_mapped:
        fails.append("lowmapping")
    warn = "highdup" if r.get("dup") is not None and r["dup"] > a.warn_dup else ""
    samples.append(dict(sample=s, type=typ, patient=pid, **r,
                        status="PASS" if not fails else ";".join(fails), dup_flag=warn))

def fmt(v, d=1):
    return "NA" if v is None else f"{v:.{d}f}"

with open(a.out + "_per_sample.tsv", "w") as fh:
    cols = ["sample", "type", "patient", "depth", "breadth1", "breadth30", "mapped", "proper", "dup", "status", "dup_flag"]
    fh.write("\t".join(cols) + "\n")
    for x in samples:
        fh.write("\t".join(fmt(x.get(c)) if isinstance(x.get(c), float) or x.get(c) is None else str(x[c]) for c in cols) + "\n")

def summ(group, key, mean_range=False, unit="%"):
    v = [x[key] for x in group if x.get(key) is not None]
    if not v:
        return "—"
    if mean_range:
        return f"{st.mean(v):.1f}{unit} ({min(v):.1f}–{max(v):.1f})"
    return f"{min(v):.1f}–{max(v):.1f}{unit}"

T = [x for x in samples if x["type"] == "tumour"]
N = [x for x in samples if x["type"] == "normal"]
cnt = lambda g, f: f"{sum(1 for x in g if f(x))}/{len(g)}"
depth_label = "Mean on-target depth (dedup)" if a.platform == "wes" else "Mean depth (dedup)"
table = [
    ("", f"Tumour (n={len(T)})", f"Normal (n={len(N)})"),
    (depth_label, summ(T, "depth", True, "×"), summ(N, "depth", True, "×")),
    ("Breadth ≥1×" + (" (target)" if a.platform == "wes" else ""), summ(T, "breadth1"), summ(N, "breadth1")),
    ("Breadth ≥30×" + (" (target)" if a.platform == "wes" else ""), summ(T, "breadth30"), summ(N, "breadth30")),
    ("Mapped reads", summ(T, "mapped"), summ(N, "mapped")),
    ("Properly paired", summ(T, "proper"), summ(N, "proper")),
    ("Duplicates", summ(T, "dup", True), summ(N, "dup", True)),
    (f"Mapping ≥{a.min_mapped:g}%", cnt(T, lambda x: x.get("mapped") is not None and x["mapped"] >= a.min_mapped),
                                    cnt(N, lambda x: x.get("mapped") is not None and x["mapped"] >= a.min_mapped)),
    (f"Depth ≥{a.min_tumour:g}× / ≥{a.min_normal:g}×", cnt(T, lambda x: "lowdepth" not in x["status"]),
                                                      cnt(N, lambda x: "lowdepth" not in x["status"])),
    (f"Duplicates >{a.warn_dup:g}% (flag only)", cnt(T, lambda x: x["dup_flag"]), cnt(N, lambda x: x["dup_flag"])),
]

# ---- usable patients ----
pts = {}
for x in samples:
    pts.setdefault(x["patient"], {})[x["type"]] = x["status"] == "PASS"
matched = sorted(p for p, d in pts.items() if d.get("tumour") and d.get("normal"))
t_only = sorted(p for p, d in pts.items() if d.get("tumour") and not d.get("normal"))
n_only = sorted(p for p, d in pts.items() if d.get("normal") and not d.get("tumour"))
t_no_bam = sorted(p for p in t_only if "normal" not in pts[p])
t_bad_n = sorted(p for p in t_only if "normal" in pts[p])

with open(a.out + "_summary.md", "w") as fh:
    fh.write(f"## {a.platform.upper()} QC summary\n\n")
    fh.write("| " + " | ".join(table[0]) + " |\n|---|---|---|\n")
    for r in table[1:]:
        fh.write("| " + " | ".join(r) + " |\n")
    fh.write(f"\nExcluded: {', '.join(x['sample'] + ' (' + x['status'] + ')' for x in samples if x['status'] != 'PASS') or 'none'}\n")
    fh.write(f"\n## Usable patients\n\n| Group | n | Use |\n|---|---|---|\n")
    fh.write(f"| Matched tumour + normal | {len(matched)} | everything |\n")
    fh.write(f"| Tumour only - no normal sequenced | {len(t_no_bam)} | CN (CNVkit/pooled ref), driver hotspots |\n")
    fh.write(f"| Tumour only - normal failed QC | {len(t_bad_n)} | as above |\n")
    fh.write(f"| Normal only (tumour failed / absent) | {len(n_only)} | panel of normals |\n")
    for name, lst in (("matched", matched), ("tumour_only_no_normal", t_no_bam),
                      ("tumour_only_normal_failed", t_bad_n), ("normal_only", n_only)):
        fh.write(f"\n{name}: {', '.join(lst)}\n")
print(open(a.out + "_summary.md").read())
