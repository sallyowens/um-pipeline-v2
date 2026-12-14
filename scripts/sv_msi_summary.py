#!/usr/bin/env python3
"""Per-tumour structural-variant (Manta) and MSI (MSIsensor-pro) summary.

SVs: PASS somatic SVs (tumour-only: tumorSV) counted by type; SVs with a breakpoint inside a
     gene of interest are listed (BAP1, MBD4, PTEN, CDKN2A, ... + anything in --genes).
MSI: MSIsensor-pro % unstable sites. UM is very rarely MSI-high; a high score would point to
     MMR deficiency (check MMR gene mutations and indel signatures).

  python3 sv_msi_summary.py --samples config/samples_wgs.tsv --out-root $OUT \
          --gtf $RES/gencode.v46.basic.annotation.gtf.gz --out $OUT/sv_msi
"""
import argparse, csv, gzip, os, re

ap = argparse.ArgumentParser()
ap.add_argument("--samples", required=True); ap.add_argument("--out-root", required=True)
ap.add_argument("--gtf", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--genes", nargs="*", default=["BAP1", "MBD4", "PTEN", "CDKN2A", "SF3B1", "EIF1AX",
                                               "GNAQ", "GNA11", "PRAME", "MYC", "TP53", "PBRM1", "SETD2"])
a = ap.parse_args()

# gene coordinates for the genes of interest
gene_pos = {}
with gzip.open(a.gtf, "rt") as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        p = line.split("\t", 9)
        if p[2] != "gene":
            continue
        m = re.search(r'gene_name "([^"]+)"', p[8])
        if m and m.group(1) in a.genes:
            gene_pos[m.group(1)] = (p[0], int(p[3]), int(p[4]))

def hits(chrom, pos):
    return [g for g, (c, s, e) in gene_pos.items() if c == chrom and s <= pos <= e]

sv_rows, gene_rows, msi_rows = [], [], []
for r in csv.reader(open(a.samples), delimiter="\t"):
    if not r or r[0].startswith("#") or r[3] == "normal_only":
        continue
    pid, mode = r[0], r[3]
    vdir = os.path.join(a.out_root, "manta", pid, "results", "variants")
    vcf = os.path.join(vdir, "somaticSV.vcf.gz" if mode == "paired" else "tumorSV.vcf.gz")
    counts = {}
    if os.path.exists(vcf):
        seen_bnd = set()
        with gzip.open(vcf, "rt") as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                c = line.rstrip("\n").split("\t")
                if c[6] != "PASS":
                    continue
                info = dict(kv.split("=", 1) if "=" in kv else (kv, True) for kv in c[7].split(";"))
                t = info.get("SVTYPE", "NA")
                if t == "BND":                      # count each translocation once
                    mate = info.get("MATEID", "")
                    if c[2] in seen_bnd:
                        continue
                    seen_bnd.add(mate)
                counts[t] = counts.get(t, 0) + 1
                pos, end = int(c[1]), int(info.get("END", c[1]))
                g = sorted(set(hits(c[0], pos) + hits(c[0], end)))
                if g:
                    gene_rows.append([pid, mode, t, f"{c[0]}:{pos}", f"{info.get('END', '')}", ",".join(g), c[4][:60]])
        sv_rows.append([pid, mode] + [str(counts.get(k, 0)) for k in ("DEL", "DUP", "INV", "INS", "BND")] + [str(sum(counts.values()))])
    else:
        sv_rows.append([pid, mode] + ["NA"] * 6)

    mf = os.path.join(a.out_root, "msi", pid)
    if os.path.exists(mf):
        lines = [l.split() for l in open(mf) if l.strip()]
        if len(lines) >= 2:
            msi_rows.append([pid] + lines[1][:3] + ["check" if float(lines[1][2]) >= 3.5 else ""])

def write(name, header, rows):
    with open(f"{a.out}_{name}.tsv", "w") as fh:
        fh.write("\t".join(header) + "\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")

write("sv_counts", ["patient", "mode", "DEL", "DUP", "INV", "INS", "BND", "total"], sv_rows)
write("sv_genes", ["patient", "mode", "type", "breakpoint", "end", "genes", "alt"], gene_rows)
write("msi", ["patient", "total_sites", "unstable_sites", "msi_score_pct", "flag"], msi_rows)
print(f"SV: {len(sv_rows)} tumours, {len(gene_rows)} SVs touching genes of interest; MSI: {len(msi_rows)} pairs, "
      f"{sum(1 for r in msi_rows if r[-1])} with score >= 3.5%")
