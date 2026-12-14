#!/usr/bin/env python3
"""Targeted candidate-gene lookup (descriptive - no statistics on these).

Mutations: every non-silent PASS call in config/candidate_genes.tsv genes (+ hotspot flag),
           TERT promoter hotspots (non-coding), tumour-only samples included but labelled.
Copy number (FACETS): homozygous deletion (tcn == 0) of CDKN2A / PTEN,
                      focal MYC amplification (tcn >= 2 x baseline on a segment < 10 Mb),
                      BAP1 / MBD4 (both chr3): mutation + loss/LOH of the other copy = biallelic.
                      MBD4 sits on 3q21, so in monosomy-3 tumours a single MBD4 hit is enough.
Also lists GNAQ/GNA11-wild-type tumours with their CYSLTR2/PLCB4 status.

  python3 candidate_genes.py --maf $OUT/cohort.maf --genes config/candidate_genes.tsv \
          --facets-dir $OUT/facets --out $OUT/candidate_genes
"""
import argparse, csv, glob, os, re

# GRCh38 coordinates - verify once in Ensembl/IGV before reporting
TERT_PROMOTER = {1295113: "C228T (hg38 chr5:1,295,113)", 1295135: "C250T (hg38 chr5:1,295,135)"}
CN_GENES = {"CDKN2A": ("9", 21967752, 21995301, "homdel"),
            "PTEN": ("10", 87863625, 87971930, "homdel"),
            "MYC": ("8", 127735434, 127742951, "focal_amp")}
# tumour-suppressor loci on chr3: second hit is usually loss of the other copy (monosomy 3 / LOH)
TSG_LOCI = {"BAP1": ("3", 52401004, 52410105), "MBD4": ("3", 129430947, 129440179),
            "ATM": ("11", 108223067, 108369102)}          # ATM 11q22.3 (NCBI GRCh38.p14)
# other loci whose copy number is reported per tumour (gain / loss / CN-LOH): DNA-damage-response
# genes from the mUM004 ATM-inhibitor work (PARP10 8q24.3, PRKDC 8q11.21, ATR 3q23).
# Coordinates come from the GENCODE GTF (--gtf); the ones below are fallbacks (NCBI GRCh38.p14).
LOCUS_CN = {"PARP10": ("8", 143977158, 144012764), "ATR": ("3", 142449235, 142578733), "PRKDC": None}
SILENT = {"Silent", "Intron", "3'UTR", "5'UTR", "IGR", "RNA", "Flank", "3'Flank", "5'Flank", "Splice_Region"}

ap = argparse.ArgumentParser()
ap.add_argument("--maf", required=True); ap.add_argument("--genes", required=True)
ap.add_argument("--facets-dir"); ap.add_argument("--out", required=True)
ap.add_argument("--gtf", help="GENCODE GTF(.gz): gene coordinates for the locus copy-number genes")
a = ap.parse_args()

if a.gtf:   # take coordinates for every tracked locus from the GTF, so nothing is typed by hand
    import gzip
    want = set(TSG_LOCI) | set(LOCUS_CN)
    with (gzip.open(a.gtf, "rt") if a.gtf.endswith(".gz") else open(a.gtf)) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 9)
            if f[2] != "gene":
                continue
            m = re.search(r'gene_name "([^"]+)"', f[8])
            if m and m.group(1) in want:
                c = f[0].replace("chr", "").replace("X", "23")
                (TSG_LOCI if m.group(1) in TSG_LOCI else LOCUS_CN)[m.group(1)] = (c, int(f[3]), int(f[4]))
missing = [g for g, v in LOCUS_CN.items() if v is None]
if missing:
    print("no coordinates (pass --gtf) for:", ", ".join(missing))
LOCUS_CN = {g: v for g, v in LOCUS_CN.items() if v}

genes = {}
for r in csv.reader(open(a.genes), delimiter="\t"):
    if r and not r[0].startswith("#"):
        genes[r[0]] = (r[1], set() if r[2] == "-" else {int(x) for x in r[2].split(",")}, r[3])

hits, patients, gnaq11 = [], set(), {}
with open(a.maf) as fh:
    for m in csv.DictReader(fh, delimiter="\t"):
        p = m["patient"]; patients.add(p); g = m["Hugo_Symbol"]
        if m["Chromosome"] == "chr5" and int(m["Start_Position"]) in TERT_PROMOTER:
            hits.append([p, m["mode"], "TERT", "sanity_check", TERT_PROMOTER[int(m["Start_Position"])],
                         "promoter", m.get("VAF", ""), "yes"])
            continue
        if g not in genes or m["Variant_Classification"] in SILENT:
            continue
        hgvsp = m.get("HGVSp_Short", "")
        cod = re.search(r"p\.\D+(\d+)", hgvsp)
        hot = "yes" if cod and int(cod.group(1)) in genes[g][1] else ""
        hits.append([p, m["mode"], g, genes[g][0], hgvsp or m.get("HGVSc", ""),
                     m["Variant_Classification"], m.get("VAF", ""), hot])
        if g in ("GNAQ", "GNA11") and m["Variant_Classification"] == "Missense_Mutation":
            gnaq11[p] = True

cn_hits, locus_cn = [], {}   # locus_cn[(sample, gene)] = (tcn, lcn, base)
if a.facets_dir:
    for f in glob.glob(os.path.join(a.facets_dir, "*.cncf.tsv")):
        s = os.path.basename(f)[:-9]
        fit = os.path.join(a.facets_dir, s + ".fit.tsv")
        ploidy, purity = 2.0, None
        if os.path.exists(fit):
            rr = list(csv.DictReader(open(fit), delimiter="\t"))
            try:
                ploidy = float(rr[0]["ploidy"])
            except (ValueError, IndexError, KeyError):
                pass
            try:
                purity = float(rr[0]["purity"])
            except (ValueError, IndexError, KeyError):
                pass
        base = 4 if ploidy >= 3.2 else 2
        for seg in csv.DictReader(open(f), delimiter="\t"):
            try:
                tcn = float(seg["tcn.em"]); st, en = int(float(seg["start"])), int(float(seg["end"]))
            except ValueError:
                continue
            # A segment FACETS places in only a small fraction of cells (cf.em < half the purity) is a
            # subclone or, far more often, a noise segment (e.g. the gene-dense 3p21 region around BAP1,
            # called tcn 0 at cf ~0.15 in several disomy-3 tumours). Treat it as the clonal baseline.
            try:
                cf = float(seg.get("cf.em", "nan"))
            except ValueError:
                cf = float("nan")
            low_cf = purity is not None and cf == cf and cf < 0.5 * purity
            if low_cf:
                tcn = float(base)
            for g, (c, gs, ge) in {**TSG_LOCI, **LOCUS_CN}.items():
                if seg["chrom"] == c and st <= ge and en >= gs:
                    lcn = "NA" if low_cf else seg.get("lcn.em", "NA")
                    locus_cn[(s, g)] = (tcn, lcn, base)
            for g, (c, gs, ge, kind) in CN_GENES.items():
                if seg["chrom"] != c or en < gs or st > ge:
                    continue
                if kind == "homdel" and tcn == 0:
                    cn_hits.append([s, g, "homozygous_deletion", f"{st}-{en}", tcn])
                if kind == "focal_amp" and tcn >= 2 * base and (en - st) < 10_000_000:
                    cn_hits.append([s, g, "focal_amplification", f"{st}-{en}", tcn])

with open(a.out + "_mutations.tsv", "w") as fh:
    fh.write("patient\tmode\tgene\ttier\tchange\tclass\tVAF\thotspot\n")
    for h in sorted(hits, key=lambda x: (genes.get(x[2], ("z",))[0], x[2], x[0])):
        fh.write("\t".join(map(str, h)) + "\n")
with open(a.out + "_cn.tsv", "w") as fh:
    fh.write("sample\tgene\tevent\tsegment\ttcn\n")
    for h in cn_hits:
        fh.write("\t".join(map(str, h)) + "\n")

# copy number at each tracked locus, per tumour
with open(a.out + "_locus_cn.tsv", "w") as fh:
    fh.write("sample\tgene\ttcn\tlcn\tbaseline\tcall\n")
    for (s_, g), (tcn, lcn, base) in sorted(locus_cn.items()):
        try:
            t = float(tcn)
            call = ("loss" if t < base else "gain" if t > base else
                    "CN-LOH" if str(lcn) in ("0", "0.0") else "neutral")
        except (TypeError, ValueError):
            call = "NA"
        fh.write(f"{s_}\t{g}\t{tcn}\t{lcn}\t{base}\t{call}\n")

# biallelic status: mutation + loss/LOH of the other copy at the locus
biallelic = []
def pid_of(x):
    return re.sub(r"\.final$", "", x[2:]) if x.startswith("T_") else x
# one row per patient: use the FACETS sample name when there is one, else the MAF patient ID
by_pid = {p: "T_" + p for p in patients}
by_pid.update({pid_of(k[0]): k[0] for k in locus_cn})
for pid, s_ in sorted(by_pid.items()):
    for g in TSG_LOCI:
        muts = [h for h in hits if h[0] == pid and h[2] == g]
        tcn, lcn, base = locus_cn.get((s_, g), ("NA", "NA", "NA"))
        try:
            lost = float(tcn) < base or str(lcn) in ("0", "0.0")
        except (TypeError, ValueError):
            lost = None
        if not muts and lost is None:
            continue
        status = ("biallelic (mutation + loss/LOH)" if muts and lost else
                  "mutation, other copy retained" if muts and lost is False else
                  "mutation, CN unknown" if muts else
                  "loss/LOH only (check SV/IHC for 2nd hit)" if lost else "intact")
        biallelic.append([pid, g, "; ".join(f"{m[4]} VAF {m[6]}" for m in muts) or "-", tcn, lcn, status])
with open(a.out + "_tsg_biallelic.tsv", "w") as fh:
    fh.write("patient\tgene\tmutation\ttcn_locus\tlcn_locus\tstatus\n")
    for r in biallelic:
        if r[-1] != "intact":
            fh.write("\t".join(map(str, r)) + "\n")

wt = sorted(patients - set(gnaq11))
with open(a.out + "_summary.txt", "w") as fh:
    fh.write(f"Tumours with any call: {len(patients)}\nGNAQ/GNA11 wild-type: {len(wt)} {wt}\n")
    for p in wt:
        alt = [h[2] + " " + h[4] for h in hits if h[0] == p and h[2] in ("CYSLTR2", "PLCB4")]
        fh.write(f"  {p}: {', '.join(alt) or 'no CYSLTR2/PLCB4 call - check IGV at GNAQ/GNA11 Q209/R183'}\n")
    for g in genes:
        n = len({h[0] for h in hits if h[2] == g})
        fh.write(f"{g}\t{genes[g][0]}\t{n} tumours\n")
print(open(a.out + "_summary.txt").read())
