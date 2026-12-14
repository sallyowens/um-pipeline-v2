#!/usr/bin/env python3
"""TMB per matched pair with a proper denominator.

callable = bases with tumour depth >= CALLABLE_T AND normal depth >= CALLABLE_N
           (from the mosdepth --quantize beds written in 10_bam_stage)
TMB_coding    = coding (CDS) PASS mutations incl. silent  / callable CDS Mb
TMB_nonsyn    = non-silent coding PASS mutations          / callable CDS Mb  (comparable to TCGA)
TMB_genome    = all PASS SNVs+indels / callable Mb  (WGS only)
hypermutated  = TMB_coding > --hypermut  (excluded from dNdScv; check signature, e.g. MBD4)
--consensus   = count only calls made by both Mutect2 and Strelka2
Also reports, per tumour, the fraction of PASS calls with VAF < 0.10: a high value on a
high-TMB tumour points to artefact (FFPE, contamination, mismatched normal) rather than biology.

  python3 tmb.py --maf $OUT/cohort.maf --samples config/samples_wgs.tsv --mosdepth-dir $OUT/mosdepth \
                 --cds $RES/gencode_cds.bed --platform wgs --hypermut 10 --out $OUT/tmb.tsv
Needs bedtools on PATH. Tumour-only samples are skipped (germline leakage inflates TMB).
"""
import argparse, csv, os, subprocess, tempfile

NONSYN = {"Missense_Mutation", "Nonsense_Mutation", "Nonstop_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins",
          "In_Frame_Del", "In_Frame_Ins", "Splice_Site", "Translation_Start_Site"}
ap = argparse.ArgumentParser()
ap.add_argument("--maf", required=True); ap.add_argument("--samples", required=True)
ap.add_argument("--mosdepth-dir", required=True); ap.add_argument("--cds", required=True)
ap.add_argument("--platform", choices=["wgs", "wes"], required=True)
ap.add_argument("--hypermut", type=float, default=10); ap.add_argument("--out", required=True)
ap.add_argument("--consensus", action="store_true", help="count only variants called by both Mutect2 and Strelka2")
a = ap.parse_args()

sh = lambda cmd: subprocess.run(cmd, shell=True, check=True, capture_output=True, text=True).stdout
bed_len = lambda f: sum(int(l.split()[2]) - int(l.split()[1]) for l in open(f) if l.strip())

muts = {}
with open(a.maf) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if a.consensus and r.get("callers") == "mutect2_only":
            continue
        muts.setdefault(r["patient"], []).append(r)

rows = []
with tempfile.TemporaryDirectory() as td:
    for r in csv.reader(open(a.samples), delimiter="\t"):
        if not r or r[0].startswith("#") or r[3] != "paired":
            continue
        pid, t, n = r[0], r[1][:-4], r[2][:-4]
        tq = os.path.join(a.mosdepth_dir, f"{t}.quantized.bed.gz")
        nq = os.path.join(a.mosdepth_dir, f"{n}.quantized.bed.gz")
        if not (os.path.exists(tq) and os.path.exists(nq)):
            print(f"skip {pid}: quantized beds missing"); continue
        cg, cc = f"{td}/{pid}.callable.bed", f"{td}/{pid}.callable_cds.bed"
        tb, nb = f"{td}/{pid}.t.bed", f"{td}/{pid}.n.bed"
        sh(f"zcat {tq} | awk '$4==\"CALLABLE\"' > {tb}")      # tumour >= CALLABLE_T
        sh(f"zcat {nq} | awk '$4!=\"LOW\"' > {nb}")           # normal >= CALLABLE_N
        sh(f"bedtools intersect -a {tb} -b {nb} | sort -k1,1 -k2,2n | bedtools merge > {cg}")
        sh(f"sort -k1,1 -k2,2n {a.cds} | bedtools intersect -a {cg} -b - | sort -k1,1 -k2,2n | bedtools merge > {cc}")
        vb = f"{td}/{pid}.var.bed"
        with open(vb, "w") as fh:
            for i, m in enumerate(muts.get(pid, [])):
                s = int(m["Start_Position"]) - 1
                fh.write(f"{m['Chromosome']}\t{s}\t{max(s + 1, int(m['End_Position']))}\t{i}\n")
        in_cds = set(sh(f"bedtools intersect -u -a {vb} -b {cc} | cut -f4").split()) if os.path.getsize(vb) else set()
        in_gen = set(sh(f"bedtools intersect -u -a {vb} -b {cg} | cut -f4").split()) if os.path.getsize(vb) else set()
        ml = muts.get(pid, [])
        n_cod = len(in_cds)
        n_ns = sum(1 for i in in_cds if ml[int(i)]["Variant_Classification"] in NONSYN)
        mb_c, mb_g = bed_len(cc) / 1e6, bed_len(cg) / 1e6
        vafs = [float(m["VAF"]) for m in ml if m.get("VAF") not in (None, "", "NA")]
        low = f"{sum(v < 0.10 for v in vafs) / len(vafs):.2f}" if vafs else "NA"
        med = f"{sorted(vafs)[len(vafs) // 2]:.2f}" if vafs else "NA"
        tc = n_cod / mb_c if mb_c else float("nan")
        rows.append([pid, f"{mb_g:.1f}", f"{mb_c:.2f}", n_cod, n_ns, f"{tc:.2f}",
                     f"{n_ns / mb_c:.2f}" if mb_c else "NA",
                     f"{len(in_gen) / mb_g:.2f}" if a.platform == "wgs" and mb_g else "NA",
                     "yes" if tc > a.hypermut else "no", len(ml), med, low])

with open(a.out, "w") as fh:
    fh.write("patient\tcallable_Mb\tcallable_CDS_Mb\tn_coding\tn_nonsyn\tTMB_coding\tTMB_nonsyn\tTMB_genome\thypermutated\tn_pass\tmedian_VAF\tfrac_VAF_lt_0.10\n")
    for r in rows:
        fh.write("\t".join(map(str, r)) + "\n")
print(f"{len(rows)} pairs -> {a.out}; hypermutated: {[r[0] for r in rows if r[-1] == 'yes']}")
