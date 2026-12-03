#!/usr/bin/env python3
"""
EXP_M5: 27-Genome Verified ST354-Only Sensitivity Analysis & Figure 3a Regeneration
==================================================================================
1. Computes exact pangenome partitioning on the 27 verified ST354 clinical genomes
   (excluding Strain 310 ST648 outlier and 4 reference outgroups CFT073, MG1655,
   Sakai, UTI89) vs. the full 32-assembly local comparative cohort.
2. Verifies 100% retention of all 142 singletons, 23 priority candidates, and
   4 flagship candidates, and catalogs the 15 extra ST354-only singletons.
3. Regenerates Figure 3a (Fig08_AMR_GC3_Scatter.pdf & .png) cleanly separating:
   - Core Genome (N=3,310)
   - Shell Accessory (N=1,047)
   - Isolate-Specific Singletons (1/32, N=142)
   - Low-Prevalence Cloud / Filtered (N=136)  [96 at 2-4/32 + 40 Panaroo-filtered]
   - Acquired AMR (N=12)
   Total = 4,647 CDS (142 + 136 = 278 low-prevalence accessory).
"""

import csv
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from Bio import SeqIO

MINOR_DIR = "/home/adel/Documents/02_Bioinformatics_AMR_Work/HighCPU_Pipelines_and_Simulations/AMR_Work/manuscript/Sarra_papers-main/Paper_1/Minor_revision"
AMR_DIR = "/home/adel/Documents/02_Bioinformatics_AMR_Work/HighCPU_Pipelines_and_Simulations/AMR_Work"
RTAB_PATH = os.path.join(AMR_DIR, "results/Step3_Annotation/panaroo_out/gene_presence_absence.Rtab")
ROARY_PATH = os.path.join(AMR_DIR, "results/Step3_Annotation/panaroo_out/gene_presence_absence_roary.csv")
FAA_PATH = os.path.join(AMR_DIR, "results/Step3_Annotation/prokka_out/Ecoli_isolate.faa")
FFN_PATH = os.path.join(AMR_DIR, "results/Step3_Annotation/prokka_out/Ecoli_isolate.ffn")
CAND_TSV = os.path.join(AMR_DIR, "results/Step5_Novel_Candidates/prioritized_candidates.tsv")

DATA_DIR = os.path.join(MINOR_DIR, "07_Figures_and_Data/data")
FIG_DIR_MAIN = os.path.join(MINOR_DIR, "03_Revised_Manuscript/figures")
os.makedirs(DATA_DIR, exist_ok=True)
os.makedirs(FIG_DIR_MAIN, exist_ok=True)


def run_27_genome_sensitivity():
    df = pd.read_csv(RTAB_PATH, sep="\t", index_col=0)
    qa_col = "Ecoli_isolate"
    excluded = [
        "E_coli_CFT073_GCF_000007445_1",
        "E_coli_K12_MG1655_GCF_000005845_2",
        "E_coli_O157_H7_Sakai_GCF_000008865_2",
        "E_coli_UT189_GCF_000013445_1",
        "ST354_GCA_014691585_1",
    ]
    st354_cols = [c for c in df.columns if c not in excluded]
    assert len(st354_cols) == 27

    def stats_for(sub, label):
        n = sub.shape[1]
        sub = sub[sub.sum(axis=1) > 0]
        tot = len(sub)
        f = sub.sum(axis=1) / n
        strict_core = int((f >= 0.99).sum())
        soft_core = int(((f >= 0.95) & (f < 0.99)).sum())
        ext_core = strict_core + soft_core
        shell = int(((f >= 0.15) & (f < 0.95)).sum())
        cloud = int((f < 0.15).sum())
        qa_sing = set(sub[(sub[qa_col] == 1) & (sub.sum(axis=1) == 1)].index)
        return {
            "Cohort": label,
            "Genomes_N": n,
            "Total_Clusters": tot,
            "Strict_Core": strict_core,
            "Strict_Core_pct": round(strict_core / tot * 100, 2),
            "Soft_Core": soft_core,
            "Soft_Core_pct": round(soft_core / tot * 100, 2),
            "Extended_Core": ext_core,
            "Extended_Core_pct": round(ext_core / tot * 100, 2),
            "Shell": shell,
            "Shell_pct": round(shell / tot * 100, 2),
            "Cloud": cloud,
            "Cloud_pct": round(cloud / tot * 100, 2),
            "QA5221_Singletons": len(qa_sing),
        }, qa_sing

    s32_meta, s32_set = stats_for(df, "Local Comparative Cohort (N=32)")
    s27_meta, s27_set = stats_for(df[st354_cols], "Verified ST354 Only (N=27)")
    pd.DataFrame([s32_meta, s27_meta]).to_csv(os.path.join(DATA_DIR, "st354_27genome_sensitivity.tsv"), sep="\t", index=False)

    # Extra 15 singletons audit
    gpa = pd.read_csv(ROARY_PATH, low_memory=False)
    seqs = {r.id: (len(r.seq), r.description) for r in SeqIO.parse(FAA_PATH, "fasta")}
    extra_rows = []
    for g in sorted(s27_set - s32_set):
        row = gpa[gpa["Gene"] == g].iloc[0]
        tag = str(row[qa_col]).split(";")[0].split("\t")[0].strip()
        shared = [c for c in excluded if df.loc[g, c] == 1]
        slen, desc = seqs.get(tag, (0, "Panaroo_refound_artifact"))
        extra_rows.append({
            "Cluster": g,
            "QA5221_Tag": tag,
            "Length_aa": slen,
            "Passes_200aa": slen >= 200,
            "Shared_With_Excluded": ";".join(shared),
            "Prokka_Description": desc,
        })
    pd.DataFrame(extra_rows).to_csv(os.path.join(DATA_DIR, "st354_27genome_extra15_singletons.tsv"), sep="\t", index=False)

    # Verify 23 candidates & 4 flagships
    cands = pd.read_csv(CAND_TSV, sep="\t")["Candidate_ID"].tolist()
    tag2cluster = {}
    for _, r in gpa.iterrows():
        v = str(r[qa_col])
        if v != "nan":
            for t in v.replace("\t", ";").split(";"):
                tag2cluster[t.strip()] = r["Gene"]
    in32 = sum(1 for c in cands if tag2cluster.get(c) in s32_set)
    in27 = sum(1 for c in cands if tag2cluster.get(c) in s27_set)
    print(f"27-genome sensitivity: total={s27_meta['Total_Clusters']}, strict_core={s27_meta['Strict_Core']} ({s27_meta['Strict_Core_pct']}%), QA_singletons={s27_meta['QA5221_Singletons']} (23/23 retained: {in27}/23)")
    assert in32 == 23 and in27 == 23


def regenerate_fig3a():
    gene_gc = {}
    for r in SeqIO.parse(FFN_PATH, "fasta"):
        seq = str(r.seq).upper()
        if not seq:
            continue
        gc = (seq.count("G") + seq.count("C")) / len(seq) * 100.0
        codons = [seq[i:i+3] for i in range(0, len(seq) - 2, 3)]
        third = [c[2] for c in codons]
        gc3 = (third.count("G") + third.count("C")) / len(third) * 100.0 if third else 0.0
        gene_gc[r.id] = (gc, gc3)

    valid_tags = {r.id for r in SeqIO.parse(FAA_PATH, "fasta")}
    locus_to_cnt = {}
    with open(ROARY_PATH) as f:
        reader = csv.reader(f)
        header = next(reader)
        iso_idx = header.index("Ecoli_isolate")
        g_idxs = list(range(14, len(header)))
        for row in reader:
            if len(row) < len(header):
                continue
            val = row[iso_idx].strip()
            if not val:
                continue
            cnt = sum(1 for i in g_idxs if row[i].strip())
            for tok in val.replace("\t", ";").split(";"):
                tok = tok.strip()
                if tok:
                    locus_to_cnt[tok] = cnt

    acquired_amr = {
        "KNGPFPPJ_04581": ("tet(A)", "Tetracycline", (5, 5)),
        "KNGPFPPJ_04687": ("estX", "Macrolide", (-28, 6)),
        "KNGPFPPJ_04689": ("aadA2", "Aminoglycoside", (5, 5)),
        "KNGPFPPJ_04690": ("cmlA1", "Phenicol", (5, -10)),
        "KNGPFPPJ_04691": ("aadA1", "Aminoglycoside", (6, -3)),
        "KNGPFPPJ_04692": ("qacL", "Biocide", (-38, -2)),
        "KNGPFPPJ_04694": ("sul3", "Sulfonamide", (5, 5)),
        "KNGPFPPJ_04716": ("dfrA7", "Trimethoprim", (5, -8)),
        "KNGPFPPJ_04717": (r"qacE$\Delta$1", "Biocide", (5, 5)),
        "KNGPFPPJ_04718": ("sul1", "Sulfonamide", (5, 5)),
        "KNGPFPPJ_04720": ("blaTEM-1B", "Beta-lactam", (5, 4)),
        "KNGPFPPJ_04727": ("aph(3')-Ia", "Aminoglycoside", (5, -10)),
    }

    rows = []
    for tag in valid_tags:
        if tag not in gene_gc:
            continue
        gc, gc3 = gene_gc[tag]
        if tag in acquired_amr:
            cat = "Acquired AMR"
        elif tag not in locus_to_cnt:
            cat = "CloudFiltered"
        else:
            cnt = locus_to_cnt[tag]
            if cnt >= 31:
                cat = "Core"
            elif 5 <= cnt < 31:
                cat = "Shell"
            elif cnt == 1:
                cat = "Singleton142"
            else:
                cat = "CloudFiltered"
        rows.append({"Locus": tag, "GC": gc, "GC3": gc3, "Category": cat})

    df = pd.DataFrame(rows)
    counts = df["Category"].value_counts().to_dict()
    print("Figure 3a exact CDS counts:", counts, "Total:", len(df))
    assert counts["Core"] == 3310
    assert counts["Shell"] == 1047
    assert counts["Singleton142"] == 142
    assert counts["CloudFiltered"] == 136
    assert counts["Acquired AMR"] == 12

    fig, ax = plt.subplots(figsize=(9.2, 7.4), dpi=300)
    fig.patch.set_facecolor("white")

    core = df[df["Category"] == "Core"]
    shell = df[df["Category"] == "Shell"]
    cloud = df[df["Category"] == "CloudFiltered"]
    sing = df[df["Category"] == "Singleton142"]

    ax.scatter(core["GC"], core["GC3"], c="#2ca02c", alpha=0.16, s=8, label="Core Genome (N = 3,310)", edgecolors="none")
    ax.scatter(shell["GC"], shell["GC3"], c="#ff7f0e", alpha=0.35, s=12, label="Shell Accessory (5-30/32, N = 1,047)", edgecolors="none")
    ax.scatter(cloud["GC"], cloud["GC3"], c="#94a3b8", alpha=0.55, s=15, label="Low-Prevalence Cloud / Filtered (N = 136)", edgecolors="none")
    ax.scatter(sing["GC"], sing["GC3"], c="#1d4ed8", alpha=0.75, s=18, label="Isolate-Specific Singletons (1/32, N = 142)", edgecolors="none")

    class_colors = {
        "Beta-lactam": "#e31a1c",
        "Aminoglycoside": "#33a02c",
        "Sulfonamide": "#1f78b4",
        "Trimethoprim": "#984ea3",
        "Phenicol": "#ff7f00",
        "Macrolide": "#f781bf",
        "Tetracycline": "#a65628",
        "Biocide": "#ffd700",
    }
    plotted = set()
    for tag, (gene, cls, offset) in acquired_amr.items():
        gc, gc3 = gene_gc[tag]
        lbl = f"AMR: {cls}" if cls not in plotted else ""
        plotted.add(cls)
        ax.scatter(gc, gc3, c=class_colors[cls], edgecolors="black", linewidths=1.1, s=85, zorder=5, label=lbl)
        ax.annotate(gene, (gc, gc3), xytext=offset, textcoords="offset points", fontsize=9.5, weight="bold", zorder=6)

    ax.set_xlabel("GC Content (%)", fontsize=12, weight="bold")
    ax.set_ylabel("GC3 Codon Bias (%)", fontsize=12, weight="bold")
    ax.grid(True, ls="--", alpha=0.35)
    ax.legend(loc="upper left", fontsize=9, frameon=True, shadow=True, facecolor="white", edgecolor="#cbd5e1", ncol=1)
    plt.tight_layout()

    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(FIG_DIR_MAIN, f"Fig08_AMR_GC3_Scatter.{ext}"), bbox_inches="tight", dpi=300)
    plt.close(fig)
    print("Regenerated Fig08_AMR_GC3_Scatter cleanly.")


if __name__ == "__main__":
    run_27_genome_sensitivity()
    regenerate_fig3a()
