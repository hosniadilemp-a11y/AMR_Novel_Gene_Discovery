#!/usr/bin/env python3
"""
EXP_M2: 800-Genome 37,366 Pangenome Verification & Clean Figure 1 Panels
=========================================================================
1. Extracts exact summary_statistics.txt and gene_presence_absence.Rtab from
   panaroo_out.tar.zst (800 genomes) and panaroo_out_2000.tar.zst (400 genomes).
2. Verifies exact genome counts, total cluster counts (37,366 vs 43,125),
   and partition distributions.
3. Computes 100-permutation pangenome accumulation & Heap's law new-genes
   curves directly from the 800-genome Panaroo matrix and saves clean panels
   WITHOUT baked-in A)/B) prefixes:
     - Fig01b_Pangenome_Accumulation.pdf / .png
     - Fig01c_NewGenes_Discovery.pdf / .png
"""

import io
import os
import subprocess
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

MINOR_DIR = "/home/adel/Documents/02_Bioinformatics_AMR_Work/HighCPU_Pipelines_and_Simulations/AMR_Work/manuscript/Sarra_papers-main/Paper_1/Minor_revision"
COMP_DIR = "/home/adel/Documents/02_Bioinformatics_AMR_Work/HighCPU_Pipelines_and_Simulations/compressed_files"
DATA_DIR = os.path.join(MINOR_DIR, "07_Figures_and_Data/data")
AUTH_DIR = os.path.join(MINOR_DIR, "03_Revised_Manuscript/figures/authentic_v3")
os.makedirs(DATA_DIR, exist_ok=True)
os.makedirs(AUTH_DIR, exist_ok=True)


def extract_file_from_tar_zst(archive_path, member_suffix):
    cmd = f"zstd -dc '{archive_path}' | tar -xOf - --wildcards '*{member_suffix}'"
    res = subprocess.run(["bash", "-c", cmd], stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=True)
    return res.stdout.decode("utf-8")


def power_law_new(N, theta, alpha):
    return theta * (N ** (-alpha))


def power_law_pan(N, kappa, gamma):
    return kappa * (N ** gamma)


def main():
    p800 = os.path.join(COMP_DIR, "panaroo_out.tar.zst")
    p400 = os.path.join(COMP_DIR, "panaroo_out_2000.tar.zst")

    sum800 = extract_file_from_tar_zst(p800, "summary_statistics.txt")
    sum400 = extract_file_from_tar_zst(p400, "summary_statistics.txt")
    with open(os.path.join(DATA_DIR, "panaroo_800_summary_statistics.txt"), "w") as f:
        f.write(sum800)
    with open(os.path.join(DATA_DIR, "panaroo_400_summary_statistics.txt"), "w") as f:
        f.write(sum400)
    print("=== 800-genome summary_statistics.txt ===\n" + sum800.strip())
    print("=== 400-genome summary_statistics.txt ===\n" + sum400.strip())

    rtab800_txt = extract_file_from_tar_zst(p800, "gene_presence_absence.Rtab")
    df800 = pd.read_csv(io.StringIO(rtab800_txt), sep="\t", index_col=0)
    rtab400_txt = extract_file_from_tar_zst(p400, "gene_presence_absence.Rtab")
    cols400 = rtab400_txt.splitlines()[0].split("\t")[1:]

    print(f"\n800-genome Rtab shape: {df800.shape} | QUERY_QA5221 in cols: {'QUERY_QA5221' in df800.columns}")
    print(f"400-genome Rtab genomes: {len(cols400)} | QUERY_QA5221 in cols: {'QUERY_QA5221' in cols400}")

    # Verify exact partition counts on 800-genome Rtab
    n_gen = df800.shape[1]
    n_genes = df800.shape[0]
    freqs = df800.sum(axis=1) / n_gen
    print(f"800-genome exact partitions: core(>99%)={(freqs>=0.99).sum()}, soft(95-99%)={((freqs>=0.95)&(freqs<0.99)).sum()}, shell(15-95%)={((freqs>=0.15)&(freqs<0.95)).sum()}, cloud(<15%)={(freqs<0.15).sum()}, total={n_genes}")

    # Compute 100 permutations for accumulation & new-genes discovery curves
    np.random.seed(42)
    mat = (df800.values > 0)
    n_perm = 100
    pan_sizes = np.zeros((n_perm, n_gen))
    new_counts = np.zeros((n_perm, n_gen))
    for p in range(n_perm):
        perm = np.random.permutation(n_gen)
        pm = mat[:, perm]
        seen = np.zeros(n_genes, dtype=bool)
        for j in range(n_gen):
            cur = pm[:, j]
            new_g = cur & (~seen)
            new_counts[p, j] = np.sum(new_g)
            seen = seen | cur
            pan_sizes[p, j] = np.sum(seen)

    mean_pan = pan_sizes.mean(axis=0)
    std_pan = pan_sizes.std(axis=0)
    mean_new = new_counts.mean(axis=0)
    std_new = new_counts.std(axis=0)
    x = np.arange(1, n_gen + 1)

    popt_new, _ = curve_fit(power_law_new, x[1:], mean_new[1:], p0=(500, 0.5))
    theta_fit, alpha_fit = popt_new
    popt_pan, _ = curve_fit(power_law_pan, x, mean_pan, p0=(2000, 0.4))
    kappa_fit, gamma_fit = popt_pan
    print(f"800-genome Heap's fit: theta={theta_fit:.2f}, alpha={alpha_fit:.4f} | Accumulation fit: kappa={kappa_fit:.2f}, gamma={gamma_fit:.4f} | Final pan size={mean_pan[-1]:.0f}")

    pd.DataFrame({
        "N": x, "mean_pangenome": mean_pan, "std_pangenome": std_pan,
        "mean_new_genes": mean_new, "std_new_genes": std_new
    }).to_csv(os.path.join(DATA_DIR, "pangenome_800_accumulation_curves.csv"), index=False)

    # Save clean individual panels WITHOUT A)/B) prefixes
    # Panel (b): Pangenome Accumulation Curve
    fig1, ax1 = plt.subplots(figsize=(6.4, 4.6), dpi=300)
    fig1.patch.set_facecolor("white")
    ax1.errorbar(x, mean_pan, yerr=std_pan, fmt="o", markersize=3, color="#2B9E8F", ecolor="#2B9E8F", alpha=0.45, elinewidth=0.8, label="Observed Permutations")
    ax1.plot(x, power_law_pan(x, kappa_fit, gamma_fit), color="#1E295E", linewidth=2.4, label=rf"Power-law fit ($y = {kappa_fit:.1f} \cdot N^{{{gamma_fit:.3f}}}$)")
    ax1.annotate(f"Total = {n_genes:,} clusters\n(N = {n_gen} genomes)", xy=(n_gen, n_genes), xytext=(480, 14000),
                 arrowprops=dict(arrowstyle="->", color="#1E295E", lw=1.2), fontsize=9.5, fontweight="bold", color="#1E295E",
                 bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#CBD5E1"))
    ax1.set_title("Pangenome Accumulation Curve", fontsize=12.5, fontweight="bold", pad=8)
    ax1.set_xlabel("Number of Genomes Sampled (N)", fontsize=11, fontweight="bold")
    ax1.set_ylabel("Total Gene Clusters (n)", fontsize=11, fontweight="bold")
    ax1.grid(True, linestyle="-", color="#E2E8F0", alpha=0.7)
    ax1.legend(loc="upper left", fontsize=9.5, frameon=True, edgecolor="#CBD5E1")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    plt.tight_layout()
    for ext in ("pdf", "png"):
        fig1.savefig(os.path.join(AUTH_DIR, f"Fig01b_Pangenome_Accumulation.{ext}"), bbox_inches="tight", dpi=300)
    plt.close(fig1)

    # Panel (c): New Genes Discovery Curve (Heap's Law)
    fig2, ax2 = plt.subplots(figsize=(6.4, 4.6), dpi=300)
    fig2.patch.set_facecolor("white")
    ax2.errorbar(x, mean_new, yerr=std_new, fmt="o", markersize=3, color="#7B7CE0", ecolor="#7B7CE0", alpha=0.45, elinewidth=0.8, label="Observed Permutations")
    ax2.plot(x[1:], power_law_new(x[1:], theta_fit, alpha_fit), color="#1E295E", linewidth=2.4, label=rf"Heap's law fit ($y = {theta_fit:.1f} \cdot N^{{-{alpha_fit:.3f}}}$)")
    ax2.set_title("New Genes Discovery Curve", fontsize=12.5, fontweight="bold", pad=8)
    ax2.set_xlabel("Number of Genomes Sampled (N)", fontsize=11, fontweight="bold")
    ax2.set_ylabel(r"New Genes Discovered ($n_{\mathrm{new}}$)", fontsize=11, fontweight="bold")
    ax2.grid(True, linestyle="-", color="#E2E8F0", alpha=0.7)
    ax2.legend(loc="upper right", fontsize=9.5, frameon=True, edgecolor="#CBD5E1")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    plt.tight_layout()
    for ext in ("pdf", "png"):
        fig2.savefig(os.path.join(AUTH_DIR, f"Fig01c_NewGenes_Discovery.{ext}"), bbox_inches="tight", dpi=300)
    plt.close(fig2)
    print("Saved clean Fig01b_Pangenome_Accumulation and Fig01c_NewGenes_Discovery.")


if __name__ == "__main__":
    main()
