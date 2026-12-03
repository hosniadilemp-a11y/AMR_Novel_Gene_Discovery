#!/usr/bin/env python3
"""
Regenerate Figure S2b: Multi-Tier Structure-Guided Prioritization Funnel
Minor Revision Update:
  - Replaces stale PDB 4QD6 / 5W8D placeholders on the Ehly_61 and OAgP_161
    cards with the verified AlphaFold DB templates (AF-A0A2Y8JZY2-F1 and
    AF-A0A743B7N1-F1) and exact local TM-align coverage percentages (64.0% and
    99.2%; GNAT_KA27 100.0%; OAT_371 C-terminal barrel TM 0.7616 vs PDB 2QOM/3SLT).
  - Updates Stage 2 cross-check label to N=27 ST354, n=350 & 800.
"""

import os
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.path import Path

plt.rcParams["font.sans-serif"] = ["DejaVu Sans", "Arial", "Helvetica"]
plt.rcParams["font.family"] = "sans-serif"


def draw_sankey_band(ax, x0, y0_bot, y0_top, x1, y1_bot, y1_top, color, alpha=0.30):
    """Draw a smooth cubic Bezier band representing Sankey alluvial flow."""
    verts = [
        (x0, y0_bot),
        (x0 + (x1 - x0) * 0.5, y0_bot),
        (x0 + (x1 - x0) * 0.5, y1_bot),
        (x1, y1_bot),
        (x1, y1_top),
        (x0 + (x1 - x0) * 0.5, y1_top),
        (x0 + (x1 - x0) * 0.5, y0_top),
        (x0, y0_top),
        (x0, y0_bot),
    ]
    codes = [
        Path.MOVETO,
        Path.CURVE4,
        Path.CURVE4,
        Path.CURVE4,
        Path.LINETO,
        Path.CURVE4,
        Path.CURVE4,
        Path.CURVE4,
        Path.CLOSEPOLY,
    ]
    patch = patches.PathPatch(Path(verts, codes), facecolor=color, edgecolor="none", alpha=alpha, zorder=1)
    ax.add_patch(patch)


def generate_figure_s2():
    fig, ax = plt.subplots(figsize=(15.2, 8.8), dpi=300)
    ax.set_xlim(0, 15.2)
    ax.set_ylim(0, 8.8)
    ax.axis("off")

    y_top_header = 7.75
    y_main_center = 5.00
    y_drop_center = 1.65

    nodes = [
        {
            "id": "Stage 1",
            "x": 1.35,
            "title": "Whole Genome CDS",
            "count": "4,647",
            "sub": "4,494 Chrom. + 153 Plasmid",
            "retention": "100.0% of Repertoire",
            "col": "#1E3A8A",
            "method_title": "Short-Read Assembly & Annot.",
            "method_desc": "Illumina MiSeq (2×250 bp) / SPAdes\nProkka v1.14.6 CDS Calling",
        },
        {
            "id": "Stage 2",
            "x": 3.75,
            "title": "Isolate Singletons",
            "count": "142",
            "sub": "Private Cloud (1/32; 3.1%)",
            "retention": "3.06% of Total CDS",
            "col": "#0284C7",
            "method_title": "Pangenome Partitioning",
            "method_desc": "Panaroo v1.3.4 (80% ID, N=32)\nCross-checked: N=27 ST354, n=350 & 800",
        },
        {
            "id": "Stage 3",
            "x": 6.15,
            "title": "Intact ORFs",
            "count": "43",
            "sub": "Full-Length Intact CDS",
            "retention": "30.3% of Singletons",
            "col": "#0D9488",
            "method_title": "Viability & Integrity Filter",
            "method_desc": "Length >= 200 aa Threshold\nExcludes Edge Artifacts & Frags",
        },
        {
            "id": "Stage 4",
            "x": 8.55,
            "title": "Uncharacterized",
            "count": "23",
            "sub": "Zero Swiss-Prot/Pfam Hits",
            "retention": "53.5% of Intact ORFs",
            "col": "#D97706",
            "method_title": "Homology Depletion",
            "method_desc": "BLASTP vs Swiss-Prot (E <= 1e-5)\nPfam HMM Profile Scan (No Hits)",
        },
        {
            "id": "Stage 5",
            "x": 10.95,
            "title": "Flagship Targets",
            "count": "4",
            "sub": "Prioritized Hypotheses",
            "retention": "17.4% of Pool",
            "col": "#B91C1C",
            "method_title": "Structural Characterization",
            "method_desc": "ESMFold / AF3 (pLDDT >= 70)\nFoldseek TM >= 0.50 | 100 ns MD",
        },
    ]

    w_node = 1.70
    h_node = 2.10

    for i in range(len(nodes) - 1):
        curr_n = nodes[i]
        next_n = nodes[i + 1]
        h_start = 1.35 if i == 0 else (1.10 - i * 0.15)
        h_end = 1.10 if i == 0 else (0.95 - i * 0.15)
        draw_sankey_band(
            ax,
            curr_n["x"] + w_node / 2,
            y_main_center - h_start / 2,
            y_main_center + h_start / 2,
            next_n["x"] - w_node / 2,
            y_main_center - h_end / 2,
            y_main_center + h_end / 2,
            curr_n["col"],
            alpha=0.28,
        )
        ax.annotate(
            "",
            xy=(next_n["x"] - w_node / 2 - 0.05, y_main_center),
            xytext=(curr_n["x"] + w_node / 2 + 0.05, y_main_center),
            arrowprops=dict(arrowstyle="-|>", color=curr_n["col"], lw=2.4, mutation_scale=14),
        )

    for n in nodes:
        w_top = 1.85
        h_top = 1.25
        rect_top = patches.FancyBboxPatch(
            (n["x"] - w_top / 2, y_top_header - h_top / 2),
            w_top,
            h_top,
            boxstyle="round,pad=0.05,rounding_size=0.10",
            facecolor="#F8FAFC",
            edgecolor=n["col"],
            lw=1.2,
            zorder=2,
        )
        ax.add_patch(rect_top)

        rect_badge = patches.FancyBboxPatch(
            (n["x"] - 0.55, y_top_header + h_top / 2 - 0.18),
            1.10,
            0.28,
            boxstyle="round,pad=0.03,rounding_size=0.08",
            facecolor=n["col"],
            edgecolor="none",
            zorder=3,
        )
        ax.add_patch(rect_badge)
        ax.text(
            n["x"],
            y_top_header + h_top / 2 - 0.04,
            n["id"],
            ha="center",
            va="center",
            color="white",
            fontsize=6.8,
            fontweight="bold",
            zorder=4,
        )
        ax.text(
            n["x"],
            y_top_header + 0.16,
            n["method_title"],
            ha="center",
            va="center",
            color="#0F172A",
            fontsize=7.2,
            fontweight="bold",
            zorder=4,
        )
        ax.text(
            n["x"],
            y_top_header - 0.26,
            n["method_desc"],
            ha="center",
            va="center",
            color="#475569",
            fontsize=6.0,
            style="italic",
            linespacing=1.2,
            zorder=4,
        )
        ax.plot(
            [n["x"], n["x"]],
            [y_top_header - h_top / 2, y_main_center + h_node / 2 + 0.02],
            color=n["col"],
            lw=1.2,
            ls=":",
            zorder=1,
        )

    for i, n in enumerate(nodes):
        rect = patches.FancyBboxPatch(
            (n["x"] - w_node / 2, y_main_center - h_node / 2),
            w_node,
            h_node,
            boxstyle="round,pad=0.06,rounding_size=0.14",
            facecolor=n["col"],
            edgecolor="#0F172A",
            alpha=0.96,
            lw=1.4,
            zorder=3,
        )
        ax.add_patch(rect)
        ax.text(n["x"], y_main_center + 0.68, n["title"], ha="center", va="center", color="#FFFFFF", fontsize=8.2, fontweight="bold", zorder=4)
        ax.text(
            n["x"],
            y_main_center + 0.14,
            n["count"],
            ha="center",
            va="center",
            color="#FEF08A" if i == 4 else "#FFFFFF",
            fontsize=13.5,
            fontweight="bold",
            zorder=4,
        )
        ax.text(n["x"], y_main_center - 0.38, n["sub"], ha="center", va="center", color="#E2E8F0", fontsize=6.8, style="italic", zorder=4)
        pill_rect = patches.FancyBboxPatch(
            (n["x"] - 0.68, y_main_center - 0.86),
            1.36,
            0.28,
            boxstyle="round,pad=0.02,rounding_size=0.08",
            facecolor="#0F172A",
            edgecolor="none",
            alpha=0.5,
            zorder=4,
        )
        ax.add_patch(pill_rect)
        ax.text(n["x"], y_main_center - 0.72, n["retention"], ha="center", va="center", color="#F8FAFC", fontsize=6.3, fontweight="bold", zorder=5)

    drop_info = [
        {
            "stat": "-3,544 Core CDS",
            "perc": "(-76.3% Excluded from Search)",
            "criteria": "Conserved >=95% in Cohort",
            "notes": "Maps to 3,298 cohort core clusters\n1,103 accessory CDS retained (142 singletons)",
            "col": "#DC2626",
            "bg": "#FEF2F2",
        },
        {
            "stat": "-99 Fragmented Reading Frames",
            "perc": "(69.7% of Singletons Discarded)",
            "criteria": "Length < 200 aa Threshold",
            "notes": "Eliminates assembly edge breaks,\npseudogenes & truncated ORFs",
            "col": "#DC2626",
            "bg": "#FEF2F2",
        },
        {
            "stat": "-20 Known Annotations",
            "perc": "(46.5% of Intact ORFs Filtered)",
            "criteria": "Swiss-Prot BLASTP (E <= 1e-5)",
            "notes": "Pfam domain matches removed;\n23 uncharacterized genes isolated",
            "col": "#DC2626",
            "bg": "#FEF2F2",
        },
        {
            "stat": "19 Prioritized Candidates",
            "perc": "(Cataloged in Supp Table S9)",
            "criteria": "Structural Models Generated",
            "notes": "ESMFold pLDDT >= 70, Foldseek matches;\nPreserved for future experimental assays",
            "col": "#475569",
            "bg": "#F1F5F9",
        },
    ]

    for i in range(len(nodes) - 1):
        mid_x = (nodes[i]["x"] + nodes[i + 1]["x"]) / 2.0
        d = drop_info[i]
        w_drop, h_drop = 2.05, 1.95
        ax.annotate(
            "",
            xy=(mid_x, y_drop_center + h_drop / 2 + 0.05),
            xytext=(mid_x, y_main_center - 0.75),
            arrowprops=dict(arrowstyle="-|>", color=d["col"], lw=1.8, ls="--", mutation_scale=12),
        )
        rect_drop = patches.FancyBboxPatch(
            (mid_x - w_drop / 2, y_drop_center - h_drop / 2),
            w_drop,
            h_drop,
            boxstyle="round,pad=0.05,rounding_size=0.10",
            facecolor=d["bg"],
            edgecolor=d["col"],
            lw=1.2,
            zorder=2,
        )
        ax.add_patch(rect_drop)
        ax.text(mid_x, y_drop_center + 0.65, d["stat"], ha="center", va="center", color=d["col"], fontsize=7.2, fontweight="bold", zorder=3)
        ax.text(mid_x, y_drop_center + 0.38, d["perc"], ha="center", va="center", color=d["col"], fontsize=6.2, fontweight="semibold", zorder=3)
        ax.plot([mid_x - w_drop / 2 + 0.15, mid_x + w_drop / 2 - 0.15], [y_drop_center + 0.20, y_drop_center + 0.20], color="#CBD5E1", lw=0.8, zorder=3)
        ax.text(mid_x, y_drop_center + 0.02, d["criteria"], ha="center", va="center", color="#0F172A", fontsize=6.6, fontweight="bold", zorder=3)
        ax.text(mid_x, y_drop_center - 0.42, d["notes"], ha="center", va="center", color="#475569", fontsize=6.0, style="italic", linespacing=1.25, zorder=3)

    flagships = [
        {
            "gene": "GNAT_KA27",
            "tag": "Locus Tag: KNGPFPPJ_02769",
            "coords": "NODE_9 | 351 aa | GC: 32.9%",
            "compartment": "Cytoplasm (AMR Acetyltransferase)",
            "homolog": "Foldseek: S. enterica GNAT (AF-A0A3U7PQ76)",
            "metric": "ESMFold 82.4 | TM 0.9569 (100.0% Cov)",
            "biophys": "Kanamycin (ΔG = -23.64 kcal/mol)",
            "border": "#2563EB",
            "bg": "#EFF6FF",
            "pill": "#1E40AF",
        },
        {
            "gene": "Ehly_61",
            "tag": "Locus Tag: KNGPFPPJ_00061",
            "coords": "NODE_1 | 350 aa | GC: 48.5%",
            "compartment": "Inner Membrane / Extracellular (Cytotoxin)",
            "homolog": "Foldseek: Enterohaemolysin (AF-A0A2Y8JZY2)",
            "metric": "ESMFold 88.4 | TM 0.5899 (64.0% Cov)",
            "biophys": "4-Helix Bundle | Bilayer MD RMSD 5.65 Å",
            "border": "#059669",
            "bg": "#ECFDF5",
            "pill": "#065F46",
        },
        {
            "gene": "OAgP_161",
            "tag": "Locus Tag: KNGPFPPJ_03161",
            "coords": "NODE_12 | 372 aa | GC: 29.3%",
            "compartment": "Inner Membrane / LPS (O-Ag Polymerase)",
            "homolog": "Foldseek: O-Ag Polymerase (AF-A0A743B7N1)",
            "metric": "ESMFold 84.6 | TM 0.8953 (99.2% Cov)",
            "biophys": "11 Transmembrane Helices (RMSD 2.12 Å)",
            "border": "#D97706",
            "bg": "#FFFBEB",
            "pill": "#92400E",
        },
        {
            "gene": "OAT_371",
            "tag": "Locus Tag: KNGPFPPJ_04371",
            "coords": "NODE_24 | 984 aa | GC: 35.8%",
            "compartment": "Outer Membrane (Put. Autotransporter)",
            "homolog": "Foldseek: EspP Barrel (PDB 2QOM / 3SLT)",
            "metric": "Domain pLDDT 82.1 (Full: 66.8) | TM 0.7616",
            "biophys": "12-Stranded β-Barrel Translocator Domain",
            "border": "#B91C1C",
            "bg": "#FEF2F2",
            "pill": "#991B1B",
        },
    ]

    card_w, card_h = 2.62, 1.82
    x_card, y_card_base = 12.28, 7.70

    for idx, f in enumerate(flagships):
        yc = y_card_base - idx * 2.00
        ax.annotate(
            "",
            xy=(x_card, yc),
            xytext=(nodes[4]["x"] + w_node / 2, y_main_center),
            arrowprops=dict(arrowstyle="-|>", color=f["border"], lw=1.3, ls=":", mutation_scale=10),
        )
        rect_c = patches.FancyBboxPatch(
            (x_card, yc - card_h / 2),
            card_w,
            card_h,
            boxstyle="round,pad=0.05,rounding_size=0.10",
            facecolor=f["bg"],
            edgecolor=f["border"],
            lw=1.3,
            zorder=3,
        )
        ax.add_patch(rect_c)
        pill_comp = patches.FancyBboxPatch(
            (x_card + 0.10, yc + card_h / 2 - 0.28),
            card_w - 0.20,
            0.22,
            boxstyle="round,pad=0.02,rounding_size=0.06",
            facecolor=f["pill"],
            edgecolor="none",
            zorder=4,
        )
        ax.add_patch(pill_comp)
        ax.text(x_card + card_w / 2, yc + card_h / 2 - 0.17, f["compartment"], ha="center", va="center", color="#FFFFFF", fontsize=5.8, fontweight="bold", zorder=5)
        ax.text(x_card + 0.12, yc + 0.42, f["gene"], ha="left", va="center", color="#0F172A", fontsize=8.6, fontweight="bold", zorder=4)
        ax.text(x_card + 0.12, yc + 0.18, f["tag"], ha="left", va="center", color=f["border"], fontsize=6.8, fontweight="bold", zorder=4)
        ax.text(x_card + 0.12, yc - 0.02, f["coords"], ha="left", va="center", color="#475569", fontsize=5.9, style="italic", zorder=4)
        ax.plot([x_card + 0.10, x_card + card_w - 0.10], [yc - 0.15, yc - 0.15], color="#CBD5E1", lw=0.7, zorder=4)
        ax.text(x_card + 0.12, yc - 0.32, f["homolog"], ha="left", va="center", color="#1E293B", fontsize=5.8, fontweight="semibold", zorder=4)
        ax.text(x_card + 0.12, yc - 0.52, f["metric"], ha="left", va="center", color="#0F172A", fontsize=6.0, fontweight="bold", zorder=4)
        ax.text(x_card + 0.12, yc - 0.72, f["biophys"], ha="left", va="center", color=f["border"], fontsize=5.9, fontweight="bold", zorder=4)

    plt.tight_layout()
    script_dir = os.path.dirname(os.path.abspath(__file__))
    minor_dir = os.path.abspath(os.path.join(script_dir, "../.."))
    destinations = [
        os.path.join(minor_dir, "05_Supplementary_Materials/plots"),
        os.path.join(minor_dir, "05_Supplementary_Materials/figures"),
        os.path.join(minor_dir, "07_Figures_and_Data/figures"),
        os.path.join(minor_dir, "03_Revised_Manuscript/figures"),
        os.path.join(minor_dir, "04_Tracked_Changes/plots"),
        os.path.join(minor_dir, "04_Tracked_Changes/figures"),
    ]
    for dest in destinations:
        os.makedirs(dest, exist_ok=True)
        for ext, kw in [("pdf", {}), ("png", {"dpi": 300})]:
            out = os.path.join(dest, f"FigS02_Workflow_Funnel.{ext}")
            plt.savefig(out, bbox_inches="tight", **kw)
            print(f"Saved: {out}")
    plt.close()


if __name__ == "__main__":
    generate_figure_s2()
