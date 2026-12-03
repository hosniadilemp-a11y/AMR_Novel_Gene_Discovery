# Minor Revision Validation & Raw Outputs Archive

This directory archives all primary structural alignment records, biological-assembly molecular docking inputs/logs/poses, pangenome sensitivity outputs, and reproducibility scripts generated for the Minor Revision of:

> **Structure-guided prioritization of uncharacterized accessory virulence and resistance candidates in an open pangenome clinical *Escherichia coli* isolate** (*Archives of Microbiology*, Springer Nature)

## Directory Structure

### 1. `foldseek_original_json/`
Gzipped original Foldseek structural search JSON outputs (archived directly from Step 6) proving that flagship modeling and overlays used verified AlphaFold DB v6 targets rather than misattributed PDB labels:
- `KNGPFPPJ_02769.json.gz` — **GNAT\_KA27** (`AF-A0A3U7PQ76-F1-model_v6`, *Salmonella enterica* GNAT)
- `KNGPFPPJ_00061.json.gz` — **Ehly\_61** (`AF-A0A2Y8JZY2-F1-model_v6`, *E. coli* putative enterohemolysin)
- `KNGPFPPJ_03161.json.gz` — **OAgP\_161** (`AF-A0A743B7N1-F1-model_v6`, *S. enterica* O-antigen polymerase Wzy)
- `KNGPFPPJ_04371.json.gz` — **OAT\_371** (`AF-P33924-F1-model_v6`, YejO autotransporter; C-terminal $\beta$-barrel aligned to `PDB 2QOM` / `PDB 3SLT`)

*(Corresponds to Main Table 2, Section 3.5, Supplementary Table S9, Table S13, Figure S1, and Figure S2.)*

### 2. `raw_structural_outputs/`
Verbatim local `TMalign` stdout logs and extracted domain/chain PDB coordinates (43 files):
- `KNGPFPPJ_*_vs_AF-*_tmalign.txt` — Independent local `TMalign` superpositions across all 23 prioritized candidates in **Supplementary Table S9**.
- `OAT_371_*_vs_2QOM_A_tmalign.txt`, `OAT_371_*_vs_3SLT_A_tmalign.txt`, and `GNAT_KA27_vs_{1S5K,1V0C,1BO4}_A_tmalign.txt` — Domain-level and active-site `TMalign` logs tabulated verbatim in **Supplementary Table S14A** and **Table S13**.

### 3. `raw_docking_validation/`
Authentic biological-assembly AutoDock Vina self-docking and Still-GB MM-GBSA benchmark files for four RCSB-verified bacterial aminoglycoside $N$-acetyltransferases (`1V0C` AAC(6')-Ib, `1S3Z` *S. enterica* AAC(6')-Iy dimer, `2BUE` AAC(6')-Ib, `4EVY` *A. haemolyticus* AAC(6')-Ig dimer):
- `<PDB>.pdb` & `<PDB>_prot_pH74.pdb` — RCSB crystal structures and pH 7.4 PDBFixer biological assemblies.
- `<PDB>_bio_polarH.pdbqt` — Prepared biological-assembly receptor PDBQT files.
- `*_ideal.sdf`, `*_crystal.pdb`, & `*_unbiased.pdbqt` — Reference crystal ligands and unbiased RDKit ETKDGv3/MMFF94 3D SMILES starting conformers.
- `*_redock_bio.pdbqt`, `*_Kanamycin_docked_bio.pdbqt`, & `*_vina_bio.log` — AutoDock Vina output logs (`exhaustiveness = 16`, `18 × 18 × 18 Å` box, `seed = 42`) and 20-mode docked pose trajectories summarized in **Main Figure 5d**, **Supplementary Table S14B**, and **Supplementary Figure S26**.

### 4. `data/`
Machine-readable summary tables (10 CSV/TSV/TXT files) feeding every revised figure and table:
- `table_s9_verified_23_candidates.tsv` → **Supplementary Table S9**
- `special_domain_pdb_tmalign.tsv` → **Supplementary Table S14A** & **Table S13**
- `genuine_docking_validation_summary.csv` & `fig5d_empirical_comparative_mmgbsa.csv` → **Supplementary Table S14B**, **Figure 5d**, **Figure S26**
- `table3_with_ligand_efficiency.csv` → **Main Table 3**, **Abstract**, **Discussion §4.5**, **Limitations §4.8**
- `st354_27genome_sensitivity.tsv` & `st354_27genome_extra15_singletons.tsv` → **Main §3.2.2**, **§4.1**, **Supplementary Table S2A**, **Figure 3a**, **Table S6**
- `pangenome_800_accumulation_curves.csv`, `panaroo_800_summary_statistics.txt`, `panaroo_400_summary_statistics.txt` → **Main §2.4**, **§3.2.2**, **Figure 1b–c**, **Supplementary Table S2A**

### 5. `scripts/`
Reproducible Python pipelines generating the minor-revision audits, statistical validations, and plots:
- `run_m2_pangenome_37366_and_fig1.py` — Panaroo `N=800` (`37,366` clusters, `<150 bp` filter) and Figure 1b–c regeneration
- `run_m3_structural_audit.py` — Local `TMalign` batch verification across all 23 candidates and domain benchmarks
- `run_m4_genuine_docking_validation.py` — Biological-assembly Vina redocking, Still-GB MM-GBSA scoring, and RDKit Heavy-Atom LE (`p = 0.257`) + Fig. 5d / Fig. S26
- `run_m5_st354_sensitivity_and_fig3a.py` — 27-genome ST354-only Panaroo sensitivity and Figure 3a (`142 + 136 = 278`) regeneration
- `regenerate_figS02_workflow_funnel.py` — Updated Supplementary Figure S2b prioritization funnel
