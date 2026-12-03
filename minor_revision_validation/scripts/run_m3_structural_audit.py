#!/usr/bin/env python3
"""
EXP_M3: Full Structural Alignment Audit & Raw TM-align Output Archival
=======================================================================
1. Runs local TMalign on all 23 ESMFold candidate structures vs. their
   verified AlphaFold DB top hits (Step6_Structure_Summary.tsv).
2. Downloads RCSB 2QOM.pdb and 3SLT.pdb, slices OAT_371 (KNGPFPPJ_04371)
   C-terminal beta-barrel domain (734-984 and 686-984), and runs TMalign.
3. Runs TMalign for GNAT_KA27 (KNGPFPPJ_02769) against 1S5K, 1V0C, 1BO4.
4. Parses raw Foldseek JSON files for all 23 candidates.
5. Verifies all PDB IDs to be cited against RCSB REST API.
6. Archives verbatim TMalign logs and master verified tables.
"""

import csv
import json
import os
import re
import subprocess
import urllib.request
import pandas as pd

MINOR_DIR = "/home/adel/Documents/02_Bioinformatics_AMR_Work/HighCPU_Pipelines_and_Simulations/AMR_Work/manuscript/Sarra_papers-main/Paper_1/Minor_revision"
AMR_DIR = "/home/adel/Documents/02_Bioinformatics_AMR_Work/HighCPU_Pipelines_and_Simulations/AMR_Work"
ESMFOLD_DIR = os.path.join(AMR_DIR, "results/Step6_Structural_Genomics/esmfold_structures")
TARGET_DIR = os.path.join(AMR_DIR, "results/Step6_Structural_Genomics/target_structures")
FOLDSEEK_DIR = os.path.join(AMR_DIR, "results/Step6_Structural_Genomics/foldseek_results")
SUMMARY_TSV = "/home/adel/Documents/02_Bioinformatics_AMR_Work/HighCPU_Pipelines_and_Simulations/reports/pipeline_steps/Step6_Structure_Summary.tsv"
PRIOR_TSV = os.path.join(AMR_DIR, "results/Step5_Novel_Candidates/prioritized_candidates.tsv")
TMALIGN_BIN = "/home/adel/miniconda3/envs/amr_env/bin/TMalign"

RAW_OUT_DIR = os.path.join(MINOR_DIR, "07_Figures_and_Data/raw_structural_outputs")
DATA_DIR = os.path.join(MINOR_DIR, "07_Figures_and_Data/data")
EXP_DIR = os.path.join(MINOR_DIR, "01_Decision_and_Checklists/Experiments_Tracking/EXP_M3_Structural_Templates_Audit")
os.makedirs(RAW_OUT_DIR, exist_ok=True)
os.makedirs(DATA_DIR, exist_ok=True)
os.makedirs(EXP_DIR, exist_ok=True)


def download_pdb(pdb_id):
    out_path = os.path.join(RAW_OUT_DIR, f"{pdb_id}.pdb")
    if not os.path.exists(out_path):
        url = f"https://files.rcsb.org/download/{pdb_id}.pdb"
        urllib.request.urlretrieve(url, out_path)
    return out_path


def extract_chain_and_res_range(pdb_in, pdb_out, chain_id=None, res_min=None, res_max=None):
    lines = []
    with open(pdb_in) as f:
        for line in f:
            if line.startswith("ATOM"):
                ch = line[21].strip()
                resnum = int(line[22:26].strip())
                if chain_id and ch != chain_id:
                    continue
                if res_min is not None and resnum < res_min:
                    continue
                if res_max is not None and resnum > res_max:
                    continue
                lines.append(line)
    lines.append("END\n")
    with open(pdb_out, "w") as f:
        f.writelines(lines)
    return pdb_out


def run_tmalign(query_pdb, target_pdb, log_path):
    res = subprocess.run([TMALIGN_BIN, query_pdb, target_pdb], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, check=True)
    with open(log_path, "w") as f:
        f.write(res.stdout)
    txt = res.stdout
    l1 = int(re.search(r"Length of Structure_1:\s*(\d+)", txt).group(1))
    l2 = int(re.search(r"Length of Structure_2:\s*(\d+)", txt).group(1))
    aln_m = re.search(r"Aligned length=\s*(\d+),\s*RMSD=\s*([\d.]+),\s*Seq_ID=n_identical/n_aligned=\s*([\d.]+)", txt)
    tm1 = float(re.search(r"TM-score=\s*([\d.]+)\s*\(normalized by length of Structure_1", txt).group(1))
    tm2 = float(re.search(r"TM-score=\s*([\d.]+)\s*\(normalized by length of Structure_2", txt).group(1))
    return {
        "q_len": l1,
        "t_len": l2,
        "aln_len": int(aln_m.group(1)),
        "rmsd": float(aln_m.group(2)),
        "seq_id": float(aln_m.group(3)),
        "tm_norm_q": tm1,
        "tm_norm_t": tm2,
    }


def parse_foldseek_top(cid):
    path = os.path.join(FOLDSEEK_DIR, f"{cid}.json")
    if not os.path.exists(path):
        return {}
    with open(path) as f:
        data = json.load(f)
    out = {}
    for res in data.get("results", []):
        db = res.get("db")
        alns = res.get("alignments", [[]])
        hits = alns[0] if alns and isinstance(alns[0], list) else alns
        if hits:
            h = hits[0]
            out[db] = {
                "target": h.get("target", ""),
                "prob": h.get("prob"),
                "eval": h.get("eval"),
                "score": h.get("score"),
                "seqId": h.get("seqId"),
                "qStart": h.get("qStartPos"),
                "qEnd": h.get("qEndPos"),
                "qLen": h.get("qLen"),
                "tStart": h.get("dbStartPos"),
                "tEnd": h.get("dbEndPos"),
                "tLen": h.get("dbLen"),
            }
    return out


def main():
    # 1. Read Step6_Structure_Summary.tsv and prioritized_candidates.tsv
    s6_df = pd.read_csv(SUMMARY_TSV, sep="\t")
    pr_df = pd.read_csv(PRIOR_TSV, sep="\t")
    # Inspect columns of pr_df
    print("prioritized_candidates.tsv cols:", list(pr_df.columns))
    pr_map = {}
    for _, r in pr_df.iterrows():
        pr_map[r.iloc[0]] = r.to_dict()

    # 2. Run TMalign on all 23 candidates vs verified AFDB targets
    rows = []
    for _, r in s6_df.iterrows():
        cid = r["Candidate_ID"]
        top_hit = r["Top_Hit_ID"]
        db = r["Database"]
        q_pdb = os.path.join(ESMFOLD_DIR, f"{cid}.pdb")
        t_pdb = os.path.join(TARGET_DIR, f"{top_hit}.pdb")
        log_path = os.path.join(RAW_OUT_DIR, f"{cid}_vs_{top_hit}_tmalign.txt")
        tm = run_tmalign(q_pdb, t_pdb, log_path)
        fs = parse_foldseek_top(cid)
        fs_db = fs.get(db, {})
        cov_q = round(tm["aln_len"] / tm["q_len"] * 100.0, 1)
        cov_t = round(tm["aln_len"] / tm["t_len"] * 100.0, 1)
        pinfo = pr_map.get(cid, {})
        rows.append({
            "Candidate_ID": cid,
            "Contig": pinfo.get("Contig", ""),
            "Length_aa": tm["q_len"],
            "GC_pct": round(float(str(pinfo.get("GC_Content", "0")).replace("%", "")), 2) if "GC_Content" in pinfo else "",
            "Foldseek_DB": db,
            "Top_Hit_ID": top_hit,
            "Target_Len_aa": tm["t_len"],
            "Target_Description": r["Target_Description"],
            "Taxonomy": r["Taxonomy"],
            "Foldseek_Prob": r["Probability"],
            "Foldseek_Evalue": r["E-Value"],
            "TMalign_Aligned_Len": tm["aln_len"],
            "TMalign_Cov_Query_pct": cov_q,
            "TMalign_Cov_Target_pct": cov_t,
            "TMalign_RMSD_A": tm["rmsd"],
            "TMalign_TM_Query": round(tm["tm_norm_q"], 4),
            "TMalign_TM_Target": round(tm["tm_norm_t"], 4),
            "Foldseek_qSpan": f"{fs_db.get('qStart')}-{fs_db.get('qEnd')}/{fs_db.get('qLen')}" if fs_db else "",
            "PDB100_Top_Hit": fs.get("pdb100", {}).get("target", "")[:80],
            "PDB100_Prob": fs.get("pdb100", {}).get("prob", ""),
            "PDB100_Eval": fs.get("pdb100", {}).get("eval", ""),
        })

    out_df = pd.DataFrame(rows)
    out_df.to_csv(os.path.join(DATA_DIR, "table_s9_verified_23_candidates.tsv"), sep="\t", index=False)
    print(f"Verified 23-candidate TMalign audit saved ({len(out_df)} rows).")

    # 3. Domain-level TMalign for OAT_371 C-terminal barrel vs PDB 2QOM and 3SLT, and GNAT_KA27 vs 1S5K, 1V0C, 1BO4
    for pdb_id in ["2QOM", "3SLT", "1S5K", "1V0C", "1BO4"]:
        download_pdb(pdb_id)

    oat_full = os.path.join(ESMFOLD_DIR, "KNGPFPPJ_04371.pdb")
    oat_734 = extract_chain_and_res_range(oat_full, os.path.join(RAW_OUT_DIR, "KNGPFPPJ_04371_barrel_734_984.pdb"), res_min=734, res_max=984)
    oat_686 = extract_chain_and_res_range(oat_full, os.path.join(RAW_OUT_DIR, "KNGPFPPJ_04371_barrel_686_984.pdb"), res_min=686, res_max=984)
    p2qom_a = extract_chain_and_res_range(os.path.join(RAW_OUT_DIR, "2QOM.pdb"), os.path.join(RAW_OUT_DIR, "2QOM_chainA.pdb"), chain_id="A")
    p3slt_a = extract_chain_and_res_range(os.path.join(RAW_OUT_DIR, "3SLT.pdb"), os.path.join(RAW_OUT_DIR, "3SLT_chainA.pdb"), chain_id="A")

    gnat_full = os.path.join(ESMFOLD_DIR, "KNGPFPPJ_02769.pdb")
    p1s5k_a = extract_chain_and_res_range(os.path.join(RAW_OUT_DIR, "1S5K.pdb"), os.path.join(RAW_OUT_DIR, "1S5K_chainA.pdb"), chain_id="A")
    p1v0c_a = extract_chain_and_res_range(os.path.join(RAW_OUT_DIR, "1V0C.pdb"), os.path.join(RAW_OUT_DIR, "1V0C_chainA.pdb"), chain_id="A")
    p1bo4_a = extract_chain_and_res_range(os.path.join(RAW_OUT_DIR, "1BO4.pdb"), os.path.join(RAW_OUT_DIR, "1BO4_chainA.pdb"), chain_id="A")

    special_checks = [
        ("OAT_371_734_984_vs_2QOM_A", oat_734, p2qom_a),
        ("OAT_371_686_984_vs_2QOM_A", oat_686, p2qom_a),
        ("OAT_371_734_984_vs_3SLT_A", oat_734, p3slt_a),
        ("OAT_371_686_984_vs_3SLT_A", oat_686, p3slt_a),
        ("OAT_371_full_vs_2QOM_A", oat_full, p2qom_a),
        ("GNAT_KA27_vs_1S5K_A", gnat_full, p1s5k_a),
        ("GNAT_KA27_vs_1V0C_A", gnat_full, p1v0c_a),
        ("GNAT_KA27_vs_1BO4_A", gnat_full, p1bo4_a),
    ]
    special_rows = []
    for label, qp, tp in special_checks:
        tm = run_tmalign(qp, tp, os.path.join(RAW_OUT_DIR, f"{label}_tmalign.txt"))
        special_rows.append({"Comparison": label, **tm})
        print(f"  {label}: aln={tm['aln_len']}, qLen={tm['q_len']}, tLen={tm['t_len']}, RMSD={tm['rmsd']:.2f}, TM_q={tm['tm_norm_q']:.4f}, TM_t={tm['tm_norm_t']:.4f}")
    pd.DataFrame(special_rows).to_csv(os.path.join(DATA_DIR, "special_domain_pdb_tmalign.tsv"), sep="\t", index=False)

    # 4. Verify all cited PDB IDs against RCSB API
    cited_pdbs = ["1V0C", "1BO4", "1S5K", "1S3Z", "2BUE", "4EVY", "2QOM", "3SLT", "1J7L"]
    rcsb_records = []
    for pdb in cited_pdbs:
        d = json.loads(urllib.request.urlopen(f"https://data.rcsb.org/rest/v1/core/entry/{pdb}", timeout=10).read().decode())
        title = d.get("struct", {}).get("title", "")
        res = d.get("rcsb_entry_info", {}).get("resolution_combined", [None])[0]
        rcsb_records.append({"PDB_ID": pdb, "Resolution_A": res, "RCSB_Title": title})
    pd.DataFrame(rcsb_records).to_csv(os.path.join(EXP_DIR, "rcsb_verified_pdbs.tsv"), sep="\t", index=False)
    print("RCSB PDB verification complete.")


if __name__ == "__main__":
    main()
