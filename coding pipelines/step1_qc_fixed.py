"""
===============================================================================
step1_qc_fixed.py
===============================================================================
Approach 3 — Panel-Specific Reference Normalization Pipeline (.xlsx Input)
===============================================================================
"""

import os
import glob
import re
import warnings
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
from matplotlib.colors import Normalize
from scipy.stats import ttest_ind
from scipy.cluster.hierarchy import linkage, leaves_list
from scipy.spatial.distance import pdist

warnings.filterwarnings("ignore")

# =============================================================================
# CONFIGURATION & DIRECTORY ROUTING
# =============================================================================

PROJECT_ROOT  = "/mnt/yang_lab/bdr95/ctf_melanoma/cdc1_practice_project"
RAW_FIXED_DIR = os.path.join(PROJECT_ROOT, "Raw_Data_Fixed")

CLEANED_DIR   = os.path.join(PROJECT_ROOT, "data", "cleaned_fixed")
NORM_DIR      = os.path.join(PROJECT_ROOT, "data", "normalized_A3_fixed")
RESULTS_DIR   = os.path.join(PROJECT_ROOT, "data", "results_A3_fixed")
PLOTS_DIR     = os.path.join(PROJECT_ROOT, "PlotsApproach3_Fixed")
NORM_SUMMARY  = os.path.join(PROJECT_ROOT, "data", "normalization_summary_A3_fixed.csv")

for d in [CLEANED_DIR, NORM_DIR, RESULTS_DIR, PLOTS_DIR]:
    os.makedirs(d, exist_ok=True)

REFERENCE_GENES = {
    "P1": ["RNU1A1", "RNU5G", "U6 snRNA"],
    "P2": ["UniSP3"],
}

ALL_REFS = set(g for genes in REFERENCE_GENES.values() for g in genes)

CQ_MAX = {
    "P1": 35.0,
    "P2": 36.0,
}

LOG2FC_THRESH = 1.0
P_THRESH      = 0.05
TOP_LABEL_N   = 5
HEATMAP_TOP_N = 30

REF_REGEX = r"^(?:RNU|U6|UniSP|UniSp)"
PANELS = ["P1", "P2"]

SAMPLES = {
    "P1": [
        "CD103_Unstim_P1_R1", "CD103_Unstim_P1_R2",
        "CD103_Stim_P1_R1",   "CD103_Stim_P1_R2",
        "CD172_Unstim_P1_R1", "CD172_Unstim_P1_R2",
        "CD172_Stim_P1_R1",   "CD172_Stim_P1_R2",
    ],
    "P2": [
        "CD103_Unstim_P2_R1", "CD103_Unstim_P2_R2",
        "CD103_Stim_P2_R1",   "CD103_Stim_P2_R2",
        "CD172_Unstim_P2_R1", "CD172_Unstim_P2_R2",
        "CD172_Stim_P2_R1",   "CD172_Stim_P2_R2",
    ],
}

COMPARISONS = [
    "CD103_Unstim_vs_CD172_Unstim",
    "CD103_Stim_vs_CD172_Stim",
    "CD103_Unstim_vs_CD103_Stim",
    "CD172_Unstim_vs_CD172_Stim",
]

COMP_LABELS = {
    "CD103_Unstim_vs_CD172_Unstim": "cDC1 vs cDC2  |  Unstimulated",
    "CD103_Stim_vs_CD172_Stim":     "cDC1 vs cDC2  |  Stimulated",
    "CD103_Unstim_vs_CD103_Stim":   "cDC1  |  Unstim vs Stim",
    "CD172_Unstim_vs_CD172_Stim":   "cDC2  |  Unstim vs Stim",
}

COL_COLORS_HEX = {
    "cDC1 Unstim": "#4c72b0",
    "cDC1 Stim":   "#dd8452",
    "cDC2 Unstim": "#55a868",
    "cDC2 Stim":   "#c44e52",
}

NORM_LABEL = {
    "P1": "RNU1A1 + RNU5G + U6 snRNA  (CQ_MAX=35.0)",
    "P2": "UniSP3  (CQ_MAX=36.0)",
}


def _sample_group(sample_key):
    cell = "cDC1" if sample_key.startswith("CD103") else "cDC2"
    cond = "Stim" if ("Stim" in sample_key and "Unstim" not in sample_key) else "Unstim"
    return f"{cell} {cond}"


# =============================================================================
# STEP 1: PARSE EXCEL (.XLSX) FILES FROM Raw_Data_Fixed
# =============================================================================

print("=" * 65)
print("STEP 1  Parsing Excel (.xlsx) raw files from Raw_Data_Fixed")
print("=" * 65)

excel_files = glob.glob(os.path.join(RAW_FIXED_DIR, "*.xlsx"))

if not excel_files:
    print(f"[ERROR] No .xlsx files found in {RAW_FIXED_DIR}!")
else:
    for raw_path in excel_files:
        fname = os.path.basename(raw_path)
        if fname.startswith("."):
            continue
        
        # Enhanced cell type parsing (handles CD103, CD172, CD1/2, CD1_2)
        if "CD103" in fname:
            cell = "CD103"
        elif any(pat in fname for pat in ["CD172", "CD1/2", "CD1_2"]):
            cell = "CD172"
        else:
            cell = None

        cond = "Unstim" if re.search(r"UnStim|Unstim", fname, re.IGNORECASE) else ("Stim" if "Stim" in fname else None)
        
        if re.search(r"Panel-II|Panel2|Panel_2", fname, re.IGNORECASE):
            panel = "P2"
        elif re.search(r"Panel-I|Panel1|Panel_1", fname, re.IGNORECASE):
            panel = "P1"
        else:
            panel = None
            
        rep = "R1" if re.search(r"rep1|R1", fname, re.IGNORECASE) else ("R2" if re.search(r"rep2|R2", fname, re.IGNORECASE) else None)

        if not all([cell, cond, panel, rep]):
            print(f"  [SKIP] Could not parse metadata from filename: {fname}")
            continue

        std_key = f"{cell}_{cond}_{panel}_{rep}"

        try:
            # Row index 1 (Excel row 2) is the header row
            df_raw = pd.read_excel(raw_path, header=1, engine="openpyxl")
            df_raw.columns = [str(c).strip() for c in df_raw.columns]

            rename_dict = {}
            for col in df_raw.columns:
                col_lower = col.lower()
                if col_lower in ["target name", "mirna", "mirna_id", "gene", "mirna id"]:
                    rename_dict[col] = "miRNA ID"
                elif col_lower in ["ct", "cp", "cq_value", "cq", "cq (post ic)"]:
                    rename_dict[col] = "Cq"
                elif col_lower in ["qc pass", "qc_pass", "qc"]:
                    rename_dict[col] = "QC_pass"

            df_raw.rename(columns=rename_dict, inplace=True)
            
            # --- FIX FOR DUPLICATE Cq COLUMNS ---
            df_raw = df_raw.loc[:, ~df_raw.columns.duplicated(keep='first')]

            if "miRNA ID" not in df_raw.columns:
                print(f"  [ERROR] 'miRNA ID' column missing in {fname}")
                continue

            if "Cq" in df_raw.columns:
                df_raw["Cq"] = pd.to_numeric(df_raw["Cq"], errors="coerce")

            if "QC_pass" not in df_raw.columns:
                df_raw["QC_pass"] = True

            out_cleaned = os.path.join(CLEANED_DIR, f"{std_key}_cleaned.csv")
            df_raw.to_csv(out_cleaned, index=False)
            print(f"  Processed: {fname[:45]:45s} → {std_key}_cleaned.csv")

        except Exception as e:
            print(f"  [ERROR] Failed to read {fname}: {e}")

print()

# =============================================================================
