"""
Settings of the analysis: where the benchmark runs are, which runs to load, and the analysis thresholds.

Edit RUN_DIRS (and, if needed, C3_PARAMETER_TABLE) before running run_analysis.py. Everything else can stay.
"""
import os

# ----------------------------------------------------------------------------------------------
# where the benchmark runs are (one folder per model)
# ----------------------------------------------------------------------------------------------
# Perturbed and unperturbed Mass Action runs have the same run ids, so they must sit in different folders.
RUN_DIRS = {
    "MA": "../data/MA",                 # Mass Action Model
    "MA_Pert": ../data/MA_Pert",   # Mass Action Model with perturbation (CBC, RES, SUC x 1.5)
    "C3": "../data/C3",            # Michaelis-Menten Model (C3-CN)
}

# Optimizer seeds (one run per method, model and seed)
SEEDS = ("123", "246", "368", "462", "568")

# Method key -> (sub-folder, start of the run id). Keys: method + embedding dimension; turbo1 = TuRBO-1 (LogEI)
METHODS = {
    "rembo5": ("rembo", "rembo_kx_d5"),
    "rembo10": ("rembo", "rembo_kx_d10"),
    "hesbo5": ("hesbo", "hesbo_d5"),
    "hesbo10": ("hesbo", "hesbo_d10"),
    "alebo5": ("alebo", "alebo_d5"),
    "alebo10": ("alebo", "alebo_d10"),
    "turbo1": ("turbo_ei", "turbo1_ei"),
}

# End of the run file name per model (after "_seed<seed>")
RUN_SUFFIX = {
    "MA": "_ps0_latest.pkl",
    "MA_Pert": "_ps0_pertonly_latest.pkl",
    "C3": "_ps0_c3cn_cbc-pr-cytosolicsucrose-cbctransport-starch_KM_eff_latest.pkl",
}

# Pathway groups of the Michaelis-Menten parameters: a <run-id>_parameters.csv written by a C3-CN run.
# None = the first one found under RUN_DIRS["C3"].
C3_PARAMETER_TABLE = None

# ----------------------------------------------------------------------------------------------
# analysis settings
# ----------------------------------------------------------------------------------------------
TOP_N = 50            # near-optimal sets per run: the TOP_N lowest-chi^2 evaluations after the initial design
FIRST_N = 1000        # optimizer evaluations considered per run (after the initial design)
DEVIATION = 0.10      # "within 10 %": 0.9 <= k / k_true <= 1.1
NARROW_WIDTH = 0.50   # narrow = central interval at most this fraction of the search box (decades)
INTERVAL = (10, 90)   # central interval of the near-optimal sets (percentiles)
SHIFT_THRESHOLD = 0.10  # perturbation: right shift if the estimate increases by at least 10 %

# Pathways shown together in the group heat map ({combined name: [Mass Action tags / Michaelis-Menten groups]})
PATHWAY_MERGE = {
    "Calvin-Benson cycle": ["cbc_core", "cbc_transport"],
    "Thioredoxin redox-regulation": ["TRX", "CP12"],
    "Sucrose": ["cytosolic_sucrose_core"],
    "Photorespiration": ["pr_core"],
    "Starch": ["starch_core"],
}

# ----------------------------------------------------------------------------------------------
# output folders
# ----------------------------------------------------------------------------------------------
TABLE_DIR = "tables"      # every table, as CSV
FIGURE_DIR = "figures"    # every figure, as PDF and PNG


def run_files():
    """{run key: file path} for every method, model and seed, e.g. "rembo5_MA_Pert_123" ->
    ".../rembo/rembo_kx_d5_seed123_ps0_pertonly_latest.pkl". The analysis reads the .npz twin of each file if
    it exists (see data_loading.load_run)."""
    files = {}
    for model, folder in RUN_DIRS.items():
        for method, (sub, stem) in METHODS.items():
            for seed in SEEDS:
                files[f"{method}_{model}_{seed}"] = os.path.join(folder, sub, f"{stem}_seed{seed}{RUN_SUFFIX[model]}")
    return files
