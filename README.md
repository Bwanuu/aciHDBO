# aciHDBO
Evaluating high-dimensional Bayesian optimization for parameterization of large-scale photosynthesis models


We evaluated high-dimensional Bayesian optimization approaches for estimating
the kinetic parameters of photosynthesis models from A/Ci curves using two large-scale photosynthesis models:


- Mass Action Model: Schwahn et al. (2016). Observability of plant metabolic networks is reflected in the
  correlation of metabolic profiles. *Plant Physiology*. https://doi.org/10.1104/pp.16.00900
- Michaelis–Menten Model: Zhao et al. (2021). Potential metabolic mechanisms for inhibited chloroplast nitrogen assimilation under high CO2 *Plant Physiology*. https://doi.org/10.1093/plphys/kiab345

The target A/Ci curves are synthetic and noise-free. They are simulated from known (true) parameter values at 12
CO2 levels, so every estimate can be compared with the truth.

## Repository layout

```
├── models/
│   ├── mass_action/         dataset.xlsx: the Mass Action Model
│   └── michaelis_menten/    C3_CN_*.m: the Michaelis–Menten Model (MATLAB)
├── framework/               the optimizers, run_framework.py (starts the runs) and one README per method
├── analysis/                reads the runs and makes every figure and table of the paper
├── data/                    the runs (not in git; download from Zenodo, see data/README.md)
└── results/
    ├── tables/              every table of the analysis (CSV), the source data of the figures
    └── figures/             every figure (PDF and PNG)
```

The workflow is: `models/` → `framework/run_framework.py` → `data/` → `analysis/run_analysis.py` → `results/`.

## Results

### 1. Optimizations 

```
cd framework
pip install -r requirements.txt
python run_framework.py --dry-run                                              # list the 105 runs of the paper
python run_framework.py --quick --models MA --methods rembo --d 5 --seeds 123  # 20-evaluation test (test_runs/)
python run_framework.py --models MA --methods rembo --d 5 --seeds 123          # one run of the paper
python run_framework.py --jobs 4 --threads 2                                   # all runs, 4 at a time
```

- **Interrupting:** every run saves its workspace every 20 evaluations and when stopped with Ctrl+C. Running the
  same command again continues where it stopped.
- **Output:** the runs are written to `data/<model>/<method>/`, where the analysis reads them. The print-out of
  each run goes to `logs/`.
- **Compute:** in the paper, every run used 4 CPU threads and up to 20 GB of memory on an HPC cluster, one job per
  run. A single run took hours to days, depending on method and model; `results/tables/compute_time_runs.csv`
  has the times.
- **MATLAB:** the Michaelis–Menten Model needs MATLAB R2023b and the MATLAB Engine for Python. Without them, only
  the two Mass Action models can be rerun (`--models MA MA_Pert`).
- **Platform:** the runs were made on Linux.


### 2. Plotting Figures and tables 

Run:

   ```
   cd analysis
   pip install -r requirements.txt
   python run_analysis.py
   ```

The tables are written to `results/tables/` and the figures to `results/figures/`. See `analysis/README.md`.

## Settings

These settings are identical for every method and model.

All settings are set in `framework/run_framework.py`.

## Requirements

Python 3.10 or newer (tested with 3.11), with separate requirements for the two steps:

- `framework/requirements.txt`: PyTorch, GPyTorch, BoTorch, NumPy, SciPy, pandas, openpyxl. The Michaelis–Menten
  Model also needs MATLAB R2023b and the MATLAB Engine for Python.
- `analysis/requirements.txt`: NumPy, pandas, SciPy, Matplotlib.


