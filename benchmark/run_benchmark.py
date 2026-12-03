"""
Runs the HDBO benchmark on any computer (laptop, workstation or a node of a cluster), without SLURM.

Every run is started exactly as in the SLURM scripts of the paper (run_MA_hdbo.slurm, run_MA_pert_hdbo.slurm,
run_c3cn_Km_selectedpathways_effivepathways.slurm): same method script, same arguments, same run id. The runs are
written to data/<model>/<method>/, where the analysis (analysis/run_analysis.py) reads them.

    python run_benchmark.py --dry-run                                    # list all paper runs, start nothing
    python run_benchmark.py --quick --models MA --methods rembo          # short test, written to test_runs/
    python run_benchmark.py --models MA --methods rembo --d 5 --seeds 123   # one paper run
    python run_benchmark.py                                              # all paper runs, one after another
    python run_benchmark.py --jobs 4 --threads 2                         # 4 runs at a time, 2 threads each

Models:   MA       Mass Action Model (dataset.xlsx)
          MA_Pert  Mass Action Model with perturbation: rate constants of CBC, RES, SUC x 1.5; only these are
                   estimated, all others fixed at their true values
          C3       Michaelis-Menten Model (C3-CN, MATLAB): K_m of the CBC, CBC transport, cytosolic sucrose,
                   photorespiration and starch; needs MATLAB and the MATLAB Engine for Python
Methods:  rembo, hesbo, alebo (embedding dimension d = 5 and 10), turbo_ei (TuRBO-1 with log-EI);
          also available, not in the paper: turbo (TuRBO-1 with Thompson sampling), sobol (random search)

Stopping and resuming: every run saves its workspace every 20 evaluations and when it is stopped (Ctrl+C), and
--resume is always passed, so running the same command again continues each run where it stopped. One run of the
paper took hours to days (see tables/compute_time_runs.csv); the full set is (3 x 2 + 1) methods x 3 models x
5 seeds = 105 runs. The working directory of every run is benchmark/ (as --chdir in SLURM), so the C3-CN MATLAB
bridge is found in benchmark/matlab_bridge.
Output of each run (the method's print-out) goes to logs/<model>_<method>[_d<d>]_seed<seed>.log.
"""
import argparse
import importlib.util
import os
import signal
import subprocess
import sys
import time

# ----------------------------------------------------------------------------------------------
# folders (relative to the repository; this file is in benchmark/ next to the method scripts)
# ----------------------------------------------------------------------------------------------
CODE_DIR = os.path.dirname(os.path.abspath(__file__))              # benchmark/: method scripts, hdbo_core.py
ROOT = os.path.dirname(CODE_DIR)
DATASET_XLSX = os.path.join(ROOT, "models", "mass_action", "dataset.xlsx")
MATLAB_MODEL_DIR = os.path.join(ROOT, "models", "michaelis_menten")    # C3_CN_*.m
OUT_ROOT = os.path.join(ROOT, "data")                              # runs: data/<model>/<method>/
TEST_ROOT = os.path.join(ROOT, "test_runs")                        # --quick: test_runs/<model>/<method>/
LOG_DIR = os.path.join(ROOT, "logs")

# ----------------------------------------------------------------------------------------------
# settings of the paper (identical to the SLURM scripts)
# ----------------------------------------------------------------------------------------------
SEEDS = (123, 246, 368, 462, 568)       # optimizer seeds: embedding, Sobol design, restarts
DIMS = (5, 10)                          # embedding dimension d of REMBO, HeSBO, ALEBO
METHODS = ("rembo", "hesbo", "alebo", "turbo_ei")
MODELS = ("MA", "MA_Pert", "C3")

BOUNDS = ["--problem-seed", "0",        # fixes the random shift of every parameter's box
          "--bound-half-width", "0.5",  # decades: boxes are one decade wide
          "--bound-shift", "0.3",       # decades: max random shift of the box centre away from the reference
          "--bound-margin", "0.1"]      # decades: the true value stays at least this far inside its box

SHARED = {"--n-init": "100",            # initial design (TuRBO: also each restart design)
          "--max-evals": "1000",        # evaluations after the initial design
          "--refit-every": "5",         # GP hyperparameters re-optimized every 5 GP-based proposals
          "--gp-max-points": "1100",    # GP training set cap ...
          "--gp-keep-best": "200",      # ... of which the 200 lowest-chi^2 points are always kept
          "--acq-restarts": "10",       # acquisition optimizer effort
          "--acq-raw-samples": "512",
          "--save-every": "20",         # save the whole workspace every 20 evaluations
          "--milestone-every": "0"}

QUICK = {"--n-init": "10", "--max-evals": "20"}                    # --quick: a short test run


def model_args(model):
    """Arguments that define the model (problem) of a run."""
    mass_action = ["--dataset-xlsx", DATASET_XLSX] + BOUNDS + [
        "--perturb-pathways", "CBC,RES,SUC",    # parameters whose name ends with these tags
        "--perturb-factor", "1.5" if model == "MA_Pert" else "1",   # true k = reference k x factor
        "--perturb-sigma", "0",                 # no extra log-normal noise
        "--perturb-seed", "0"]
    if model == "MA":
        return mass_action
    if model == "MA_Pert":
        return mass_action + ["--optimize-perturbed-only"]       # others fixed at their true values
    if model == "C3":
        return ["--model", "c3cn",
                "--matlab-model-dir", MATLAB_MODEL_DIR,
                "--c3cn-groups", "cbc_core,pr_core,cytosolic_sucrose_core,cbc_transport,starch_core",
                "--c3cn-classes", "KM",                 # Michaelis constants only
                "--c3cn-selection", "effective",        # only parameters that change the model
                "--c3cn-co2-range", "1400:80:12",       # 12 CO2 levels from 1400 to 80 ppm
                "--c3cn-time-limit", "0"] + BOUNDS      # no time limit per evaluation
    raise ValueError(f"unknown model '{model}'")


def method_args(method, d):
    """(script, arguments) of a method."""
    if method in ("rembo", "hesbo", "alebo"):
        return f"{method}.py", ["--d", str(d)]
    if method == "turbo_ei":
        return "turbo.py", ["--acqf", "ei"]
    if method == "turbo":
        return "turbo.py", []
    if method == "sobol":
        return "sobol_search.py", []
    raise ValueError(f"unknown method '{method}'")


def build_runs(models, methods, dims, seeds, quick):
    """One entry per run: name, command, log file."""
    shared = {**SHARED, **(QUICK if quick else {})}
    runs = []
    for model in models:
        for method in methods:
            for d in (dims if method in ("rembo", "hesbo", "alebo") else [None]):
                for seed in seeds:
                    script, extra = method_args(method, d)
                    out_dir = os.path.join(TEST_ROOT if quick else OUT_ROOT, model, method)
                    cmd = ([sys.executable, "-u", os.path.join(CODE_DIR, script)] + model_args(model)
                           + ["--seed", str(seed)] + [x for kv in shared.items() for x in kv]
                           + ["--out-dir", out_dir, "--resume"] + extra)
                    name = ("test_" if quick else "") + f"{model}_{method}" + (f"_d{d}" if d else "") + f"_seed{seed}"
                    runs.append({"name": name, "cmd": cmd, "out_dir": out_dir,
                                 "log": os.path.join(LOG_DIR, name + ".log")})
    return runs


# ----------------------------------------------------------------------------------------------
# running
# ----------------------------------------------------------------------------------------------
def _start(run, threads):
    """Starts one run in the background (working directory = benchmark/, as --chdir in SLURM)."""
    os.makedirs(run["out_dir"], exist_ok=True)
    os.makedirs(LOG_DIR, exist_ok=True)
    env = dict(os.environ)
    for var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                "SLURM_CPUS_PER_TASK"):               # torch takes its thread count from SLURM_CPUS_PER_TASK
        env[var] = str(threads)
    log = open(run["log"], "a")
    log.write(f"\n===== started {time.ctime()} =====\n{' '.join(run['cmd'])}\n\n")
    log.flush()
    # POSIX: own process group, so Ctrl+C reaches only this script, which then sends SIGTERM once (as SLURM).
    # Windows: Ctrl+C reaches the runs directly; each saves and exits.
    proc = subprocess.Popen(run["cmd"], cwd=CODE_DIR, env=env, stdout=log, stderr=subprocess.STDOUT,
                            start_new_session=(os.name == "posix"))
    return {"run": run, "proc": proc, "log": log, "t0": time.time()}


def _finish(job, interrupted=False):
    job["log"].close()
    h, m = divmod(int(time.time() - job["t0"]) // 60, 60)
    code = job["proc"].returncode
    if interrupted:
        status = "stopped and saved" if code == 0 else f"stopped (exit code {code}, see {job['run']['log']})"
    else:
        status = "finished" if code == 0 else f"failed (exit code {code}, see {job['run']['log']})"
    print(f"[{time.strftime('%H:%M')}] {job['run']['name']} {status} after {h}h {m:02d}m", flush=True)


def run_all(runs, jobs, threads):
    """Runs the list, `jobs` at a time. Ctrl+C: every running run saves its workspace and stops; start the same
    command again to continue."""
    queue, running = list(runs), []
    try:
        while queue or running:
            while queue and len(running) < jobs:
                job = _start(queue.pop(0), threads)
                running.append(job)
                print(f"[{time.strftime('%H:%M')}] {job['run']['name']} started", flush=True)
            for job in [j for j in running if j["proc"].poll() is not None]:
                running.remove(job)
                _finish(job)
            time.sleep(2)
    except KeyboardInterrupt:
        print("\nStopping: every running run saves its workspace first ...", flush=True)
        for job in running:
            if os.name == "posix" and job["proc"].poll() is None:
                job["proc"].send_signal(signal.SIGTERM)
        for job in running:
            job["proc"].wait()
            _finish(job, interrupted=True)
        print(f"Stopped; {len(queue)} run(s) not started. Run the same command again to continue.")
        sys.exit(1)


def _has_matlab():
    """True if the MATLAB Engine for Python is installed (needed for the Michaelis-Menten Model)."""
    try:
        return importlib.util.find_spec("matlab.engine") is not None
    except ModuleNotFoundError:
        return False


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--models", nargs="+", choices=MODELS, default=list(MODELS))
    ap.add_argument("--methods", nargs="+", choices=METHODS + ("turbo", "sobol"), default=list(METHODS))
    ap.add_argument("--d", nargs="+", type=int, default=list(DIMS),
                    help="embedding dimension(s) of REMBO, HeSBO, ALEBO")
    ap.add_argument("--seeds", nargs="+", type=int, default=list(SEEDS))
    ap.add_argument("--jobs", type=int, default=1, help="runs at the same time")
    ap.add_argument("--threads", type=int, default=4, help="CPU threads per run (the paper: 4)")
    ap.add_argument("--quick", action="store_true",
                    help="short test: 10 initial points + 20 evaluations, written to test_runs/ (not data/)")
    ap.add_argument("--dry-run", action="store_true", help="print the commands, start nothing")
    a = ap.parse_args()

    runs = build_runs(a.models, a.methods, a.d, a.seeds, a.quick)
    if a.dry_run:
        for r in runs:
            print(f"{r['name']}:\n  {' '.join(r['cmd'])}\n")
        print(f"{len(runs)} run(s)")
        return
    if "C3" in a.models:
        if not _has_matlab():
            sys.exit("The Michaelis-Menten Model (C3) needs MATLAB and the MATLAB Engine for Python "
                     "(import matlab.engine failed). Install it, or leave C3 out with --models MA MA_Pert.")
    print(f"{len(runs)} run(s), {a.jobs} at a time, {a.threads} thread(s) each", flush=True)
    run_all(runs, max(1, a.jobs), a.threads)


if __name__ == "__main__":
    main()
