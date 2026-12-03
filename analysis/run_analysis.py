"""
Runs the complete analysis: every figure (folder figures/, PDF and PNG) and every table (folder tables/, CSV).

    python run_analysis.py

Set the run folders in config.py first. Each block below can also be run on its own (e.g. in a notebook) after
the loading block.
"""
import matplotlib

matplotlib.use("Agg")                                              # save figures without a display

import config                                                      # noqa: E402
from common import load_runs, split_seed                           # noqa: E402
from data_loading import load_all                                  # noqa: E402
from parameter_groups import analyse_patterns, find_c3_parameter_table, pathways_from_c3cn_table  # noqa: E402
from convergence import add_times, plot_convergence_cost           # noqa: E402
from group_overview import plot_group_overview                     # noqa: E402
from group_heatmap import group_shares, plot_group_heatmap         # noqa: E402
from fit_quality import acceptable_fits, fit_tables                # noqa: E402
from aci_curves import plot_aci_curves, plot_target_curves         # noqa: E402
from perturbation import (perturbation_groups, plot_shift, plot_shift_by_group, shift_analysis,  # noqa: E402
                          shift_by_group)
from correlation import spearman_top_sets                          # noqa: E402


def main():
    # ------------------------------------------------------------------------------------------
    # 1. Load the runs
    # ------------------------------------------------------------------------------------------
    METHOD_DATA, all_results = load_all(config.run_files(), top_n=config.TOP_N, first_n=config.FIRST_N)
    runs = load_runs(METHOD_DATA, models=["MA", "MA_Pert", "C3"])

    # ------------------------------------------------------------------------------------------
    # 2. Convergence and computational cost
    #    figures/convergence_cost; tables/convergence_evaluations, convergence_time, compute_time_runs,
    #    compute_time_summary
    # ------------------------------------------------------------------------------------------
    plot_convergence_cost(add_times(runs, METHOD_DATA), models=("MA", "C3"))

    # ------------------------------------------------------------------------------------------
    # 3. Fit quality of the near-optimal sets
    #    tables/fit_runs, fit_summary, acceptable_fits
    # ------------------------------------------------------------------------------------------
    fit_tables(runs, METHOD_DATA, n_top=config.TOP_N)
    acceptable_fits(runs, METHOD_DATA, n_top=config.TOP_N)

    # ------------------------------------------------------------------------------------------
    # 4. A/Ci curves
    #    figures/aci_curves_<model>, target_aci_curves; tables/aci_curves, target_aci_curves
    # ------------------------------------------------------------------------------------------
    plot_aci_curves(runs, METHOD_DATA, n_top=config.TOP_N)
    plot_target_curves(METHOD_DATA)

    # ------------------------------------------------------------------------------------------
    # 5. Parameter groups (Recovered, Precise but biased, Broad, Multimodal)
    #    tables/parameter_groups_<mass_action|michaelis_menten>_<per_parameter|group_counts|subgroup_counts|settings>
    # ------------------------------------------------------------------------------------------
    settings = dict(deviation=config.DEVIATION, narrow_width=config.NARROW_WIDTH, interval=config.INTERVAL)
    c3_runs = {k: v for k, v in all_results.items() if split_seed(k)[0].endswith("_C3")}
    ma_runs = {k: v for k, v in all_results.items() if k not in c3_runs}            # MA and MA_Pert
    c3_table = config.C3_PARAMETER_TABLE or find_c3_parameter_table(config.RUN_DIRS["C3"])
    pat_ma = analyse_patterns(ma_runs, METHOD_DATA, name="mass_action", **settings)
    pat_c3 = analyse_patterns(c3_runs, METHOD_DATA, name="michaelis_menten",
                              pathway_of=pathways_from_c3cn_table(c3_table), **settings)
    pats = [pat_ma, pat_c3]

    # Group overview: illustration of the groups and parameters per group
    #    figures/group_overview; tables/group_overview_counts
    plot_group_overview(pats, models=("MA", "C3"))

    # Group heat maps (one box per parameter and run)
    #    figures + tables group_heatmap_MA_C3_b, group_heatmap_MA_C3_calvin_benson_cycle_b_vertical,
    #    group_heatmap_MA_MA_Pert_b; tables/group_shares_per_method, group_shares_summary
    tables = plot_group_heatmap(pats, option="b", merge=config.PATHWAY_MERGE)                # all pathways
    plot_group_heatmap(pats, "Calvin-Benson cycle", option="b", merge=config.PATHWAY_MERGE, label="vertical",
                       font=17)                                                            # one pathway
    plot_group_heatmap(pats, option="b", models=("MA", "MA_Pert"))                         # before / after
    group_shares(tables)

    # ------------------------------------------------------------------------------------------
    # 6. Perturbation: Mass Action Model before and after (CBC, RES, SUC x 1.5)
    #    tables/perturbation_groups, perturbation_shift, shift_by_group_before, shift_by_group_after;
    #    figures/perturbation_shift, shift_by_group_before, shift_by_group_after
    # ------------------------------------------------------------------------------------------
    shift = dict(threshold=config.SHIFT_THRESHOLD, deviation=config.DEVIATION, n_top=config.TOP_N)
    perturbation_groups(pat_ma)                                    # groups before (A) and after (B)
    plot_shift(shift_analysis(runs, METHOD_DATA, **shift))         # all perturbed parameters: table + figure
    before = shift_by_group(runs, METHOD_DATA, pat_ma, reference="before", **shift)
    after = shift_by_group(runs, METHOD_DATA, pat_ma, reference="after", **shift)
    plot_shift_by_group([before, after])                           # per group: one 2 x 2 figure each

    # ------------------------------------------------------------------------------------------
    # 7. Spearman correlation between true values and the near-optimal sets
    #    tables/spearman_runs, spearman_summary, spearman_ranges
    # ------------------------------------------------------------------------------------------
    spearman_top_sets(runs, METHOD_DATA, models=("MA", "C3"), n_top=config.TOP_N)


if __name__ == "__main__":
    main()
