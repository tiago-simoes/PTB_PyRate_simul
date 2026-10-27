# PTB extinction-timing simulations (response to reviewers)

**Question.** Can stage-level uncertainty in fossil ages make inferred extinction rates rise before the true onset of a mass extinction, or stay high after it has ended? In the empirical synapsid RJMCMC run, elevated extinction starts about 3 Myr before 251.90 Ma and continues into the Early Triassic.

**Design.** We simulate synapsid-like data sets with a fixed birth–death history in which extinction is high only in 251.9–250.9 Ma (the onset of the Siberian Traps). Simulated fossils get age ranges drawn from the empirical synapsid age-range distribution, which is at stage/sub-stage level. Each data set is analysed with PyRate twice, with identical settings:

| treatment | occurrence ages | PyRate input |
|----|----|----|
| `stageunc` | empirical-style stage-level ranges, 10 uniform age replicates (as in `pyrate_prep.R`, `extract.ages(replicates=10)`) | `simNNN_stageunc_PyRate.py`, `-j 1..10` |
| `exact` | true ages (control: no age uncertainty) | `simNNN_exact_PyRate.py`, `-j 1` |

The truth is known, so both treatments are compared with it:

-   **Age uncertainty causes the pattern** if `stageunc` shows elevated extinction before 251.90 Ma (or after 250.90 Ma) and `exact` does not.
-   **The model or the sampling causes it** if both treatments show it. The RJMCMC 1-Myr shift resolution and the Signor–Lipps effect are the likely sources.
-   **The empirical early onset and Triassic tail are unlikely to be artifacts** if neither treatment shows it.

## 1. Simulation settings (`scripts/simulate_ptb_pulse.py`)

The birth–death parameters are fixed rather than taken from the empirical estimates, so that variation among data sets comes from sampling and age uncertainty:

| parameter | value |
|----|----|
| speciation λ | 0.15 in all time bins |
| extinction μ | 0.10 in all time bins, except **1.2 in 251.9–250.9 Ma** |
| kill fraction of the peak | 1 − exp(−1.2) ≈ 0.70 of lineages alive at 251.9 Ma |
| time span | 280–230 Ma (rates defined on 1-Myr bins aligned to 251.9) |
| preservation | one constant rate q for all bins and lineages (no heterogeneity) |
| data-set size | 2,500–3,000 occurrences each (cap at 3,000), matching empirical occurences |
| data sets | 10, each with 10 age replicates |

The empirical synapsid data (`pt_synapsida_cleaned.csv`) are used for **fossil-record properties only**:

1.  **Age ranges.** Each simulated occurrence with true age *t* gets an (age_max, age_min) range from the empirical catalogue. The probability of each range is proportional to n_range / width_range, among the ranges that contain *t*. Ranges are assigned once per genus × finest stratigraphic unit. This reproduces how often occurrences of the same genus share a range: 0.76 empirically and 0.73–0.79 in the simulations.
2.  **Preservation rate.** q = 0.93 was set once, so that occurrences per genus match the empirical data (6.9).
3.  **Root diversity.** The number of lineages at 280 Ma (26) was tuned so that data sets fall in the 2,500–3,000 occurrence window.

The resulting data sets contain about 370–425 genera, 2,590–2,940 occurrences and roughly 100 lineages alive at 252 Ma. By true age, 202–342 occurrences fall in the 3 Myr before the onset, 48–73 in the peak bin and 88–151 in the 3 Myr after it. Per-data-set values are in `input_data/synapsida/simulated_dataset_summary_synapsida.csv`. All settings are in `settings_synapsida.json`, and the true rates are in `true_rates_synapsida.csv`.

`scripts/generate_inputs.sh` contains the exact command (seed 101) that produced `input_data/`. You don't need to re-run it.

## 2. PyRate runs (`slurm_scripts/`)

"Same settings as the empirical runs" means the **RJMCMC model of empirical models 2 and 3**: `-A 4 -qShift Time_bins_ByStages.txt -mG`, plus `-min_dt 1`. `-min_dt 1` is PyRate's default (rate shifts at least 1 Myr apart). The chain is 100M generations, sampled every 10,000 (10,000 samples per run).

| script | array | runs |
|----|----|----|
| `sim_stageunc_syn.sh` | 1–100 | 10 data sets × 10 age replicates |
| `sim_exact_syn.sh` | 1–10 | 10 data sets, true ages |
| `summarize_simulations.sh` | – | timing metrics, tables, figure, optional `-plotRJ` |

Reproducibility steps:

1.  Copy `Simulations/` to the cluster next to `Empirical_PyRate runs/`. The summary step reads the empirical synapsid log from there.
2.  Edit `SIMDIR` and `PYRATE` at the top of the three scripts, along with the `module` lines if needed.
3.  From inside `Simulations/`: `mkdir -p logs`, then `sbatch slurm_scripts/sim_stageunc_syn.sh` and `sbatch slurm_scripts/sim_exact_syn.sh` (110 single-core tasks).
4.  When all tasks have finished, run `sbatch slurm_scripts/summarize_simulations.sh`.

Logs are written to `outputs/synapsida/<treatment>/simNNN/pyrate_mcmc_logs/` and results to `results/`.

## 3. Reading the results (`scripts/summarize_onset.py`)

The same metrics are computed for every simulated data set (10% burn-in, replicates pooled) and for the empirical synapsid combined log. For each posterior sample:

-   The **reference rate** is the mean extinction rate over 270–260 Ma.
-   The **elevated block** is the continuous interval where μ ≥ 1.5 × reference that contains the rate maximum within 258–244 Ma.
-   **Lead** = older edge of the block − 251.9. A positive lead means the rise starts before the true onset.
-   **Lag** = 250.9 − younger edge of the block. A positive lag means rates stay high after the true end.

Each data set also gets the absolute rates `precursor_mu` (254.9–251.9 Ma, truth 0.10), `peak_mu` (251.9–250.9, truth 1.2) and `tail_mu` (250.9–247.9, truth 0.1). Each is also reported as a ratio to the reference. `lead_postmean` and `lag_postmean` apply the same rule to the posterior-mean curve.

Empirical synapsid values (model 2 combined log) on these metrics:

| lead (posterior-mean curve) | median lead | P(lead ≥ 3 Myr) | lag (posterior-mean curve) | P(lag ≥ 3 Myr) | precursor μ | peak μ | tail μ | reference μ |
|----|----|----|----|----|----|----|----|----|
| 2.95 Myr | 2.90 | 0.39 | 0.25 Myr | 0.39 | 0.45 | 0.45 | 0.28 | 0.20 |

Outputs in `results/`:

-   `onset_overview.csv`: per treatment, medians across the 10 data sets.
-   `onset_per_dataset.csv` and `onset_per_run.csv`: the empirical row is included in the per-data-set table.
-   `rtt_extinction_summary.csv`: posterior mean and 95% HPD of the extinction rate through time.
-   `shift_freq.csv`: posterior number of extinction-rate shifts per 1-Myr bin.
-   `extinction_rtt_synapsida.pdf`: simulated curves, truth and the empirical curve.

The threshold (`--factor`) and the windows (`--ref_win`, `--peak_win`) are arbitrary but applied identically everywhere. Re-running with `--factor 1.25` or `--factor 2` checks robustness.

## 4. Notes

-   Check ESS with `2.Scripts/mcmc_diagnostics/`.
-   Occurrences near the edges of the time span can be assigned ranges that extend past 280 or 230 Ma, just as in the real data. Lineages alive at 230 Ma are truncated there, so the RJMCMC may show edge effects near 230 Ma. The metrics only use 278–232 Ma, and the windows of interest are far from both edges.
-   Preservation is constant in the simulations, while the empirical data have stage-specific preservation. PyRate still estimates stage-specific rates (`-qShift`) and among-lineage heterogeneity (`-mG`), exactly as in the empirical analysis.
