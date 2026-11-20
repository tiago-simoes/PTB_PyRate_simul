# PTB extinction-timing simulations

**Objective.** Test whether stage-level uncertainty in fossil ages can make inferred extinction rates rise before the true onset of a mass extinction, or stay high after it has ended, and whether a short pulse and a prolonged extinction event can be told apart once fossil ages are uncertain.

**Design.** We simulate synapsid-like data sets with a fixed birth–death history under two scenarios, which differ only in when extinction is elevated:

| scenario | folder | elevated extinction | μ in event bins |
|----|----|----|----|
| narrow | `Simulations_narrow/` | 251.9–250.9 Ma (1 bin; onset of the Siberian Traps) | 1.20 |
| prolonged | `Simulations_prolonged/` | 255.9–249.9 Ma (6 bins; starts 4 Myr before the Siberian Traps) | 0.28 |

Simulated fossils get age ranges drawn from the empirical synapsid age-range distribution, which is at stage/sub-stage level. Each data set is analysed with PyRate twice, with identical settings:

| treatment | occurrence ages | PyRate input |
|----|----|----|
| `stageunc` | empirical-style stage-level ranges, 10 uniform age replicates (as in `pyrate_prep.R`, `extract.ages(replicates=10)`) | `simNNN_stageunc_PyRate.py`, `-j 1..10` |
| `exact` | true ages (control: no age uncertainty) | `simNNN_exact_PyRate.py`, `-j 1` |

The truth is known, so both treatments are compared with it:

-   **Age uncertainty causes the pattern** if `stageunc` shows elevated extinction before the true onset (or after the true end) and `exact` does not.
-   **The model or the sampling causes it** if both treatments show it. The RJMCMC 1-Myr shift resolution and the Signor–Lipps effect are the likely sources.
-   **The empirical early onset and Triassic tail are unlikely to be artifacts** if neither treatment shows it.

Comparing the two scenarios under each treatment shows whether a narrow and a prolonged event leave different signatures in the inferred rates.

## Repository layout

Both scenario folders have the same structure:

```
Simulations_<scenario>/
  input_data/synapsida/   simulated data sets (sim001-sim010), true rates, settings, data-set summary
  input_data/time_bins/   Time_bins_ByStages.txt (preservation-rate bins, as in the empirical runs)
  scripts/                simulation, summary and plotting scripts
  slurm_scripts/          cluster scripts for the PyRate runs and the summary step
  outputs/synapsida/<treatment>/simNNN/pyrate_mcmc_logs/   PyRate logs (*_mcmc.log files are git-ignored)
  results/                tables and figures
```

`Simulations_narrow/input_data/empirical/` holds the empirical synapsid occurrences (`pt_synapsida_cleaned.csv`), used only for the age-range catalogue. The two folders have their own copies of the scripts; the copies differ only in their default event dates and in the extra comparison script in `Simulations_prolonged/`.

## 1. Simulation settings (`scripts/simulate_ptb_pulse.py`)

The birth–death parameters are fixed rather than taken from the empirical estimates, so that variation among data sets comes from sampling and age uncertainty:

| parameter | narrow | prolonged |
|----|----|----|
| speciation λ | 0.15 in all time bins | same |
| extinction μ | 0.10, except **1.20 in 251.9–250.9 Ma** | 0.10, except **0.28 in 255.9–249.9 Ma** |
| integrated μ over 255.9–249.9 Ma | 5 × 0.10 + 1.20 = 1.70 | 6 × 0.28 = 1.68 |
| kill fraction of the event | 1 − exp(−1.2) ≈ 0.70 of lineages alive at 251.9 Ma | 1 − exp(−0.28 × 6) ≈ 0.81 of lineages alive at 255.9 Ma |
| time span | 280–230 Ma (rates defined on 1-Myr bins aligned to 251.9) | same |
| preservation | one constant rate q = 0.93 for all bins and lineages (no heterogeneity) | same |
| lineages at 280 Ma | 26 | same |
| data-set size | 2,500–3,000 occurrences each (cap at 3,000), matching empirical occurrences | same |
| data sets | 10, each with 10 age replicates (seed 101) | same |

**Why μ = 0.28 in the prolonged scenario.** At μ = 1.2 for 6 Myr, net diversification is −1.05/Myr (expected survival e^−6.3 ≈ 0.2% of lineages). In 300 trial replicates the clade died out by 249.9 Ma in 93% of them, and none fell in the 2,500–3,000 occurrence window. μ = 0.28 = (5 × 0.10 + 1.20)/6 gives the same integrated extinction over the common 255.9–249.9 Ma window as the narrow scenario. Because λ is constant, the expected diversity loss over the window is also the same, so the two scenarios differ only in how extinction is distributed in time. 0.28 is 2.8× background, close to the empirical event/reference ratio (~2.25×).

The empirical synapsid data (`pt_synapsida_cleaned.csv`) are used for **fossil-record properties only**:

1.  **Age ranges.** Each simulated occurrence with true age *t* gets an (age_max, age_min) range from the empirical catalogue. The probability of each range is proportional to n_range / width_range, among the ranges that contain *t*. Ranges are assigned once per genus × finest stratigraphic unit. This reproduces how often occurrences of the same genus share a range: 0.76 empirically, 0.73–0.79 (narrow) and 0.75–0.81 (prolonged) in the simulations.
2.  **Preservation rate.** q = 0.93 was set once in the narrow run, so that occurrences per genus match the empirical data (6.9).
3.  **Root diversity.** The number of lineages at 280 Ma (26) was tuned in the narrow run so that data sets fall in the 2,500–3,000 occurrence window.

The prolonged run reuses q = 0.93, n0 = 26 and stick = 0 from the narrow calibration instead of re-tuning them, with the same empirical file (md5 80cad867…).

Resulting data sets (min–median–max across the 10):

| quantity | narrow | prolonged |
|---|---|---|
| genera | 373–412–425 | 353–412–434 |
| occurrences | 2,593–2,764–2,942 | 2,528–2,808–2,967 |
| lineages alive just before the event | 73–104–116 (252.0 Ma) | 72–89–114 (256.0 Ma) |
| lineages alive just after the event | 30–36–50 (250.8 Ma) | 30–41–47 (249.8 Ma) |
| occurrences (true age) in 254.9–251.9 / 251.9–250.9 / 250.9–247.9 Ma, medians | 278 / 54 / 110 | 193 / 51 / 127 |
| occurrences (true age) in 255.9–249.9 Ma | – | 307–366–415 |
| shared-range fraction | 0.73–0.79 | 0.75–0.81 (empirical 0.76) |

Per-data-set values are in `input_data/synapsida/simulated_dataset_summary_synapsida.csv`. All settings are in `settings_synapsida.json`, and the true rates are in `true_rates_synapsida.csv`, in each scenario folder.

`scripts/generate_inputs.sh` in each folder contains the exact command (seed 101) that produced `input_data/`. You don't need to re-run it. The prolonged run's log is `Simulations_prolonged/logs/generate_inputs.log` (87 tries for 10 accepted data sets; narrow: 31, which also included the calibration).

**Age-uncertainty check (narrow).** `Simulations_narrow/scripts/age_uncertainty_by_stage_sims.R` compares the mean age uncertainty (age_max − age_min) per stage between the empirical synapsid data and the simulated data sets. Outputs are in `Simulations_narrow/results/age_uncertainty/`.

## 2. PyRate runs (`slurm_scripts/`)

"Same settings as the empirical runs" means the **RJMCMC model of empirical models 2 and 3**: `-A 4 -qShift Time_bins_ByStages.txt -mG`, plus `-min_dt 1`. `-min_dt 1` is PyRate's default (rate shifts at least 1 Myr apart). The chain is 100M generations, sampled every 10,000 (10,000 samples per run). Both scenarios use identical settings; only paths and job names differ (`prol_*` jobs for the prolonged run).

| script | array | runs |
|----|----|----|
| `sim_stageunc_syn.sh` | 1–100 | 10 data sets × 10 age replicates |
| `sim_exact_syn.sh` | 1–10 | 10 data sets, true ages |
| `summarize_simulations.sh` | – | timing metrics and tables, then `-plotRJ` for every data set; in `Simulations_prolonged/` also the combined figures and the narrow-vs-prolonged comparison |

Reproducibility steps, for each scenario folder:

1.  Copy `Simulations_narrow/` and `Simulations_prolonged/` to the cluster next to `Empirical_PyRate runs/`. The summary step reads the empirical synapsid log from there, and the prolonged summary also reads `../Simulations_narrow/outputs`.
2.  Edit `SIMDIR` and `PYRATE` at the top of the three scripts, along with the `module` lines if needed. The narrow scripts still point to the folder's old name (`SIMDIR=/workdir/PTB_PyRate_simul/Simulations`).
3.  From inside the scenario folder: `mkdir -p logs`, then `sbatch slurm_scripts/sim_stageunc_syn.sh` and `sbatch slurm_scripts/sim_exact_syn.sh` (110 single-core tasks).
4.  When all tasks have finished, run `sbatch slurm_scripts/summarize_simulations.sh`.

Logs are written to `outputs/synapsida/<treatment>/simNNN/pyrate_mcmc_logs/` and results to `results/`.

## 3. Reading the results

### Timing metrics (`scripts/summarize_onset.py`)

The same metrics are computed for every simulated data set (10% burn-in, replicates pooled; `combined_*` logs skipped) and for the empirical synapsid combined log (already burnt-in, so no further burn-in). For each posterior sample:

-   The **reference rate** is the mean extinction rate over 270–260 Ma.
-   The **elevated block** is the continuous interval where μ ≥ 1.5 × reference that contains the rate maximum within the peak window (258–244 Ma for narrow, 260–244 Ma for prolonged).
-   **Lead** = older edge of the block − true onset. A positive lead means the rise starts before the true onset.
-   **Lag** = true end − younger edge of the block. A positive lag means rates stay high after the true end.
-   **Onset and end ages** (`onset_age_*`, `end_age_*`): the absolute ages of the block's edges, which compare directly across scenarios and with the empirical run.

Each data set also gets the absolute rates `precursor_mu` (3 Myr before the true onset), `peak_mu` (the true event) and `tail_mu` (3 Myr after the true end), each also reported as a ratio to the reference, and the mean μ on fixed windows (`--fixed_wins`, default 254.9–251.9, 251.9–250.9 and 250.9–247.9 Ma; truth 0.10 / 1.20 / 0.10 for narrow and 0.28 / 0.28 / 0.16 for prolonged). `lead_postmean` and `lag_postmean` apply the same rule to the posterior-mean curve.

The event dates are set with `--true_onset` and `--true_end` (narrow 251.9 / 250.9, prolonged 255.9 / 249.9; each folder's copy defaults to its own scenario). The threshold (`--factor`) and the windows (`--ref_win`, `--peak_win`) are arbitrary but applied identically everywhere. Re-running with `--factor 1.25` or `--factor 2` checks robustness.

Empirical synapsid values (model 2 combined log), relative to the narrow event:

| lead (posterior-mean curve) | median lead | P(lead ≥ 3 Myr) | lag (posterior-mean curve) | P(lag ≥ 3 Myr) | precursor μ | peak μ | tail μ | reference μ |
|----|----|----|----|----|----|----|----|----|
| 2.95 Myr | 2.90 | 0.39 | 0.25 Myr | 0.39 | 0.45 | 0.45 | 0.28 | 0.20 |

### Narrow vs prolonged comparison (`Simulations_prolonged/scripts/compare_narrow_prolonged.py`)

Combines the prolonged tables with the narrow runs and the empirical log re-scored by the same script (`results/narrow_same_metrics/`), and reports mean μ on windows that are either elevated or background in each scenario: 258.9–255.9, 255.9–251.9, 251.9–250.9, 250.9–249.9 and 249.9–246.9 Ma.

### Combined rates-through-time figures (`scripts/combine_rtt_plots.py`)

Reads each data set's `RTT_plots.r` (from PyRate `-plotRJ`) and plots speciation, extinction, net diversification and longevity through time, plus shift frequencies, with the true rates overlaid. `--width_mm 120` gives the journal (Nature) style: 120 mm wide, Arial, bold a–f panel labels, no title. The supplementary figures were made with, from each scenario folder:

```
python3 scripts/combine_rtt_plots.py --treatment exact --title 0 --width_mm 120 --png_dpi 600 \
    --formats svg png --name Figure_S10_narrow_combined_RTT_exact
```

(`stageunc` → S11 in `Simulations_narrow/`; `exact` → S12 and `stageunc` → S13 in `Simulations_prolonged/`, with the corresponding `--name`.) SVG text is written as editable Arial; the PNGs were rendered with Liberation Sans, which has Arial's metrics, because Arial was not installed on the machine that made them.

## 4. Results

### Output files

`Simulations_narrow/results/`:

-   `onset_exact/`, `onset_stageunc/`: `summarize_onset.py` tables per treatment: `onset_overview.csv` (medians across the 10 data sets), `onset_per_dataset.csv`, `onset_per_run.csv`, `rtt_extinction_summary.csv` (posterior mean and 95% HPD of the extinction rate through time) and `shift_freq.csv` (extinction-rate shifts per 1-Myr bin).
-   `combined_RTT_exact/stageunc.pdf/.png` (with title), `narrow_combined_RTT_*.png/.svg` (no title) and `Figure_S10/S11_*.png/.svg` (journal style).
-   `age_uncertainty/`: per-stage age uncertainty, empirical vs simulated.

`Simulations_prolonged/results/`:

-   `onset_exact/`, `onset_stageunc/`: as above, scored against the prolonged truth.
-   `narrow_same_metrics/`: the narrow runs plus the empirical synapsid log, re-scored with the prolonged copy of the script.
-   `comparison_narrow_vs_prolonged.csv`, `comparison_windows_per_dataset.csv` and `comparison_extinction_narrow_vs_prolonged.pdf/.png/.svg`.
-   `combined_RTT_exact/stageunc.pdf/.png`, `prolonged_combined_RTT_*.png/.svg` and `Figure_S12/S13_*.png/.svg`.

**Exact-age RTT files of the prolonged run were reconstructed.** The cluster ran `-plotRJ` only for the prolonged `stageunc` folders, and `-plotRJ` needs the git-ignored `*_mcmc.log` files for the plotting time range. The exact-age `RTT_plots.r` files were rebuilt from the `*_sp_rates.log`/`*_ex_rates.log` files with current PyRate (`-plotRJ -b 0.1 -tag _sim -grid_plot 0.5`). The range was set to root = oldest occurrence + 0.213 Myr and death = youngest occurrence − 0.112 Myr (the median offsets in the 10 narrow exact runs). Run with the true range on a narrow exact run, this reproduces the original `RTT_plots.r` exactly. With the approximated range, the rate curves were unchanged, and shift frequencies differed by ≤ 0.02 per 0.5-Myr bin. Each reconstructed file says so in its header. The timing tables are not affected: they are read from the raw rate logs.

### Summary

Medians across the 10 data sets (range in brackets). Window means are of the posterior-mean extinction rate.

| | narrow exact | prolonged exact | narrow stageunc | prolonged stageunc | empirical |
|---|---|---|---|---|---|
| true event | 251.9–250.9 | 255.9–249.9 | 251.9–250.9 | 255.9–249.9 | – |
| onset of elevated block, posterior-mean curve (Ma) | 252.43 (252.3–254.5) | 256.03 (255.75–256.8) | 254.80 (254.45–255.5) | 255.08 (254.7–255.45) | 254.85 |
| end of elevated block, posterior-mean curve (Ma) | 250.60 | 249.53 | 247.95 (unreliable) | 250.43 | 250.65 |
| μ 270–260 (background; truth 0.10) | 0.094 | 0.092 | 0.061 | 0.064 | 0.197 |
| μ 258.9–255.9 (truth narrow 0.10 / prolonged 0.10) | 0.094 | 0.104 | 0.054 | 0.062 | 0.241 |
| μ 255.9–251.9 (truth 0.10 / 0.28) | 0.154 | 0.250 | 0.190 | 0.224 | 0.403 |
| μ 251.9–250.9 (truth 1.20 / 0.28) | 0.826 | 0.249 | 0.314 | 0.225 | 0.434 |
| μ 250.9–249.9 (truth 0.10 / 0.28) | 0.150 | 0.211 | 0.179 | 0.100 | 0.289 |
| μ 249.9–246.9 (truth 0.10 / 0.10) | 0.090 | 0.118 | 0.099 | 0.082 | 0.278 |

Findings:

-   **Exact ages:** both events are recovered well. The narrow onset is within ~0.5 Myr of the truth (peak 0.83 vs 1.20 true). The prolonged onset is 256.0 vs 255.9 true, its end 249.5 vs 249.9, and its plateau 0.25 vs 0.28. The two scenarios are clearly distinct.
-   **Stage-level age uncertainty reproduces the empirical ~3-Myr early onset** from a narrow pulse, and flattens the peak to about a quarter of the true rate.
-   **It also makes the two scenarios almost indistinguishable.** Both show a rise starting ~255 Ma, a broad maximum around 254–252 Ma and a return to near background by ~250.5 Ma.
    -   The prolonged event keeps its onset roughly in place (255.1 vs 255.9) but loses its younger part: μ in 250.9–249.9 is 0.10 (truth 0.28).
    -   The difference that remains is shape. Narrow has a peak at 251.9–250.9 (0.31 vs 0.19 before it); prolonged is flat across 255.9–250.9 (0.22 vs 0.22).
-   **Empirical vs simulated shape:** the empirical curve rises at 254.85 Ma and has a near-flat plateau (0.40 in 255.9–251.9, 0.43 in 251.9–250.9). The plateau is closer to the flat prolonged profile than to the peaked narrow profile, although the empirical curve has a modest maximum at ~252 Ma. Empirical rates are about twice the simulated values throughout, because background μ is 0.20.
-   **Triassic tail:** neither scenario with stage-level ages produces elevated extinction after 249.9 Ma (0.08–0.10). The empirical value is 0.28, 1.4× its own background. The empirical Early Triassic tail is not an age-uncertainty artifact of either scenario.
-   **The block-based end/lag metric is unreliable for `stageunc`**: background μ is underestimated (0.06), so the 1.5× threshold falls below the true background. Use the absolute window rates instead.
-   **Side effects of age uncertainty, in both scenarios:**
    -   background extinction is underestimated, so mean longevities are inflated;
    -   a spurious speciation spike appears at ~259.5 Ma (base of the Wuchiapingian); the empirical synapsid run also has one there;
    -   extinction-rate shifts cluster near stage boundaries (prolonged: 254.9–253.9 Ma, near the 254.14 boundary, and 251.9–250.9 Ma). With exact ages they sit at the true event edges instead.

## 5. Notes

-   ESS can be checked with `2.Scripts/mcmc_diagnostics/`.
-   Occurrences near the edges of the time span can be assigned ranges that extend past 280 or 230 Ma, just as in the real data. Lineages alive at 230 Ma are truncated there, so the RJMCMC may show edge effects near 230 Ma. The metrics only use 278–232 Ma, and the windows of interest are far from both edges.
-   Preservation is constant in the simulations, while the empirical data have stage-specific preservation. PyRate scripts will still estimate stage-specific rates (`-qShift`) and among-lineage heterogeneity (`-mG`) to replicate conditions of the empirical analysis.
