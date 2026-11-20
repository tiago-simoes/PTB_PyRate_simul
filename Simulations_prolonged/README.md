# PTB simulations – prolonged extinction event (`Simulations_prolonged/`)

Companion to `../Simulations_narrow/`. Same protocol, same PyRate settings and same fossil-record
properties; only the timing of the elevated extinction differs. This lets the narrow and the prolonged
patterns be compared with each other under both exact and stage-level-uncertain ages.

| scenario | elevated extinction | μ in event bins | integrated μ over 255.90–249.90 Ma |
|---|---|---|---|
| narrow (`Simulations_narrow`) | 251.90–250.90 Ma (1 bin) | 1.20 | 5 × 0.10 + 1.20 = 1.70 |
| **prolonged (this folder)** | **255.90–249.90 Ma (6 bins)** | **0.28** | 6 × 0.28 = 1.68 |

**Why μ = 0.28 and not 1.2.** At μ = 1.2 for 6 Myr, net diversification is −1.05/Myr (expected survival
e^−6.3 ≈ 0.2% of lineages). In 300 trial replicates the clade died out by 249.9 Ma in 93% of them, and none
fell in the 2,500–3,000 occurrence window. μ = 0.28 = (5 × 0.10 + 1.20)/6 gives the same integrated
extinction hazard over the common 255.90–249.90 window as the narrow scenario. Because λ is constant, the
expected diversity loss over the window is also the same. The two scenarios differ only in how the
extinction is distributed in time. 0.28 is 2.8× background, close to the empirical event/reference ratio
(~2.25×).

The event starts 4 Myr before the Siberian Traps onset (251.90) and ends 2 Myr after it.

## 1. Simulation settings

Same as narrow: λ = 0.15; background μ = 0.10; 280.00–230.00 Ma on 1-Myr bins aligned to 251.90; constant
preservation; 10 data sets × 10 age replicates; seed 101; same empirical age-range catalogue
(`pt_synapsida_cleaned.csv`, md5 80cad867…, identical to the narrow run's file). **q = 0.93, n0 = 26 and
stick = 0 are fixed to the values calibrated in the narrow run**, not re-tuned.

`input_data/synapsida/true_rates_synapsida.csv` has exactly the same bins as the example
`true_rates_synapsida_prolonged.csv` in this folder, with μ = 0.28 instead of 1.2 in 255.90–249.90.
Command: `scripts/generate_inputs.sh` (log in `logs/generate_inputs.log`). 87 tries for 10 accepted data sets
(narrow: 31 tries, which also included the calibration step).

Resulting data sets (min–median–max across the 10; per-data-set values in
`input_data/synapsida/simulated_dataset_summary_synapsida.csv`):

| quantity | prolonged | narrow |
|---|---|---|
| genera | 353–412–434 | 373–412–425 |
| occurrences | 2,528–2,808–2,967 | 2,593–2,764–2,942 |
| lineages alive just before the event | 72–89–114 (256.00 Ma) | 73–104–116 (252.00 Ma) |
| lineages alive just after the event | 30–41–47 (249.80 Ma) | 30–36–50 (250.80 Ma) |
| lineages alive at 245 Ma | 40–53–66 | ~49 (median of 300 feasibility trials) |
| occurrences (true age) in 255.90–249.90 | 307–366–415 | – |
| occurrences in 254.90–251.90 / 251.90–250.90 / 250.90–247.90 | 193 / 51 / 127 (medians) | 278 / 54 / 110 (medians) |
| shared-range fraction | 0.75–0.81 | 0.73–0.79 (empirical 0.76) |

## 2. PyRate runs (`slurm_scripts/`)

Identical to narrow (`-A 4 -qShift Time_bins_ByStages.txt -mG -min_dt 1`, 100M generations, sampled every
10,000). Only paths and job names changed (`SIMDIR=/workdir/PTB_PyRate_simul/Simulations_prolonged`, jobs
`prol_*`).

1. Copy `Simulations_prolonged/` to the cluster next to `Simulations_narrow/` and `Empirical_PyRate runs/`.
2. From inside `Simulations_prolonged/`: `mkdir -p logs`, then `sbatch slurm_scripts/sim_stageunc_syn.sh` and
   `sbatch slurm_scripts/sim_exact_syn.sh` (110 single-core tasks).
3. When all tasks have finished: `sbatch slurm_scripts/summarize_simulations.sh`.

## 3. Reading the results

`scripts/summarize_onset.py` now defaults to the prolonged truth (`--true_onset 255.90 --true_end 249.90`,
`--peak_win 260 244`), so lead, lag, precursor, peak and tail are measured relative to the true event edges.
Added for the narrow-vs-prolonged comparison:

* `onset_age_*` and `end_age_*`: absolute ages of the elevated block's edges (per sample median and
  posterior-mean curve). These compare directly across scenarios and with the empirical run.
* `mu_254.90-251.90`, `mu_251.90-250.90`, `mu_250.90-247.90`: mean μ on the narrow run's fixed windows
  (`--fixed_wins`). Truth for prolonged: 0.28 / 0.28 / 0.16 (the last window is 1 Myr at 0.28 + 2 Myr at 0.10); for narrow: 0.10 / 1.20 / 0.10.

`summarize_simulations.sh` also re-summarizes `../Simulations_narrow/outputs` with this same script into
`results/narrow_same_metrics/`, so both scenarios are scored by identical code. With the narrow-run truth
arguments it reproduces the narrow `onset_overview.csv` exactly (checked on the narrow logs).
Fixed-window values differ slightly from the narrow run's precursor/peak/tail (e.g. exact precursor
0.164 vs 0.151) because the fixed windows use only grid points strictly inside each window.

`scripts/combine_rtt_plots.py` defaults to the prolonged event (shading 255.90–249.90, axis 262–240 Ma) and
now runs as the last step of `summarize_simulations.sh`, after `-plotRJ`.

## 4. Results (18 Nov 2026)

All files are in `results/`, in the same layout as `../Simulations_narrow/results/`:

* `combined_RTT_exact.pdf/.png`, `combined_RTT_stageunc.pdf/.png`: speciation, extinction, net
  diversification and longevity through time, plus shift frequencies (from each data set's `RTT_plots.r`).
  Publication versions without the title (captions go in the figure legend), as PNG and editable-text SVG:
  `prolonged_combined_RTT_exact/stageunc.png/.svg` here and `narrow_combined_RTT_exact/stageunc.png/.svg` in
  `../Simulations_narrow/results/` (`combine_rtt_plots.py --prefix <scenario>_ --formats png svg --title 0`).
* `onset_exact/`, `onset_stageunc/`: `summarize_onset.py` tables per treatment (prolonged truth,
  10% burn-in, replicates pooled; `combined_*` logs skipped).
* `narrow_same_metrics/`: the narrow runs plus the empirical synapsid log (model 2 combined), re-scored
  with this same script.
* `comparison_narrow_vs_prolonged.csv`, `comparison_windows_per_dataset.csv`,
  `comparison_extinction_narrow_vs_prolonged.pdf/.png/.svg`: made by `scripts/compare_narrow_prolonged.py`.

**Exact-age RTT files were reconstructed.** The cluster ran `-plotRJ` only for the `stageunc` folders.
The `*_mcmc.log` files are git-ignored, and `-plotRJ` reads them for the plotting time range only. So the
exact-age `RTT_plots.r` files were rebuilt from the synced `*_sp_rates.log`/`*_ex_rates.log` with current
PyRate (`-plotRJ -b 0.1 -tag _sim -grid_plot 0.5`). The range was set to root = oldest occurrence + 0.213 Myr
and death = youngest occurrence − 0.112 Myr (the median offsets in the 10 narrow exact runs). Run with the
true range on a narrow exact run, this reproduces the original `RTT_plots.r` exactly. With the
approximated range, the rate curves were unchanged, and shift frequencies differed by ≤ 0.02 per 0.5-Myr bin.
Each reconstructed file says so in its header. The timing tables are not affected: they are read from the
raw rate logs.

Medians across the 10 data sets (range in brackets). Window means are of the posterior-mean extinction rate.

| | narrow exact | prolonged exact | narrow stageunc | prolonged stageunc | empirical |
|---|---|---|---|---|---|
| true event | 251.90–250.90 | 255.90–249.90 | 251.90–250.90 | 255.90–249.90 | – |
| onset of elevated block, posterior-mean curve (Ma) | 252.43 (252.3–254.5) | 256.03 (255.75–256.8) | 254.80 (254.45–255.5) | 255.08 (254.7–255.45) | 254.85 |
| end of elevated block, posterior-mean curve (Ma) | 250.60 | 249.53 | 247.95 (unreliable) | 250.43 | 250.65 |
| μ 270–260 (background; truth 0.10) | 0.094 | 0.092 | 0.061 | 0.064 | 0.197 |
| μ 258.90–255.90 (truth 0.10 / 0.10) | 0.094 | 0.104 | 0.054 | 0.062 | 0.241 |
| μ 255.90–251.90 (truth 0.10 / 0.28) | 0.154 | 0.250 | 0.190 | 0.224 | 0.403 |
| μ 251.90–250.90 (truth 1.20 / 0.28) | 0.826 | 0.249 | 0.314 | 0.225 | 0.434 |
| μ 250.90–249.90 (truth 0.10 / 0.28) | 0.150 | 0.211 | 0.179 | 0.100 | 0.289 |
| μ 249.90–246.90 (truth 0.10 / 0.10) | 0.090 | 0.118 | 0.099 | 0.082 | 0.278 |

Findings:

* **Exact ages:** the prolonged event is recovered well. Onset 256.0 vs 255.9 true; end 249.5 vs 249.9.
  The plateau is 0.25 vs 0.28 true. The two scenarios are clearly distinct.
* **Stage-level age uncertainty makes the two scenarios almost indistinguishable.** Both show a rise starting
  ~255 Ma, a broad maximum around 254–252 Ma and a return to near background by ~250.5 Ma.
  * The narrow pulse is smeared ~3 Myr earlier, as found before.
  * The prolonged event is recovered with its onset roughly in place (255.1 vs 255.9). Its younger part is
    lost: μ in 250.90–249.90 is 0.10 (truth 0.28), and rates are back at background before 250 Ma.
  * The difference that remains is shape. Narrow has a peak at 251.9–250.9 (0.31 vs 0.19 before it).
    Prolonged is flat across 255.9–250.9 (0.22 vs 0.22).
* **Empirical vs simulated shape:** the empirical curve rises at 254.85 Ma and has a near-flat plateau
  (0.40 in 255.9–251.9, 0.43 in 251.9–250.9). The plateau is closer to the flat prolonged/stageunc profile
  than to the peaked narrow/stageunc profile, although the empirical curve has a modest maximum at
  ~252 Ma. Empirical rates are about twice the simulated values throughout, because background μ is 0.20.
* **Triassic tail:** neither scenario with stage-level ages produces elevated extinction after 249.9 Ma
  (0.08–0.10, below the true 0.10). The empirical value is 0.28, 1.4× its own background. The empirical
  Early Triassic tail is not an age-uncertainty artifact of either scenario.
* **Same side effects as narrow under age uncertainty:**
  * background μ is underestimated (0.06);
  * a spurious speciation spike appears at ~259.5 Ma (base of the Wuchiapingian);
  * extinction-rate shifts cluster in 254.9–253.9 Ma (0.59 shifts per sample; near the 254.14 stage boundary)
    and 251.9–250.9 Ma (0.47). With exact ages they sit at the true edges instead: 256.9–255.9 (0.53)
    and 250.9–249.9 (0.40).
