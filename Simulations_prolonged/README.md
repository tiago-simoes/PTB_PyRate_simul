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
