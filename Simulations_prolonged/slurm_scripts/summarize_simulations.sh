#!/bin/bash
#SBATCH --job-name=prol_summary
#SBATCH --mem-per-cpu=8G
#SBATCH --time=03:00:00
#SBATCH --output=/workdir/PTB_PyRate_simul/Simulations_prolonged/logs/prol_summary_%j.out
#SBATCH --error=/workdir/PTB_PyRate_simul/Simulations_prolonged/logs/prol_summary_%j.err

# Run after sim_stageunc_syn.sh and sim_exact_syn.sh have finished.
# Submit from the Simulations_prolonged/ folder:  sbatch slurm_scripts/summarize_simulations.sh
# (or run interactively: bash slurm_scripts/summarize_simulations.sh)

SIMDIR=/workdir/PTB_PyRate_simul/Simulations_prolonged
PYRATE=/workdir/PyRate/PyRate.py
EMP="$SIMDIR/../Empirical_PyRate runs/3.Outputs/2. Syn_Rep(Terr)_1Myr_RJMCMC_NoPred/synapsida/combined_10_ex_rates.log"
BURNIN=0.1

cd $SIMDIR
module purge
module load python/3.12.7
source ~/pyrate_env/bin/activate

# 1) onset / end metrics (PROLONGED truth), RTT tables, comparison figure (simulations vs truth vs empirical)
EMP_ARGS=()
if [ -f "$EMP" ]; then EMP_ARGS=(--empirical "synapsida=$EMP"); else echo "empirical log not found: $EMP"; fi
#    truth: mu = 0.28 in 255.90-249.90 Ma (defaults of this summarize_onset.py)
python scripts/summarize_onset.py --sim_root outputs --truth_root input_data --outdir results \
  --burnin $BURNIN --true_onset 255.90 --true_end 249.90 --peak_win 260 244 "${EMP_ARGS[@]}"

# 1b) re-summarize the NARROW runs with this same script, so that the fixed-window rates
#     (mu_254.90-251.90, mu_251.90-250.90, mu_250.90-247.90) of both scenarios come from identical code
NARROW=$SIMDIR/../Simulations_narrow
if [ -d "$NARROW/outputs" ]; then
  python scripts/summarize_onset.py --sim_root "$NARROW/outputs" --truth_root "$NARROW/input_data" \
    --outdir results/narrow_same_metrics --burnin $BURNIN --true_onset 251.90 --true_end 250.90 \
    --peak_win 258 244 --plot 0
fi

# 2) optional: standard PyRate RTT plots for every simulated data set (as for the empirical runs)
for d in outputs/*/*/sim*/pyrate_mcmc_logs; do
  python $PYRATE -plotRJ $d -b $BURNIN -tag _sim -grid_plot 0.5 || echo "plotRJ failed for $d"
done

# 3) combined RTT panels (needs the RTT_plots.r files from step 2) (speciation, extinction, net, longevity, shift frequencies) per treatment
for T in exact stageunc; do
  python scripts/combine_rtt_plots.py --root outputs/synapsida --treatment $T \
    --truth input_data/synapsida/true_rates_synapsida.csv --outdir results || echo "combine_rtt_plots failed for $T"
done

# 4) narrow vs prolonged comparison table and figure (needs results/onset_exact, results/onset_stageunc
#    and results/narrow_same_metrics; on 18 Nov 2026 these were produced by running step 1 separately per
#    treatment, with --plot 0, and step 1b with --empirical)
python scripts/compare_narrow_prolonged.py
