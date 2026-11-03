#!/bin/bash
#SBATCH --job-name=sim_summary
#SBATCH --mem-per-cpu=8G
#SBATCH --time=03:00:00
#SBATCH --output=/workdir/PTB_PyRate_simul/Simulations/logs/sim_summary_%j.out
#SBATCH --error=/workdir/PTB_PyRate_simul/Simulations/logs/sim_summary_%j.err

# Run after sim_stageunc_syn.sh and sim_exact_syn.sh have finished.
# Submit from the Simulations/ folder:  sbatch slurm_scripts/summarize_simulations.sh
# (or run interactively: bash slurm_scripts/summarize_simulations.sh)

SIMDIR=/workdir/PTB_PyRate_simul/Simulations
PYRATE=/workdir/PyRate/PyRate.py
EMP="$SIMDIR/../Empirical_PyRate runs/3.Outputs/2. Syn_Rep(Terr)_1Myr_RJMCMC_NoPred/synapsida/combined_10_ex_rates.log"
BURNIN=0.1

cd $SIMDIR
module purge
module load python/3.12.7
source ~/pyrate_env/bin/activate

# 1) onset / end metrics, RTT tables, comparison figure (simulations vs truth vs empirical)
EMP_ARGS=()
if [ -f "$EMP" ]; then EMP_ARGS=(--empirical "synapsida=$EMP"); else echo "empirical log not found: $EMP"; fi
python scripts/summarize_onset.py --sim_root outputs --truth_root input_data --outdir results \
  --burnin $BURNIN "${EMP_ARGS[@]}"

# 2) optional: standard PyRate RTT plots for every simulated data set (as for the empirical runs)
for d in outputs/*/*/sim*/pyrate_mcmc_logs; do
  python $PYRATE -plotRJ $d -b $BURNIN -tag _sim -grid_plot 0.5 || echo "plotRJ failed for $d"
done
