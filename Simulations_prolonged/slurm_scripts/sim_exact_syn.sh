#!/bin/bash
#SBATCH --job-name=prol_exact_syn         # Job name
#SBATCH --array=1-10                      # 10 simulated data sets, true (exact) occurrence ages
#SBATCH --mem-per-cpu=180MB
#SBATCH --time=3-00:00:00                 # 100M generations
#SBATCH --mail-type=end
#SBATCH --mail-user=sw8569@princeton.edu
#SBATCH --output=/workdir/PTB_PyRate_simul/Simulations_prolonged/logs/prol_exact_syn_%A_%a.out
#SBATCH --error=/workdir/PTB_PyRate_simul/Simulations_prolonged/logs/prol_exact_syn_%A_%a.err
#SBATCH --no-requeue

# ---------------------------------------------------------------------------
# PTB null simulations, PROLONGED event (mu = 0.28, 255.90-249.90 Ma) - EXACT AGES control treatment
# Same simulated data sets as sim_stageunc_syn.sh, but each occurrence keeps its true
# age. Separates the effect of age uncertainty from that of incomplete sampling and of
# the RJMCMC model itself (its 1-Myr shift resolution). Same PyRate settings.
# Submit from the Simulations_prolonged/ folder:  mkdir -p logs && sbatch slurm_scripts/sim_exact_syn.sh
# ---------------------------------------------------------------------------

# >>> EDIT THESE TWO PATHS FOR YOUR CLUSTER <<<
SIMDIR=/workdir/PTB_PyRate_simul/Simulations_prolonged
PYRATE=/workdir/PyRate/PyRate.py

NGEN=100000000
SAMP=10000
CLADE=synapsida

SIMTAG=$(printf "sim%03d" $SLURM_ARRAY_TASK_ID)

cd $SIMDIR
module purge
module load python/3.12.7
source ~/pyrate_env/bin/activate

INPUT=input_data/$CLADE/$SIMTAG/${SIMTAG}_exact_PyRate.py
WD=outputs/$CLADE/exact/$SIMTAG
mkdir -p $WD

python $PYRATE $INPUT \
 -A 4 -qShift input_data/time_bins/Time_bins_ByStages.txt -mG -min_dt 1 \
 -n $NGEN -s $SAMP -p 1000000 -wd $WD -out _sim -j 1
