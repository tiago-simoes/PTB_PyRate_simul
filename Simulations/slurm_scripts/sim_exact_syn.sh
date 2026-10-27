#!/bin/bash
#SBATCH --job-name=sim_exact_syn          # Job name
#SBATCH --array=1-10                      # 10 simulated data sets, true (exact) occurrence ages
#SBATCH --mem-per-cpu=500MB
#SBATCH --time=4-00:00:00                 # 100M generations
#SBATCH --mail-type=end,fail
#SBATCH --mail-user=simoes@princeton.edu
#SBATCH --output=logs/sim_exact_syn_%A_%a.out
#SBATCH --error=logs/sim_exact_syn_%A_%a.err
#SBATCH --no-requeue

# ---------------------------------------------------------------------------
# PTB null simulations - EXACT AGES control treatment
# Same simulated data sets as sim_stageunc_syn.sh, but each occurrence keeps its true
# age. Separates the effect of age uncertainty from that of incomplete sampling and of
# the RJMCMC model itself (its 1-Myr shift resolution). Same PyRate settings.
# Submit from the Simulations/ folder:  mkdir -p logs && sbatch slurm_scripts/sim_exact_syn.sh
# ---------------------------------------------------------------------------

# >>> EDIT THESE TWO PATHS FOR YOUR CLUSTER <<<
SIMDIR=/scratch/gpfs/$USER/pyrate_simulations/Simulations
PYRATE=/scratch/gpfs/$USER/PyRate/PyRate.py

NGEN=100000000
SAMP=10000
CLADE=synapsida

SIMTAG=$(printf "sim%03d" $SLURM_ARRAY_TASK_ID)

cd $SIMDIR
module purge
module load anaconda3/2024.2

INPUT=input_data/$CLADE/$SIMTAG/${SIMTAG}_exact_PyRate.py
WD=outputs/$CLADE/exact/$SIMTAG
mkdir -p $WD

python $PYRATE $INPUT \
 -A 4 -qShift input_data/time_bins/Time_bins_ByStages.txt -mG -min_dt 1 \
 -n $NGEN -s $SAMP -p 1000000 -wd $WD -out _sim -j 1
