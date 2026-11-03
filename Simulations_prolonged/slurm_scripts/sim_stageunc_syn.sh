#!/bin/bash
#SBATCH --job-name=prol_stageunc_syn      # Job name
#SBATCH --array=1-100                     # 10 simulated data sets x 10 age-randomised replicates
#SBATCH --mem-per-cpu=180MB               # Memory per CPU core
#SBATCH --time=3-00:00:00                 # 100M generations
#SBATCH --mail-type=end,fail
#SBATCH --mail-user=sw8569@princeton.edu
#SBATCH --output=/workdir/PTB_PyRate_simul/Simulations_prolonged/logs/prol_stageunc_syn_%A_%a.out
#SBATCH --error=/workdir/PTB_PyRate_simul/Simulations_prolonged/logs/prol_stageunc_syn_%A_%a.err
#SBATCH --no-requeue

# ---------------------------------------------------------------------------
# PTB null simulations, PROLONGED event (mu = 0.28, 255.90-249.90 Ma) - STAGE-LEVEL AGES treatment
# Each array task = one simulated data set (SIM) x one age-randomised replicate (REP),
# as in the empirical runs (-j 1..10 on the 10 replicates of the input file).
# PyRate model = empirical RJMCMC runs (models 2 and 3):
#   -A 4 (RJMCMC) -qShift Time_bins_ByStages.txt -mG ; -min_dt 1 is PyRate's default
#   (rate shifts >= 1 Myr apart), written out explicitly.
# Chain: 100M generations, sampled every 10,000 (empirical: 200M, every 1,000).
# Submit from the Simulations_prolonged/ folder:  mkdir -p logs && sbatch slurm_scripts/sim_stageunc_syn.sh
# ---------------------------------------------------------------------------

# >>> EDIT THESE TWO PATHS FOR YOUR CLUSTER <<<
SIMDIR=/workdir/PTB_PyRate_simul/Simulations_prolonged   # this repo, copied to the cluster
PYRATE=/workdir/PyRate/PyRate.py                  # PyRate (same version as empirical runs)

NGEN=100000000
SAMP=10000
CLADE=synapsida
N_REPS=10

SIM=$(( (SLURM_ARRAY_TASK_ID - 1) / N_REPS + 1 ))
REP=$(( (SLURM_ARRAY_TASK_ID - 1) % N_REPS + 1 ))
SIMTAG=$(printf "sim%03d" $SIM)

cd $SIMDIR
module purge
module load python/3.12.7
source ~/pyrate_env/bin/activate
# (on the /workdir cluster instead: module load python/3.12.7; source ~/pyrate_env/bin/activate)

INPUT=input_data/$CLADE/$SIMTAG/${SIMTAG}_stageunc_PyRate.py
WD=outputs/$CLADE/stageunc/$SIMTAG
mkdir -p $WD

python $PYRATE $INPUT \
 -A 4 -qShift input_data/time_bins/Time_bins_ByStages.txt -mG -min_dt 1 \
 -n $NGEN -s $SAMP -p 1000000 -wd $WD -out _sim -j $REP
