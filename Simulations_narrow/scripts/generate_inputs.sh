#!/bin/bash
# Generates the simulated PyRate input files in Simulations/input_data/synapsida/.
# Run from the Simulations/ folder (needs python3 with numpy + pandas):
#     bash scripts/generate_inputs.sh
# This exact command produced the input files shipped in input_data/.
#
# Fixed birth-death model (defaults of simulate_ptb_pulse.py):
#   lambda = 0.15 (all bins); mu = 0.10, except mu = 1.20 in 251.90-250.90 Ma
#   time span 280.00-230.00 Ma; constant preservation; 2,500-3,000 occurrences per data set
# Empirical input: synapsid age ranges only (stage-level age uncertainty).
set -e
OCC="../Empirical_PyRate runs/1. Input data/occurence_data/pt_synapsida_cleaned.csv"

python3 scripts/simulate_ptb_pulse.py --occ "$OCC" --outdir input_data \
  --n_sims 10 --n_reps 10 --seed 101
