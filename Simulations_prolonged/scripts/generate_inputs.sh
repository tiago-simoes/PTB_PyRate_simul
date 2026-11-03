#!/bin/bash
# Generates the simulated PyRate input files in Simulations_prolonged/input_data/synapsida/.
# Run from the Simulations_prolonged/ folder (needs python3 with numpy + pandas):
#     bash scripts/generate_inputs.sh            # or: OCC=/path/to/pt_synapsida_cleaned.csv bash scripts/generate_inputs.sh
# This exact command produced the input files shipped in input_data/.
#
# PROLONGED extinction event. Identical to Simulations_narrow except for the event:
#   lambda = 0.15 (all bins); mu = 0.10, except mu = 0.28 in 255.90-249.90 Ma (six 1-Myr bins)
#   0.28 = (5 x 0.10 + 1.20) / 6  -> same integrated extinction over 255.90-249.90 Ma as the narrow run
#   time span 280.00-230.00 Ma; constant preservation; 2,500-3,000 occurrences per data set
# q, n0 and stick are FIXED to the values the narrow run calibrated (settings_synapsida.json there:
# q_used = 0.93, n0_used = 26, stick_used = 0.0), so nothing is re-tuned.
# Empirical input: synapsid age ranges only (stage-level age uncertainty).
set -e
OCC="${OCC:-../Empirical_PyRate runs/1. Input data/occurence_data/pt_synapsida_cleaned.csv}"

python3 -B scripts/simulate_ptb_pulse.py --occ "$OCC" --outdir input_data \
  --n_sims 10 --n_reps 10 --seed 101 \
  --mu_peak 0.28 --peak_old 255.90 --peak_young 249.90 \
  --q 0.93 --n0 26 --stick 0
