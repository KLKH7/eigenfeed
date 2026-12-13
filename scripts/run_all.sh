#!/bin/bash
# Reproduce every result. Run from the repository root:  bash scripts/run_all.sh
# Takes about an hour on a laptop; most of that is the rewiring experiments.
set -e
python -m scripts.download_snap
python -m scripts.task2_check_snap
python -m scripts.task3_three_ways
python -m scripts.task4_main_comparison
python -m scripts.task5_partial_views
python -m scripts.task6_approximation
python -m scripts.task7_convergence
python -m scripts.task9_spectral_error
python -m scripts.task10_rewiring
python -m scripts.task11_second_network
python -m scripts.task12_which_structure
python -m scripts.task13_corrected_shortcut
python -m scripts.task14_feed_bias
python -m scripts.task15_community_robustness
python -m scripts.task16_maths_of_implications
python -m scripts.task17_one_eigenvalue
pytest
