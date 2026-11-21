# MATH UN2015 Group 12: when a minority view looks like the majority

Group project for Linear Algebra & Probability (Columbia, Fall 2026).
We model browsing as a random walk on a friendship network and ask how network
structure and feed design make a view held by few accounts fill most of what is seen.

## The model

| Symbol | Meaning |
|---|---|
| `A`, `d_i` | symmetric adjacency matrix (mutual friendships) and degrees |
| `w_j = d_j^beta` | popularity weight; `beta >= 0` is the popularity boost |
| `s_i = sum_k A_ik w_k` | total weight of `i`'s friends |
| `P_ij = A_ij w_j / s_i` | feed: the walker moves from `i` to friend `j` |
| `G = alpha P + (1-alpha)/n J` | with probability `1-alpha` jump to a random account |
| `pi` | stationary distribution, `pi G = pi`; exact formula `pi_i ∝ w_i s_i` when `alpha = 1` |
| apparent share | sum of `pi` over the accounts holding a view |
| `p*` | smallest fraction of best-connected accounts whose apparent share passes 50% |
| local measure | share of users for whom more than 50% of friends hold the view |

## Layout

```
src/        model code, one short function per quantity
  networks.py   load SNAP, build the simulated network, six-account example
  model.py      P, G, and pi four ways (exact, linear solve, power iteration, simulated walk)
  measures.py   apparent share, p*, local majority, the approximation
scripts/    one script per experiment (they write into results/)
tests/      pytest checks
results/    CSV tables, figures/, and SUMMARY.md
reports/    the written project update (LaTeX + PDF)
data/raw/   downloaded data (not committed)
```

## Reproduce everything

Needs Python 3.10 or newer. Run every command from the repository root.

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
bash scripts/run_all.sh
```

`run_all.sh` downloads the data, runs each experiment in order and then the tests.
It takes a few minutes. To run one step at a time:

| Command | What it does | Output |
|---|---|---|
| `python scripts/update_analysis.py` | original analysis from the project update (simulated network) | printed |
| `python -m scripts.download_snap` | downloads the SNAP ego-Facebook edge list | `data/raw/` |
| `python -m scripts.task2_check_snap` | checks 4,039 nodes, 88,234 edges, connected | `results/network_stats.csv` |
| `python -m scripts.task3_three_ways` | pi by linear solve, power iteration and one long walk | `results/three_ways.csv`, `results/walk_length.csv` |
| `python -m scripts.task4_main_comparison` | alpha x beta grid on both networks | `results/main_comparison.csv`, `results/local_majority.csv`, heatmaps |
| `python -m scripts.task5_partial_views` | views only partly tied to connectedness (q from 0 to 1) | `results/partial_views.csv`, figure |
| `python -m scripts.task6_approximation` | approximation error and second eigenvalue | `results/approximation.csv`, `results/eigenvalues.csv`, figures |
| `python -m scripts.task7_convergence` | power-iteration error against k | `results/convergence.csv`, `results/convergence_summary.csv`, figure |
| `pytest` | all the checks | |

All random seeds are fixed inside the scripts, so reruns give the same numbers.
The simulated network is Barabási–Albert with `n = 4039`, `m = 22`, `seed = 1`.

## Data

SNAP ego-Facebook: J. McAuley and J. Leskovec, "Learning to Discover Social Circles in
Ego Networks", NIPS 2012. https://snap.stanford.edu/data/ego-Facebook.html

## Results

See [results/SUMMARY.md](results/SUMMARY.md).
