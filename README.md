# stationary-illusion

**How a view held by 5% of accounts can fill half of what everyone sees.**

Browsing a social feed is modelled as a random walk on a friendship network. The
long-run fraction of time the walker spends at each account, the stationary
distribution π, is "what gets seen". A view's *apparent share* is the π-mass of
the accounts that hold it, and it can be far larger than the fraction of accounts
that actually hold it.

![p* heatmaps](results/figures/heatmap_p_star.png)

*p\* is the smallest fraction of best-connected accounts whose view passes 50% of
what is seen. Left: the real SNAP Facebook network. Right: a simulated network of
the same size.*

## What we found

| | SNAP Facebook | Simulated |
|---|---|---|
| Apparent share of a view held by the best-connected 20% (feed only) | **57%** | 45% |
| Same, with a strong popularity boost (β = 1) | **90%** | 78% |
| Accounts needed to fill half the feed (β = 1) | **4.6%** | 3.1% |
| Same view after 5% random exposure (β = 0) | 39% | 43% |
| Apparent share of a view held by a *random* 20% | 20% | 20% |

- **Structure alone inflates well-connected views, never random ones.**
- **A popularity boost in the feed makes it much worse.** With β = 1, under 5% of
  accounts fill half of what is seen.
- **A little random exposure is a strong antidote on real networks.** Real friend
  circles trap the walker (second eigenvalue 0.9992 against 0.295 simulated), so a
  random jump rarely leads back to the global hubs.
- **The textbook shortcut `p[αr + (1 − α)]` breaks on real data.** It is accurate to
  0.1 points on the simulated network and off by 17 points on SNAP. We give an exact
  eigenvalue formula for the error: on SNAP, 6 of 4,039 eigenvalues carry 65% of it.
- **Friend circles protect.** Rewire SNAP so every account keeps its number of
  friends but the circles dissolve, and the same 20% view jumps from 35% to 52% of
  what is seen (α = 0.85). Degrees alone do not determine visibility.

![rewiring](results/figures/rewiring.png)

Full numbers and caveats: [results/SUMMARY.md](results/SUMMARY.md). How this sits next to
recent research: [RELATED_WORK.md](RELATED_WORK.md).

## The model

| Symbol | Meaning |
|---|---|
| `A`, `d_i` | symmetric adjacency matrix (mutual friendships) and degrees |
| `w_j = d_j^β` | popularity weight; `β ≥ 0` is the feed's popularity boost |
| `s_i = Σ_k A_ik w_k` | total weight of `i`'s friends |
| `P_ij = A_ij w_j / s_i` | feed: the walker moves from `i` to friend `j` |
| `G = αP + (1−α)/n · J` | with probability `1−α`, jump to a uniformly random account |
| `π` | stationary distribution, `πG = π`; exactly `π_i ∝ w_i s_i` when `α = 1` |

Three quantities are measured for a view:

- **apparent share**: sum of π over the accounts holding it
- **p\***: smallest fraction of best-connected accounts whose apparent share passes 50%
- **local measure**: share of users for whom more than half of their friends hold it

## Quick start

Needs Python 3.10 or newer. Run everything from the repository root.

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
bash scripts/run_all.sh
```

`run_all.sh` downloads the data, runs every experiment and then the tests. It takes
a few minutes and rewrites everything in `results/`.

## Use it on your own question

```python
from src import networks, model, measures

A, deg = networks.load_network("snap")          # or "simulated"
pi = model.stationary(A, deg, beta=0.5, alpha=0.85)

order = measures.connectedness_order(deg)       # best-connected first
top20 = order[: int(0.2 * deg.size)]

print(measures.apparent_share(pi, top20))       # 0.466: a 20% view looks like 47%
print(measures.p_star(pi, order))               # 0.220: 22% of accounts fill half the feed
```

π is available four ways, which all agree: `stationary_exact` (formula, α = 1),
`stationary_solve` (sparse linear system), `stationary_power` (power iteration)
and `stationary_walk` (one long simulated walk).

## Experiments

| Command | Question | Output in `results/` |
|---|---|---|
| `python -m scripts.download_snap` | get the data | `data/raw/` (not committed) |
| `python -m scripts.task2_check_snap` | is SNAP 4,039 nodes, 88,234 edges, connected? | `network_stats.csv` |
| `python -m scripts.task3_three_ways` | do three ways of computing π agree? | `three_ways.csv`, `walk_length.csv` |
| `python -m scripts.task4_main_comparison` | how do α and β change apparent share and p\*? | `main_comparison.csv`, `local_majority.csv`, heatmaps |
| `python -m scripts.task5_partial_views` | what if views are only partly tied to connectedness? | `partial_views.csv`, figure |
| `python -m scripts.task6_approximation` | when does the shortcut formula work? | `approximation.csv`, `eigenvalues.csv`, figure |
| `python -m scripts.task7_convergence` | how fast does power iteration converge? | `convergence.csv`, `convergence_summary.csv`, figure |
| `python -m scripts.task9_spectral_error` | which eigenvalues cause the approximation error? | `spectral_error.csv`, `spectral_error_bands.csv`, `k_step_approximation.csv`, figure |
| `python -m scripts.task10_rewiring` | is it the friend circles or the degrees? | `rewiring.csv`, figure |
| `python scripts/update_analysis.py` | original analysis from the project update | printed |
| `pytest` | 68 checks, including a six-account example solvable by hand | |

All random seeds are fixed, so reruns give the same numbers. The simulated network
is Barabási–Albert with `n = 4039`, `m = 22`, `seed = 1`.

<details>
<summary>More figures</summary>

**Why the shortcut fails on real data.** Middle panel: after a random jump, the
simulated network reaches its long-run mix in one step; SNAP has not reached it
after 60.

![approximation](results/figures/approximation.png)

**Views only partly tied to connectedness.**

![partial views](results/figures/partial_views.png)

**Power-iteration convergence.**

![convergence](results/figures/convergence.png)

</details>

## Layout

```
src/        model code, one short function per quantity
  networks.py   load SNAP, build the simulated network, six-account example
  model.py      P, G, eigenvalues, and π four ways
  measures.py   apparent share, p*, local majority, the approximation
scripts/    one script per experiment
tests/      pytest checks
results/    CSV tables, figures/ and SUMMARY.md
reports/    the written project update (LaTeX + PDF)
```

## Limits

This is a model, not a measurement of any real platform. It uses one real network
(a 2012 Facebook sample) and one simulated one, assigns views by degree or at
random rather than from opinion data, and assumes the feed weight `d^β`. It says
what network structure and feed design *can* do to visibility, not what people
come to believe.

## Background

- K. Lerman, X. Yan, X.-Z. Wu, "The 'Majority Illusion' in Social Networks", PLoS ONE 11(2), 2016.
- S. Brin, L. Page, "The Anatomy of a Large-Scale Hypertextual Web Search Engine", 1998.
- D. Levin, Y. Peres, *Markov Chains and Mixing Times*, 2nd ed., AMS, 2017.
- Data: J. McAuley, J. Leskovec, "Learning to Discover Social Circles in Ego Networks",
  NIPS 2012. https://snap.stanford.edu/data/ego-Facebook.html

Built as a group project for MATH UN2015, Linear Algebra & Probability (Columbia, Fall 2026), Group 12.

## License

Code is released under the [MIT License](LICENSE). The SNAP dataset is not included
in this repository and remains under its own terms.
