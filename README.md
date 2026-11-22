# eigenfeed

**How a view held by 5% of accounts can fill half of what everyone sees.**

Browsing a social feed is modelled as a random walk on a friendship network. The
long-run fraction of time the walker spends at each account, the stationary
distribution π, is "what gets seen". A view's *apparent share* is the π-mass of
the accounts that hold it, and it can be far larger than the fraction of accounts
that actually hold it.

## About

eigenfeed is a small research project on why some views look far more common online
than they are. It treats a social feed as a Markov chain on a friendship network and
uses linear algebra (eigenvalues of the feed matrix) to explain when and why a
well-connected minority dominates what people see.

- **What is in it:** a short Python library for the model, fourteen reproducible
  experiments on two real networks, a proof of the main formula, and a
  [10-page paper](reports/paper/eigenfeed_paper.pdf).
- **Main result:** an exact formula that splits a view's visibility into one term per
  eigenvalue, and a test showing that communities, not the number of friends each
  account has, decide how sharply random exposure cuts a well-connected view.
- **Who made it:** Group 12 of MATH UN2015, Linear Algebra and Probability, Columbia
  University, Fall 2026.
- **Status:** a course project and a draft. It is a model, not a measurement of any
  real platform; see [Limits](#limits) and [IMPLICATIONS.md](IMPLICATIONS.md).

## The question

**Why does a little random exposure cut the apparent share of a well-connected view
so sharply on a real network?**

On the SNAP Facebook network, a view held by the best-connected 20% of accounts fills
57% of what is seen. Let the feed show a random account just 5% of the time and that
falls to 39%. On a simulated network of the same size it barely moves (45% to 43%).

![apparent share heatmaps](results/figures/heatmap_top20_share.png)

*Apparent share of the top-20% view for every feed bias β and random exposure 1 − α.
Left: real SNAP Facebook. Right: simulated network.*

## The answer, in three layers

**1. Observation.** Feed bias inflates the view (up to 90% at β = 1) and random
exposure deflates it. On SNAP the first 5% of random exposure removes 18 points;
the next 45% removes only 11 more. A randomly held 20% view always stays at 20%.

**2. Explanation.** We derive an exact formula that splits the apparent share into one
term per eigenvalue of the feed matrix `P`. Terms with eigenvalues near 1 are the
ones a random jump wipes out. SNAP has 6 eigenvalues above 0.99 (out of 4,039), the
signature of tight friend circles, and they account for 11 of the 17 points by which the
textbook shortcut `p[αr + (1 − α)]` overshoots. The simulated network has none: its
second eigenvalue is 0.295 against SNAP's 0.9992.

**3. Test.** Rewire SNAP so every account keeps its number of friends but the circles
dissolve. The eigenvalues near 1 disappear, and the same view climbs from 35% to the
52% the shortcut predicts (α = 0.85), to within 0.1 points in each of 10 random
rewirings. So it is the friend circles, not the degrees.

![rewiring](results/figures/rewiring.png)

| | Real SNAP | Rewired, same degrees (mean of 10) | Simulated |
|---|---|---|---|
| Second-largest eigenvalue | 0.9992 | 0.44 | 0.295 |
| Top-20% apparent share, α = 0.85 | 34.6% | 51.8% | 40.9% |
| Shortcut's error | 17 points | under 0.1 | under 0.1 |
| Users who see a majority among friends | 26% | 77% | 25% |

**4. Does it hold elsewhere?** On a second real network (SNAP LastFM Asia, 7,624
accounts) the same three steps point the same way, with a smaller effect: the shortcut
overshoots by 5 points instead of 17, and rewiring removes 83% of that. The error
there is spread over about a thousand eigenvalues between 0.5 and 0.99, so "a handful
of eigenvalues near 1" is a feature of the Facebook sample, not a general law.

| α = 0.85, top-20% view | SNAP Facebook | SNAP LastFM |
|---|---|---|
| Apparent share, real network | 34.6% | 50.7% |
| Shortcut's prediction | 51.8% | 56.0% |
| Apparent share after full rewiring (10 seeds) | 51.8% | 55.2% |
| Second-largest eigenvalue, real → rewired | 0.9992 → 0.44 | 0.9905 → 0.90 |

**5. Which structure does it?** Keep each community's members and its links to other
communities, but make the friendships inside it random. On Facebook 86% of the gap
survives (72% to 86% across six ways of finding communities), so large separate communities are the main cause. On LastFM 46% survives (44% to 47%),
so finer structure inside communities matters about as much.

![which structure](results/figures/which_structure.png)

**6. Can the shortcut be repaired?** Treating the largest eigenvalues exactly brings
the error within 1 point with 25 eigenvalues on Facebook but needs over 200 on LastFM.
Following the first 20 feed steps exactly does it on both networks with no
eigenvalues at all. The eigenvalues explain the gap; they are not the way to compute it.

**7. And with a biased feed?** Everything above was for a neutral feed. With the feed
favouring popular accounts the gap is larger (24 points on Facebook at β = 0.5, against
17), the formula stays exact, the same eigenvalues carry it, and communities account
for even more of it (94% on Facebook, 54% on LastFM).

The formula and its error bound are proved in
[reports/spectral-formula/spectral_formula_proof.pdf](reports/spectral-formula/spectral_formula_proof.pdf)
(4 pages, LaTeX source alongside);
every numbered equation there is checked numerically by `tests/test_proof_identities.py`.

**The paper:** [reports/paper/eigenfeed_paper.pdf](reports/paper/eigenfeed_paper.pdf) (10 pages:
model, proofs, experiments, and what the mathematics does and does not imply).

Full numbers, supporting checks and caveats: [results/SUMMARY.md](results/SUMMARY.md).
How this sits next to recent research: [RELATED_WORK.md](RELATED_WORK.md).
What the findings do and do not mean for social media and public life: [IMPLICATIONS.md](IMPLICATIONS.md).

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

The three layers of the argument:

| Command | Layer | Output in `results/` |
|---|---|---|
| `python -m scripts.task4_main_comparison` | 1. the α × β grid | `main_comparison.csv`, `local_majority.csv`, heatmaps |
| `python -m scripts.task6_approximation` | 2. the shortcut and where it fails | `approximation.csv`, `eigenvalues.csv`, figure |
| `python -m scripts.task9_spectral_error` | 2. the exact eigenvalue formula | `spectral_error.csv`, `spectral_error_bands.csv`, `k_step_approximation.csv`, figure |
| `python -m scripts.task10_rewiring` | 3. change the links, keep the degrees | `rewiring.csv`, `rewiring_summary.csv`, figure |
| `python -m scripts.task11_second_network` | all three, on a second real network | `second_network_*.csv`, figure |
| `python -m scripts.task12_which_structure` | communities or finer structure? | `which_structure*.csv`, figure |
| `python -m scripts.task13_corrected_shortcut` | can the shortcut be repaired? | `corrected_shortcut*.csv`, figure |
| `python -m scripts.task14_feed_bias` | does it hold for a biased feed? | `feed_bias_*.csv`, figure |
| `python -m scripts.task15_community_robustness` | does the split depend on how communities are found? | `community_robustness.csv` |
| `python -m scripts.task16_maths_of_implications` | the three identities behind the implications | `implications_*.csv` |

Supporting checks:

| Command | Question | Output in `results/` |
|---|---|---|
| `python -m scripts.download_snap` | get the data | `data/raw/` (not committed) |
| `python -m scripts.task2_check_snap` | is SNAP 4,039 nodes, 88,234 edges, connected? | `network_stats.csv` |
| `python -m scripts.task3_three_ways` | do three ways of computing π agree? | `three_ways.csv`, `walk_length.csv` |
| `python -m scripts.task5_partial_views` | what if views are only partly tied to connectedness? | `partial_views.csv`, figure |
| `python -m scripts.task7_convergence` | how fast does power iteration converge? | `convergence.csv`, `convergence_summary.csv`, figure |
| `python scripts/update_analysis.py` | original analysis from the project update | printed |
| `pytest` | 140 checks, including a six-account example solvable by hand | |

All random seeds are fixed, so reruns give the same numbers. The simulated network
is Barabási–Albert with `n = 4039`, `m = 22`, `seed = 1`.

<details>
<summary>More figures</summary>

**Why the shortcut fails on real data.** Middle panel: after a random jump, the
simulated network reaches its long-run mix in one step; SNAP has not reached it
after 60.

![approximation](results/figures/approximation.png)

**Where the view sits in the spectrum.** SNAP puts weight on eigenvalues near 1; the
simulated network has none above 0.3.

![spectral error](results/figures/spectral_error.png)

**p\*: how few accounts fill half of what is seen.**

![p* heatmaps](results/figures/heatmap_p_star.png)

**Views only partly tied to connectedness.**

![partial views](results/figures/partial_views.png)

**Power-iteration convergence.**

![convergence](results/figures/convergence.png)

</details>

## Layout

```
src/        model code, one short function per quantity
  networks.py   load SNAP and LastFM, build the simulated network, six-account example
  model.py      P, G, eigenvalues, and π four ways
  measures.py   apparent share, p*, local majority, the approximation
scripts/    one script per experiment
tests/      pytest checks
results/    CSV tables, figures/ and SUMMARY.md
reports/    the paper, the hand-checkable proof of the formula, and the project update (LaTeX + PDF)
```

## Limits

This is a model, not a measurement of any real platform. It uses two real networks
(a 2012 Facebook sample and a Last.fm sample) and one simulated one, assigns views by degree or at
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
