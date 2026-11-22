# Summary of results

**The one question:** why does a little random exposure cut the apparent share of a
well-connected view so sharply on a real network?

All numbers come from the CSV files in this folder and can be regenerated with
`bash scripts/run_all.sh`. "SNAP" is the SNAP ego-Facebook network (4,039 accounts,
88,234 friendships, connected). "Simulated" is the Barabási–Albert network of the
project update (n = 4039, m = 22, seed = 1), used only as a contrast.

The answer has three layers, then a replication on a second real network and a
follow-up that separates two kinds of structure, and a test of whether the explanation
can be turned into a better prediction, and a check that all of it survives a biased feed.
The formula is proved in `reports/spectral-formula/spectral_formula_proof.pdf`.

| | Layer | Script | Result |
|---|---|---|---|
| 1 | Observation | `task4_main_comparison` | On SNAP, 5% random exposure cuts the top-20% view from 57% to 39% of what is seen. |
| 2 | Explanation | `task6_approximation`, `task9_spectral_error` | An exact eigenvalue formula: 6 of 4,039 eigenvalues, all above 0.99, cause most of the drop. |
| 3 | Test (extension) | `task10_rewiring` | Rewire SNAP keeping every degree: those eigenvalues disappear and so does the drop. |
| 4 | Replication | `task11_second_network` | On a second real network (LastFM) all three layers hold in direction; the effect is a third the size and is spread over many eigenvalues, not a handful. |
| 5 | Which structure | `task12_which_structure`, `task15_community_robustness` | Keep the communities and randomise everything inside them: 86% of the gap survives on SNAP Facebook (72–86% across six ways of finding communities), 46% on LastFM (44–47%). Large communities are the main cause on Facebook; on LastFM finer structure matters as much. |
| 6 | Corrected shortcut | `task13_corrected_shortcut` | Treating the largest eigenvalues exactly gets within 1 point with 25 eigenvalues on SNAP Facebook but needs 221 on LastFM. Following the first 20 feed steps exactly does better on both, with no eigenvalues. |
| 7 | Feed bias | `task14_feed_bias` | The explanation holds for a biased feed. The gap is larger (24 points on SNAP Facebook at β = 0.5, against 17 at β = 0), the same eigenvalues carry it, and communities account for even more of it. |

---

## 1. Observation: the α × β grid on SNAP

Apparent share of the view held by the best-connected 20% of accounts, with p* (the
smallest share of best-connected accounts that fills half of what is seen) in brackets.

| SNAP | β = 0 | β = 0.5 | β = 1 |
|---|---|---|---|
| α = 1 (feed only) | 57.4% (15.7%) | 79.4% (7.3%) | 90.0% (4.6%) |
| α = 0.95 | 39.1% (27.1%) | 53.2% (18.1%) | 66.3% (11.2%) |
| α = 0.85 | 34.6% (31.3%) | 46.6% (22.0%) | 58.6% (14.9%) |
| α = 0.5 | 27.8% (39.7%) | 34.9% (32.8%) | 42.5% (26.0%) |

- **Feed bias β inflates.** Each step up in β raises the share by 10 to 20 points.
- **Random exposure 1 − α deflates, and the first 5% does most of the work.** At β = 0,
  going from α = 1 to 0.95 removes 18 points; going from 0.95 all the way to 0.5
  removes only 11 more.
- **A randomly held 20% view stays at 20%** (19.8%–20.6% across all settings, sd over
  50 draws 0.3–2.7 points). Structure alone only inflates views tied to connectedness.

For contrast, the simulated network of the same size and mean degree:

| Simulated | β = 0 | β = 0.5 | β = 1 |
|---|---|---|---|
| α = 1 | 44.6% (25.0%) | 61.5% (10.7%) | 77.9% (3.1%) |
| α = 0.95 | 43.4% (26.3%) | 59.4% (12.0%) | 75.0% (3.6%) |
| α = 0.85 | 40.9% (28.8%) | 55.3% (15.1%) | 69.1% (5.2%) |
| α = 0.5 | 32.4% (37.9%) | 40.8% (30.0%) | 48.8% (21.5%) |

Here 5% random exposure removes about 1 point, not 18. So the sharp drop is a
property of the real network, and it needs explaining. Full 5 × 5 grids:
`main_comparison.csv`, `figures/heatmap_top20_share.png`, `figures/heatmap_p_star.png`.

## 2. Explanation: which eigenvalues are responsible

### The naive prediction and how it fails

With probability 1 − α the walker has just jumped to a random account, where the
view's share is its true share p. Otherwise it followed the feed. If one feed step
were enough to "forget" the random start, the share would be

    p [α r + (1 − α)]        r = holders' mean degree / overall mean degree (β = 0)

| α (β = 0, top 20%) | SNAP predicted | SNAP exact | Simulated predicted | Simulated exact |
|---|---|---|---|---|
| 0.95 | 55.5% | 39.1% | 43.4% | 43.4% |
| 0.85 | 51.8% | 34.6% | 40.9% | 40.9% |
| 0.7 | 46.2% | 31.2% | 37.2% | 37.3% |
| 0.5 | 38.7% | 27.8% | 32.3% | 32.4% |

The prediction is right to 0.1 points on the simulated network and 11 to 17 points
too high on SNAP. The reason is visible directly: starting from a random account, the
view's share after k feed steps is

| k | 0 | 1 | 2 | 5 | 10 | 60 | limit (p r) |
|---|---|---|---|---|---|---|---|
| SNAP | 20.0% | 36.4% | 33.4% | 36.9% | 39.2% | 45.1% | 57.4% |
| Simulated | 20.0% | 45.4% | 44.0% | 44.6% | 44.6% | 44.6% | 44.6% |

On SNAP the walker has not reached the long-run mix after 60 steps, but at α = 0.85
it makes a random jump every 7 steps on average. It never gets there.

### The exact formula

Let π₁ be the stationary distribution of the feed alone (α = 1), u the uniform
distribution, and λ₁ = 1 > λ₂ ≥ … the eigenvalues of P. The view S puts a weight
a_j on each eigenvalue (`model.spectral_weights`), with a₁ = π₁(S) = p r and
Σ a_j = p. Then

    share k steps after a random jump = Σ_j a_j λ_j^k
    exact apparent share              = Σ_j a_j (1 − α) / (1 − α λ_j)
    prediction − exact                = −α(1 − α) Σ_{j≥2} a_j λ_j / (1 − α λ_j)
    |prediction − exact| ≤ α(1 − α) · |λ₂| / (1 − α|λ₂|) · sqrt(χ² · p r (1 − p r))

where |λ₂| is the second-largest modulus and χ² = (1/n²) Σ_i 1/π₁_i − 1.

- **The formula is exact.** It matches the linear solve to 5 decimals on both networks
  for every α (`spectral_error.csv`).
- **Only eigenvalues near 1 matter.** A term with λ_j = 0.3 dies after two or three
  steps (0.3³ ≈ 0.03). A term with λ_j = 0.999 is still at 0.93 after 70 steps.
- **On SNAP six eigenvalues do most of the damage.** At α = 0.85 the error is 17.1 points:

  | eigenvalue range | how many | points of error |
  |---|---|---|
  | 0.99 to 1 | 6 | 11.1 |
  | 0.9 to 0.99 | 13 | 3.9 |
  | 0.5 to 0.9 | 102 | 2.4 |
  | below 0.5 | 3,917 | −0.3 |

  On the simulated network the largest is 0.295 and all 4,038 terms together give 0.04 points.
- **The bound holds but is loose**: 0.72 against an actual 0.17 on SNAP, 0.014 against
  0.0004 simulated (α = 0.85). It proves the error vanishes as |λ₂| falls; it is not
  a sharp estimate.
- **Second-largest eigenvalue modulus:** SNAP 0.9992 (0.9980–0.9992 across β),
  simulated 0.295 (0.26–0.30).

So the answer to the question: SNAP has a few eigenvalues extremely close to 1, the
signature of friend circles the walker is slow to leave (we have not matched
individual eigenvalues to individual circles). A random jump drops the
walker into a random circle, and it is jumped again before it can drift to the hubs.

## 3. Test (extension): change the links, keep the degrees

If friend circles are the cause, removing them should remove the effect. We rewired
SNAP with degree-preserving edge swaps (replace friendships a–b, c–d by a–d, c–b).
Every account keeps its number of friends, so the top-20% set, r and the naive
prediction (51.8% at α = 0.85) cannot change.

Mean ± standard deviation over 10 random rewirings (seeds 1–10), α = 0.85:

| swaps per friendship | clustering | \|λ₂\| | top-20% share | p* | local friend-majority |
|---|---|---|---|---|---|
| 0 (real SNAP) | 0.606 | 0.9992 | 34.64% | 31.3% | 26.5% |
| 0.003 | 0.595 | 0.994 ± 0.001 | 35.27% ± 0.04 | 30.8% | 26.5% ± 0.1 |
| 0.01 | 0.570 | 0.982 ± 0.003 | 36.60% ± 0.07 | 29.9% | 26.7% ± 0.1 |
| 0.03 | 0.504 | 0.945 ± 0.003 | 39.45% ± 0.07 | 27.6% | 27.1% ± 0.2 |
| 0.1 | 0.337 | 0.843 ± 0.018 | 44.63% ± 0.06 | 23.8% | 28.8% ± 0.2 |
| 0.3 | 0.131 | 0.661 ± 0.033 | 49.07% ± 0.05 | 20.6% | 36.3% ± 0.6 |
| 1 | 0.063 | 0.509 ± 0.034 | 51.43% ± 0.03 | 19.1% | 68.1% ± 0.7 |
| 3 | 0.064 | 0.438 ± 0.047 | 51.83% ± 0.04 | 18.8% | 77.4% ± 0.8 |

(p* varies by at most 0.06 points across seeds. Per-seed rows: `rewiring.csv`;
means and sds for all three α: `rewiring_summary.csv`.)

- **Confirmed, and not a fluke of one rewiring.** With identical degrees, the share
  climbs from 34.6% to the predicted 51.8% as |λ₂| falls from 0.9992 to about 0.44,
  and the prediction error falls from 17 points to under 0.1 (`figures/rewiring.png`).
  Across the 10 seeds the share varies by less than 0.1 points at every level, against
  a 17-point effect.
- **|λ₂| itself is noisier than the share** (0.44 ± 0.05 when fully rewired). The share
  depends on the whole spectrum, not only on the single largest eigenvalue, so it is
  the more stable quantity.
- **Real community structure protects against the illusion.** The best-connected 20%
  get 35% of exposure in real SNAP and 52% in the rewired network; the share of users
  who see a majority among their friends goes from 26% to 77%.
- **This is also why the simulated network misled us.** It has the degrees of a social
  network but none of the circles, so it behaves like the last row of the table.

## 4. Replication: a second real network

Everything above rests on one real network. We repeated all three layers on SNAP
LastFM Asia: 7,624 users of the music site Last.fm, 27,806 mutual-follower
friendships, connected. It is much sparser than SNAP Facebook (7.3 friends per account
against 43.7) and less clustered (0.219 against 0.606).

**Layer 1, the observation, holds.** Top-20% view, β = 0:

| α | SNAP Facebook | LastFM | LastFM shortcut | LastFM error |
|---|---|---|---|---|
| 1 | 57.4% | 62.4% | 62.4% | 0 |
| 0.95 | 39.1% | 57.0% | 60.3% | 3.3 points |
| 0.85 | 34.6% | 50.7% | 56.0% | 5.4 points |
| 0.7 | 31.2% | 43.9% | 49.7% | 5.7 points |
| 0.5 | 27.8% | 36.7% | 41.2% | 4.5 points |

Random exposure again cuts the share faster than the shortcut predicts, but the
overshoot is about a third of SNAP Facebook's (5.4 points against 17 at α = 0.85).

**Layer 2, the formula, holds exactly; the "handful of eigenvalues" story does not.**
The spectral formula reproduces the solver to 5 decimals at every α. But the error is
not concentrated near 1. At α = 0.85:

| eigenvalue range | number of eigenvalues | contribution to the error |
|---|---|---|
| (0.99, 1) | 1 | 0.005 points |
| (0.9, 0.99] | 44 | 2.0 points |
| (0.5, 0.9] | 934 | 3.6 points |
| (0, 0.5] | 2,746 | 0.3 points |
| negative | 3,898 | −0.6 points |

LastFM's second eigenvalue is 0.9905 (SNAP Facebook: 0.9992) and nearly all of the
error comes from about a thousand eigenvalues between 0.5 and 0.99. So "six eigenvalues
above 0.99" describes SNAP Facebook, not real networks in general. What carries over is
the formula itself: the error is a sum of terms a_j λ_j / (1 − α λ_j), and which
eigenvalues matter depends on the network.

**Layer 3, the rewiring test, mostly holds.** Mean ± sd over 10 seeds, α = 0.85
(shortcut: 56.04%). Swaps that would disconnect this sparse network are undone
(`connected_double_edge_swap`), so the rewired networks are random *connected* networks
with the same degrees.

| swaps per friendship | clustering | \|λ₂\| | top-20% share | shortcut's error | local friend-majority |
|---|---|---|---|---|---|
| 0 (real LastFM) | 0.219 | 0.9905 | 50.65% | 5.39 points | 51.9% |
| 0.01 | 0.207 | 0.979 ± 0.005 | 50.88% ± 0.03 | 5.16 | 52.1% ± 0.1 |
| 0.03 | 0.186 | 0.960 ± 0.006 | 51.29% ± 0.06 | 4.74 | 52.5% ± 0.2 |
| 0.1 | 0.128 | 0.952 ± 0.013 | 52.26% ± 0.08 | 3.78 | 53.8% ± 0.3 |
| 0.3 | 0.047 | 0.935 ± 0.016 | 53.66% ± 0.08 | 2.37 | 57.4% ± 0.5 |
| 1 | 0.009 | 0.888 ± 0.009 | 54.88% ± 0.07 | 1.15 | 62.8% ± 0.4 |
| 3 | 0.008 | 0.904 ± 0.016 | 55.15% ± 0.08 | 0.89 | 65.1% ± 0.6 |

- With identical degrees, dissolving the circles removes 83% of the error (5.4 → 0.9
  points), and the result is stable across seeds (sd under 0.1 points).
- Unlike SNAP Facebook, the error does not go to zero and |λ₂| stays near 0.9. A sparse
  network with many one-friend accounts mixes slowly even when wired at random, so
  degrees alone leave a small residual. On LastFM the answer is "mostly the circles,
  partly the sparseness".

Figure: `figures/second_network.png`. Tables: `second_network_*.csv`.

## 5. Which structure matters: small circles or large communities?

Full rewiring destroys two things at once: triangles (friends of friends being
friends) and communities (large groups with few links between them). To separate them
we split each network into communities with the Louvain method (seed 1) and rewired
in restricted ways, always keeping every degree and keeping the network connected:

- **within**: swap only friendships inside the same community. Each community keeps
  its members, its number of internal friendships and exactly its links to every other
  community; only who is friends with whom inside it becomes random.
- **between**: swap only friendships that cross between communities. The inside of
  every community is untouched.
- **full**: swap anything, as in sections 3 and 4.

| | SNAP Facebook | LastFM |
|---|---|---|
| communities found | 15 (19 to 548 accounts) | 28 (4 to 1,044 accounts) |
| modularity | 0.835 | 0.816 |
| friendships inside a community | 96.1% | 91.9% |

Shortcut's error at α = 0.85, mean ± sd over 10 seeds:

| rewiring | SNAP: clustering | SNAP: \|λ₂\| | SNAP: error | LastFM: clustering | LastFM: \|λ₂\| | LastFM: error |
|---|---|---|---|---|---|---|
| none (real network) | 0.606 | 0.9992 | 17.13 points | 0.219 | 0.9905 | 5.39 points |
| within | 0.381 | 0.9991 | 14.67 ± 0.01 | 0.081 | 0.9905 | 2.47 ± 0.03 |
| between | 0.577 | 0.9986 | 16.16 ± 0.03 | 0.213 | 0.9905 | 5.26 ± 0.02 |
| full | 0.064 | 0.48 ± 0.10 | −0.03 ± 0.04 | 0.008 | 0.912 ± 0.021 | 0.84 ± 0.07 |

- **On SNAP Facebook the communities are the main cause.** With everything inside each
  community randomised, 86% of the gap is still there (14.7 of 17.1 points) and |λ₂|
  does not move. The communities alone trap the walker.
- **On LastFM it is about half and half.** Randomising inside communities removes 54%
  of the gap (5.4 → 2.5 points); the communities alone account for the other 46%.
- **Which communities are linked to which hardly matters.** Randomising the
  cross-links changes the gap by 1 point on SNAP and 0.1 on LastFM. What matters is
  that cross-links are few, not where they go.
- **|λ₂| sees only the communities.** It is unchanged by within-rewiring on both
  networks even though the gap falls, most clearly on LastFM. This fits section 4: the
  second eigenvalue alone does not predict the size of the effect.

Two limits on this reading. On SNAP, within-rewiring cannot remove triangles
(clustering only falls to 0.38) because the communities are so dense that random
friendships inside them still form triangles; so "86%" is the share due to community
membership, and the rest is an upper limit on what the exact wiring inside adds. And
"within" also destroys any smaller groups that Louvain did not separate, so the part it
removes is "structure finer than these communities", not triangles alone.

**How much does the split depend on the community detection?** (`task15_community_robustness`)
We repeated the within-community rewiring for five Louvain seeds and for a second
method, greedy modularity maximisation (Clauset-Newman-Moore). Share of the gap that
survives, α = 0.85, β = 0, mean of 3 rewiring seeds:

| partition | SNAP: communities | SNAP: surviving | LastFM: communities | LastFM: surviving |
|---|---|---|---|---|
| Louvain, seed 1 | 15 | 86% | 28 | 46% |
| Louvain, seed 2 | 16 | 82% | 29 | 45% |
| Louvain, seed 3 | 16 | 86% | 28 | 47% |
| Louvain, seed 4 | 16 | 86% | 28 | 47% |
| Louvain, seed 5 | 16 | 85% | 28 | 46% |
| greedy modularity | 13 | 72% | 43 | 44% |

The conclusion holds: communities carry most of the gap on SNAP Facebook (72% to 86%)
and a little under half on LastFM (44% to 47%). The Louvain seed moves the figure by
a few points. The method matters more on SNAP: greedy modularity finds a coarser,
lower-quality split (modularity 0.78 against 0.83) and attributes less to it. So "86%"
should be quoted as "roughly three quarters to six sevenths", not as a precise number.

Figure: `figures/which_structure.png`. Tables: `which_structure*.csv`.

## 6. Can the explanation be turned into a better prediction?

The shortcut treats every eigenvalue except λ₁ = 1 as if it were 0. A natural repair:
treat the m largest eigenvalues after λ₁ exactly and only the rest as 0. Since the
weights a_j add up to p, this needs only those m eigenvalues and their eigenvectors,
which a sparse solver finds without computing the whole spectrum
(`model.corrected_share`; m = 0 is the shortcut, m = n − 1 is exact).

Error of the corrected shortcut (corrected − exact, percentage points), top-20% view,
α = 0.85:

| m | SNAP Facebook | LastFM | Simulated |
|---|---|---|---|
| 0 (shortcut) | 17.13 | 5.39 | −0.04 |
| 1 | 12.73 | 5.38 | −0.04 |
| 6 | 6.04 | 4.46 | −0.04 |
| 10 | 2.32 | 4.40 | −0.04 |
| 20 | 2.08 | 3.84 | −0.05 |
| 50 | −0.01 | 3.32 | −0.05 |
| 100 | −0.34 | 2.20 | −0.06 |
| 200 | −0.35 | 1.12 | −0.08 |
| 500 | −0.35 | 0.24 | −0.12 |
| 1000 | −0.33 | −0.29 | −0.18 |

Eigenvalues needed before the error stays within 1 point:

| α | SNAP Facebook (of 4,038) | LastFM (of 7,623) |
|---|---|---|
| 0.95 | 21 | 106 |
| 0.85 | 25 | 221 |
| 0.7 | 25 | 263 |
| 0.5 | 21 | 5,471 |

- **On SNAP Facebook a short correction works.** About 25 eigenvalues (0.6% of the
  spectrum) bring a 17-point error within 1 point at every α.
- **On LastFM it does not.** It takes over 200 eigenvalues, because the error there
  is spread over about a thousand of them (section 4).
- **It stalls near 0.3 points.** After the large eigenvalues are corrected the error
  overshoots to about −0.35 (SNAP) and stays there until the very end. The negative
  eigenvalues, thousands of them, each contribute a tiny amount of the opposite sign,
  and they come last in this order. At α = 0.5 on LastFM that overshoot passes 1 point,
  which is why the last cell of the table is so large. (The near-zero error at m = 50
  on SNAP is the error changing sign, not real accuracy.)
- **Even the best possible choice of eigenvalues is not short.** Picking the m terms
  with the largest contributions, which needs the whole spectrum, takes 10 terms for
  1 point and 341 for 0.1 points on SNAP, and 118 and 1,104 on LastFM.

**A simpler repair beats it.** Follow the first K feed steps after a random jump
exactly, then assume the walk has mixed (appendix E). This needs K multiplications by
P and no eigenvalues. Error in percentage points at α = 0.85:

| K | SNAP Facebook | LastFM | Simulated |
|---|---|---|---|
| 1 (shortcut) | 17.13 | 5.39 | −0.04 |
| 5 | 8.17 | 1.65 | 0.00 |
| 10 | 3.32 | 0.46 | 0.00 |
| 20 | 0.58 | 0.05 | 0.00 |
| 50 | 0.004 | 0.000 | 0.00 |

Twenty steps are within 1 point on both real networks and fifty are essentially exact.
The reason is that K steps handle all eigenvalues at once: what is left of eigenvalue
λ_j after K steps is (αλ_j)^K, which is small for every eigenvalue once K is a few
times 1/(1 − α).

So the eigenvalues are the right tool for *explaining* the gap (which structure, which
network, why the simulated network shows none), and the wrong tool for *computing* the
share. In practice neither repair is needed: the exact share is one sparse linear
solve. Their value is in what they show.

The sparse solver was checked against the full spectrum at m = 20: the two corrected
shares agree to 13 decimals on all three networks.

Figure: `figures/corrected_shortcut.png`. Tables: `corrected_shortcut*.csv`.

## 7. Does the explanation survive a biased feed (β > 0)?

Sections 2 to 6 used a neutral feed (β = 0). The main comparison varies β as well, so
we repeated the explanation with the feed showing friend j with weight d_j^β.

One thing is different for β > 0. The α = 1 share is the sum of π₁_i ∝ w_i s_i over the
holders, and s_i depends on the degrees of i's friends. So rewiring that keeps every
degree keeps the top-20% set but can move the shortcut itself. We report the α = 1
share alongside the gap.

**The formula is exact for every β.** The spectral formula and the linear solve agree
to 13 decimals on all three networks for all five β and three α (`feed_bias_gap.csv`).

**The gap is larger with a biased feed.** Shortcut − exact, percentage points:

| β | SNAP, α = 0.95 | SNAP, α = 0.85 | LastFM, α = 0.95 | LastFM, α = 0.85 | Simulated, α = 0.85 |
|---|---|---|---|---|---|
| 0 | 16.4 | 17.1 | 3.3 | 5.4 | −0.04 |
| 0.25 | 21.4 | 22.1 | 4.3 | 7.2 | −0.01 |
| 0.5 | 23.2 | 23.9 | 4.5 | 7.8 | 0.03 |
| 0.75 | 22.5 | 23.2 | 4.4 | 7.7 | 0.08 |
| 1 | 20.1 | 20.9 | 3.9 | 7.2 | 0.13 |

It peaks near β = 0.5 on both real networks and stays negligible on the simulated one.
A biased feed raises the α = 1 share (57% → 90% on SNAP), so random exposure has more
to take away; at β = 1 the share is close to its ceiling and the gap shrinks a little.

**The same eigenvalues carry it.** The second eigenvalue hardly moves with β (SNAP
0.9992 → 0.9980, LastFM 0.9905 → 0.9865). On SNAP the eigenvalues above 0.99 contribute
11 to 16 of the points at every β; on LastFM that range contributes nothing at any β
and the error again comes from the bulk between 0.5 and 0.99 (`feed_bias_bands.csv`).

**Rewiring, α = 0.85, mean over 10 seeds** (standard deviations at most 0.2 points):

| | β | α = 1 share | exact share | gap |
|---|---|---|---|---|
| SNAP, real | 0 | 57.4% | 34.6% | 17.1 |
| SNAP, rewired inside communities | 0 | 57.4% | 37.1% | 14.7 |
| SNAP, rewired everywhere | 0 | 57.4% | 51.8% | 0.0 |
| SNAP, real | 0.5 | 79.4% | 46.6% | 23.9 |
| SNAP, rewired inside communities | 0.5 | 78.3% | 47.1% | 22.5 |
| SNAP, rewired everywhere | 0.5 | 72.9% | 64.9% | 0.0 |
| SNAP, real | 1 | 90.0% | 58.6% | 20.9 |
| SNAP, rewired inside communities | 1 | 89.2% | 58.3% | 20.5 |
| SNAP, rewired everywhere | 1 | 83.9% | 74.3% | 0.0 |
| LastFM, real | 0 | 62.4% | 50.7% | 5.4 |
| LastFM, rewired inside communities | 0 | 62.4% | 53.6% | 2.5 |
| LastFM, rewired everywhere | 0 | 62.4% | 55.2% | 0.8 |
| LastFM, real | 0.5 | 83.0% | 65.7% | 7.8 |
| LastFM, rewired inside communities | 0.5 | 81.0% | 67.6% | 4.2 |
| LastFM, rewired everywhere | 0.5 | 80.8% | 70.3% | 1.4 |
| LastFM, real | 1 | 93.3% | 75.1% | 7.2 |
| LastFM, rewired inside communities | 1 | 91.7% | 76.7% | 4.2 |
| LastFM, rewired everywhere | 1 | 91.9% | 79.4% | 1.7 |

- **Full rewiring still closes the gap on SNAP** (to under 0.1 points at every β) and
  most of it on LastFM, where the residual grows from 0.8 to 1.7 points with β.
- **Communities account for even more of it under a biased feed.** Share of the gap
  that survives rewiring inside communities: SNAP 86% (β = 0), 94% (β = 0.5), 98%
  (β = 1); LastFM 46%, 54%, 59%.
- **Two effects of real structure pull in opposite directions when the feed is biased.**
  On SNAP at β = 0.5, full rewiring lowers the α = 1 share (79.4% → 72.9%): this would
  happen if well-connected accounts tend to be friends with each other in the real
  network, which a biased feed rewards (we did not test that reading). Yet the exact share at α = 0.85 *rises* (46.6% → 64.9%), because the
  communities are gone. With any random exposure the second effect is much the larger.

Figure: `figures/feed_bias.png`. Tables: `feed_bias_*.csv`.

## What this does and does not establish

- It shows that, in this model, feed bias inflates well-connected views, random
  exposure deflates them, and community structure decides how strongly.
- It does not show that people believe what they see, that real feeds follow `d^β`,
  or that opinions track connectedness.
- On two real networks the direction is the same: random exposure cuts the share
  more than the shortcut predicts, and rewiring with the same degrees removes most or
  all of the gap. The size differs a lot (17 points and 5 points), and the claim that a
  few eigenvalues near 1 are responsible holds only for SNAP Facebook.
- What traps the walker is mostly community membership on SNAP Facebook and a mix of
  communities and finer structure on LastFM (section 5). The split moves by up to 14
  points with the community detection method (72% to 86% on SNAP, 44% to 47% on LastFM).
- Evidence is still thin: two networks is not many, both are samples chosen by SNAP,
  and the proof of the formula (now written out in `reports/spectral-formula/`, with
  every numbered equation checked numerically) still has to be read line by line by the
  group. The
  rewiring results are stable across 10 seeds on both networks.
- We did not find the formula or the rewiring experiment stated for this model in
  the literature, but the search was short ([RELATED_WORK.md](../RELATED_WORK.md)).

---

# Appendix: supporting checks

These support the three layers above; none is needed to follow the argument.

## A. The numbers can be trusted: π three ways on SNAP (task 3)

| α | β | reference | power iterations | L1(reference, power) | L1(reference, 5M-step walk) |
|---|---|---|---|---|---|
| 1 | 0 | exact formula | 22,309 | 1.2e-09 | 0.032 |
| 0.95 | 0 | linear solve | 380 | 1.7e-11 | 0.023 |
| 0.85 | 0 | linear solve | 126 | 5.1e-12 | 0.024 |
| 0.5 | 0 | linear solve | 32 | 7.1e-13 | 0.022 |
| 0.85 | 1 | linear solve | 130 | 4.7e-12 | 0.021 |

The linear solve and power iteration agree to rounding; the reference residual
`||πG − π||₁` is below 1e-15. The simulated walk is far less accurate, with error
falling like `sqrt(n / steps)`: 0.51, 0.16, 0.052, 0.024 for 10⁴, 10⁵, 10⁶, 5×10⁶
steps. Full table and timings: `three_ways.csv`, `walk_length.csv`.

## B. The same eigenvalue sets the computing speed (task 7)

Steps for power iteration to reach L1 error 1e-6 (β = 0):

| α | SNAP | Simulated |
|---|---|---|
| 1 | not reached in 150 (error still 0.27) | 10 |
| 0.95 | not reached in 150 (5e-06) | 9 |
| 0.85 | 56 | 8 |
| 0.5 | 13 | 6 |

The eigenvalues of G are 1 and α times the other eigenvalues of P, so the error
shrinks like (α|λ₂|)^k. On SNAP that is essentially α^k. `figures/convergence.png`.

## C. Views only partly tied to connectedness (task 5)

Each holder is the top-degree account for its position with probability q, otherwise
random. At α = 0.85, mean over 50 draws, share of the 20% view / p*:

| | q = 0 | q = 0.5 | q = 1 |
|---|---|---|---|
| SNAP, β = 0 | 20.0% / 49.9% | 26.5% / 42.9% | 34.6% / 31.3% |
| SNAP, β = 1 | 19.6% / 49.8% | 37.0% / 34.1% | 58.6% / 14.9% |

Share rises almost linearly in q; p* falls faster as q approaches 1. A different
mixing rule would change the shapes. `figures/partial_views.png`.

## D. The local friend-majority measure (task 4)

Share of users for whom more than half of their friends hold the view; it does not
depend on α or β.

| best-connected share holding the view | SNAP | Simulated |
|---|---|---|
| 10% | 16.4% | 1.4% |
| 20% | 26.5% | 24.9% |
| 30% | 43.5% | 71.4% |

## E. A cheap repair of the prediction (task 9)

Follow the first K feed steps exactly, then assume mixing (K = 1 is the naive
prediction). Error on SNAP at α = 0.85: 17.1 points at K = 1, 3.3 at K = 10, 0.6 at
K = 20, 0.004 at K = 50. `k_step_approximation.csv`. Section 6 compares this with an
eigenvalue-based repair on all three networks.

## F. Against the project update

- Every entry of the update's simulated-network table reproduces to three decimals
  (this is a test).
- Two figures in the update's text are slightly off against what `update_analysis.py`
  prints: the local measure is 24.9% for the top 20% (text: 24.7%) and 71.4% for the
  top 30% (text: 71%).
- "A fast-mixing network keeps the approximation accurate" holds for the simulated
  network only and should not be carried over to SNAP.
- The update drew new random views for each setting; here the same 50 (seed 2) are
  reused, so random-view means and sds differ in the third decimal.

## G. The three networks

| | SNAP | LastFM | Simulated |
|---|---|---|---|
| accounts / friendships | 4,039 / 88,234 | 7,624 / 27,806 | 4,039 / 88,374 |
| mean / max / min degree | 43.7 / 1045 / 1 | 7.3 / 216 / 1 | 43.8 / 479 / 22 |
| average clustering | 0.606 | 0.219 | 0.037 |
| second-largest eigenvalue modulus (β = 0) | 0.99916 | 0.99050 | 0.29524 |
