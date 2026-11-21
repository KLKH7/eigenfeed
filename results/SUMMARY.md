# Summary of results

All numbers come from the CSV files in this folder and can be regenerated with
`bash scripts/run_all.sh`. "SNAP" is the SNAP ego-Facebook network; "simulated" is the
Barabási–Albert network of the project update (n = 4039, m = 22, seed = 1).

## Headline

On the simulated network everything in the project update is confirmed. On SNAP the
qualitative story holds (well-connected views are inflated, random ones are not), but
three things change, all for one reason: SNAP mixes about a thousand times more slowly
(second eigenvalue 0.9992 against 0.295).

1. **Random exposure matters far more on SNAP.** 5% random exposure cuts the top-20%
   view from 57.4% to 39.1% on SNAP; on the simulated network it only goes from 44.6% to 43.4%.
2. **The approximation `p[alpha r + (1 - alpha)]` fails on SNAP.** It is off by up to
   17 points at beta = 0 (0.1 points on the simulated network).
3. **Without random exposure, power iteration is impractical on SNAP** (22,309 steps
   against 10), and random exposure rather than the network sets the speed.

## The two networks (task 2)

| | SNAP | Simulated |
|---|---|---|
| accounts / friendships | 4,039 / 88,234 | 4,039 / 88,374 |
| connected | yes | yes |
| mean / max / min degree | 43.7 / 1045 / 1 | 43.8 / 479 / 22 |
| average clustering | 0.606 | 0.037 |
| second-largest eigenvalue modulus of P (beta = 0) | 0.99916 | 0.29524 |

Same size and mean degree, but SNAP has tight friend circles (clustering 16 times
higher), a heavier top end and many accounts with very few friends.

## Three ways to compute pi on SNAP (task 3)

| alpha | beta | reference | power iterations | L1(reference, power) | L1(reference, walk of 5M steps) |
|---|---|---|---|---|---|
| 1 | 0 | exact formula | 22,309 | 1.2e-09 | 0.032 |
| 0.95 | 0 | linear solve | 380 | 1.7e-11 | 0.023 |
| 0.85 | 0 | linear solve | 126 | 5.1e-12 | 0.024 |
| 0.7 | 0 | linear solve | 60 | 1.7e-12 | 0.023 |
| 0.5 | 0 | linear solve | 32 | 7.1e-13 | 0.022 |
| 1 | 0.5 | exact formula | 16,404 | 8.0e-10 | 0.030 |
| 0.85 | 0.5 | linear solve | 129 | 4.9e-12 | 0.022 |
| 0.85 | 1 | linear solve | 130 | 4.7e-12 | 0.021 |

- The linear solve and power iteration agree to rounding. The residual `||pi G - pi||_1`
  of the reference is below 1e-15 in every row.
- Time: linear solve about 0.07 s; power iteration 0.01–0.06 s for alpha < 1 but about
  3 s at alpha = 1; the 5M-step walk about 2.5 s. (Times vary by machine; see `three_ways.csv`.)
- The simulated walk is the least accurate by far. Its error falls like
  `sqrt(n / steps)`: 0.51, 0.16, 0.052, 0.024 for 10^4, 10^5, 10^6, 5x10^6 steps
  (`walk_length.csv`). Each extra digit costs 100 times more steps.
- Test case alpha = 1: power iteration and the walk both converge to the exact formula
  `pi_i ∝ w_i s_i`.

## Main comparison (task 4)

Apparent share of the view held by the best-connected 20%, with p* in brackets:

| | beta = 0 | beta = 0.5 | beta = 1 |
|---|---|---|---|
| **SNAP**, alpha = 1 | 57.4% (15.7%) | 79.4% (7.3%) | 90.0% (4.6%) |
| SNAP, alpha = 0.95 | 39.1% (27.1%) | 53.2% (18.1%) | 66.3% (11.2%) |
| SNAP, alpha = 0.85 | 34.6% (31.3%) | 46.6% (22.0%) | 58.6% (14.9%) |
| SNAP, alpha = 0.5 | 27.8% (39.7%) | 34.9% (32.8%) | 42.5% (26.0%) |
| **Simulated**, alpha = 1 | 44.6% (25.0%) | 61.5% (10.7%) | 77.9% (3.1%) |
| Simulated, alpha = 0.95 | 43.4% (26.3%) | 59.4% (12.0%) | 75.0% (3.6%) |
| Simulated, alpha = 0.85 | 40.9% (28.8%) | 55.3% (15.1%) | 69.1% (5.2%) |
| Simulated, alpha = 0.5 | 32.4% (37.9%) | 40.8% (30.0%) | 48.8% (21.5%) |

The full 5 x 5 grids are in `main_comparison.csv` and the heatmaps
(`figures/heatmap_top20_share.png`, `figures/heatmap_p_star.png`).

- **Random 20% view:** 19.8%–20.6% in every setting on both networks (sd over 50 draws
  0.3–2.7 points, growing with beta). Structure alone does not inflate a randomly held view.
- **With no random exposure SNAP inflates more** (57% against 45% at beta = 0), because
  its top accounts hold a larger share of all friendships (r = 2.87 against 2.23).
- **With any random exposure SNAP inflates less** than the simulated network, even though
  its degree ratio is larger. See the approximation section for why.
- **Local friend-majority measure** (does not depend on alpha or beta):

  | best-connected share holding the view | SNAP | Simulated |
  |---|---|---|
  | 10% | 16.4% | 1.4% |
  | 20% | 26.5% | 24.9% |
  | 30% | 43.5% | 71.4% |

  On the simulated network this switches on sharply between 10% and 30%. On SNAP it
  rises slowly: users inside a circle that contains hubs see a majority early, and
  users in circles without hubs do not see one even at 30%.

## Views partly tied to connectedness (task 5)

Each holder is the top-degree account for its position with probability q, otherwise a
random account. At alpha = 0.85 (mean over 50 draws):

| | q = 0 | q = 0.5 | q = 1 |
|---|---|---|---|
| SNAP, beta = 0: share of 20% view / p* | 20.0% / 49.9% | 26.5% / 42.9% | 34.6% / 31.3% |
| SNAP, beta = 1 | 19.6% / 49.8% | 37.0% / 34.1% | 58.6% / 14.9% |
| Simulated, beta = 0 | 20.0% / 50.0% | 29.4% / 42.8% | 40.9% / 28.8% |
| Simulated, beta = 1 | 20.0% / 50.1% | 42.0% / 31.6% | 69.1% / 5.2% |

Apparent share rises almost in a straight line with q, as expected for a mixture.
p* falls slowly at first and faster as q approaches 1: a weak link between opinion
and connectedness gives little distortion, and most of the effect needs a strong link.
See `figures/partial_views.png`.

## Approximation `p[alpha r + (1 - alpha)]` (task 6)

Top-20% view, beta = 0:

| alpha | SNAP approx | SNAP exact | Simulated approx | Simulated exact |
|---|---|---|---|---|
| 0.95 | 55.5% | 39.1% | 43.4% | 43.4% |
| 0.85 | 51.8% | 34.6% | 40.9% | 40.9% |
| 0.7 | 46.2% | 31.2% | 37.2% | 37.3% |
| 0.5 | 38.7% | 27.8% | 32.3% | 32.4% |

- Largest error over all alpha, beta and p in {0.1, 0.2, 0.3}: **24.8 points on SNAP,
  0.4 points on the simulated network** (mean 13.6 against 0.07).
- Second-largest eigenvalue modulus of P: SNAP 0.9980–0.9992 across beta; simulated
  0.26–0.30. So the expectation in the project update was right, and the effect is
  much larger than a correction: on SNAP the approximation always overestimates.
- Why: `pi = (1 - alpha) sum_k alpha^k u P^k` (u = uniform), and the approximation
  assumes that one feed step after a random jump the view's share is already `p r`.
  On the simulated network it is (45.4% after one step, limit 44.6%). On SNAP it is
  36.4% after one step and still only 45.1% after 60 steps (limit 57.4%): a walker
  dropped at a random account stays inside that account's friend circle and rarely
  reaches the global hubs before the next random jump. (`figures/approximation.png`, middle panel.)
- With only two networks, "error grows as mixing slows" rests on two clusters of
  points. Tasks 9 and 10 below add an exact formula, a bound and a rewiring experiment.

## Convergence (task 7)

Steps for power iteration to reach L1 error 1e-6 (beta = 0, uniform start):

| alpha | SNAP | Simulated |
|---|---|---|
| 1 | not reached in 150 (error still 0.27) | 10 |
| 0.95 | not reached in 150 (5e-06) | 9 |
| 0.85 | 56 | 8 |
| 0.7 | 26 | 7 |
| 0.5 | 13 | 6 |

The eigenvalues of G are 1 and alpha times the other eigenvalues of P, so the rate is
`(alpha |lambda_2|)^k`. On SNAP |lambda_2| is almost 1, so the error follows the
`alpha^k` line and random exposure is the only thing that makes it converge quickly.
On the simulated network |lambda_2| = 0.295 dominates and alpha hardly matters.
See `figures/convergence.png`.

## Further work after the summary above (tasks 9 and 10)

### An exact formula for the approximation error (task 9)

Let `pi1` be the alpha = 1 stationary distribution, `u` the uniform distribution, and
let `a_j` be the weight the view puts on eigenvalue `lambda_j` of P
(`model.spectral_weights`; `a_1 = pi1(S) = p r` and the `a_j` sum to `p`). Then

    exact apparent share = sum_j a_j (1 - alpha) / (1 - alpha lambda_j)
    approximation error  = -alpha (1 - alpha) sum_{j>=2} a_j lambda_j / (1 - alpha lambda_j)
    |error| <= alpha (1 - alpha) |lambda_2| / (1 - alpha |lambda_2|) * sqrt(chi2 * p r (1 - p r))

with `chi2 = (1/n^2) sum_i 1/pi1_i - 1`. Here `|lambda_2|` is the second-largest modulus.

- The formula reproduces the solver to 5 decimals on both networks for every alpha
  (`spectral_error.csv`), so it is a complete explanation of the error, not a fit.
- **On SNAP a handful of eigenvalues do the damage.** At alpha = 0.85 the error is
  17.1 points; the 6 eigenvalues above 0.99 contribute 11.1 of them and the 13 between
  0.9 and 0.99 another 3.9. The other 4,019 eigenvalues contribute 2.1 points in total.
  On the simulated network no eigenvalue exceeds 0.3 and the total is 0.04 points.
- **The bound holds but is loose**: 0.72 against an actual 0.17 on SNAP, 0.014 against
  0.0004 on the simulated network (alpha = 0.85). It is a correct statement that the
  error vanishes as `|lambda_2|` falls, not a sharp estimate.
- **A simple fix.** Follow the first K feed steps exactly and assume mixing afterwards
  (K = 1 is the original approximation). On SNAP at alpha = 0.85 the error is 17.1
  points at K = 1, 3.3 at K = 10, 0.6 at K = 20 and 0.004 at K = 50. On the simulated
  network K = 5 is already exact to 6 decimals.

This answers the "still developing" item in section 4 of the project update. The proof
is the three lines above plus Cauchy–Schwarz and is written out in the docstrings of
`src/model.py`; it still needs to be checked by hand by the group.

### Is it the friend circles or the degrees? (task 10)

We rewired SNAP with degree-preserving edge swaps, so every account keeps its number of
friends and r, the top-20% set and the approximation are all unchanged.

| swaps per friendship | clustering | \|lambda_2\| | top-20% share (alpha = 0.85) | p* | local measure (top 20%) |
|---|---|---|---|---|---|
| 0 (real SNAP) | 0.606 | 0.9992 | 34.6% | 31.3% | 26.5% |
| 0.03 | 0.502 | 0.942 | 39.5% | 27.6% | 27.2% |
| 0.1 | 0.339 | 0.842 | 44.6% | 23.8% | 28.8% |
| 0.3 | 0.130 | 0.628 | 49.0% | 20.7% | 35.6% |
| 1 | 0.064 | 0.506 | 51.4% | 19.1% | 67.1% |
| 3 | 0.067 | 0.376 | 51.8% | 18.8% | 77.7% |

The approximation says 51.8% in every row.

- **Friend circles, not degrees, explain the SNAP results.** With identical degrees the
  apparent share moves from 34.6% to 51.8% as the circles dissolve, and the
  approximation error falls from 17 points to under 0.1.
- **Real community structure protects against the illusion.** In real SNAP the
  best-connected 20% get 35% of exposure and 26% of users see a friend majority; in
  the rewired version with the same degrees they get 52% and 78% of users see a
  majority. The simulated network overstated the effect for this reason.
- **This fills the gap noted in task 6**: error against spectral gap is now a curve
  with eight points per alpha, falling steadily as the gap opens (`figures/rewiring.png`).
- Caveat: one rewiring seed per point, and one real network.

## Differences from the project update

- **Simulated-network numbers reproduce.** Every entry of the update's table (shares
  and p*) is matched to three decimals, and this is now a test.
- **Two figures in the update's text are slightly off** compared with what
  `update_analysis.py` prints: the local measure for the top 20% is 24.9% (the text
  says 24.7%) and for the top 30% it is 71.4% (the text says 71%).
- **"A fast-mixing network keeps the approximation accurate"** is true for the simulated
  network only. The sentence should not be carried over to SNAP.
- **p\* on SNAP is lower at alpha = 1 but higher once alpha < 1** (beta = 0: 15.7% against
  25.0% at alpha = 1; 31.3% against 28.8% at alpha = 0.85). The "3% of accounts fill half of
  what is seen" result (alpha = 1, beta = 1) becomes 4.6% on SNAP.
- **Random views:** the update drew new random views for each setting; here the same
  50 views (seed 2) are reused across settings, so the means and sds differ in the
  third decimal.

## Caveats

- One real network (a 2012 Facebook sample built from ten ego networks) and one simulated one.
- Views are assigned by degree rank or at random; no real opinion data.
- `w_j = d_j^beta` is an assumption about feeds, not a measured ranking rule.
- In task 5 the definition of "partly tied" is one choice among several; a different
  mixing rule would change the shape of the curves against q.
