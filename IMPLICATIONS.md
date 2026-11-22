# What the findings mean outside the mathematics

A draft for the group to rewrite in its own words. Every claim below is tied to a
numbered result in the paper
([reports/paper/eigenfeed_paper.pdf](reports/paper/eigenfeed_paper.pdf)) and labelled:

- **Proved**: a mathematical statement that holds for every network of this kind.
- **Measured**: a number from our two real networks (tables in
  [results/SUMMARY.md](results/SUMMARY.md); the calculations for this page are in
  `scripts/task16_maths_of_implications.py`).
- **Reading**: what we think it means. This is the part that is opinion.

Notation: p is the true share of accounts holding a view, π(H) its apparent share,
ε = 1 − α the fraction of the feed that is random, λ_j the eigenvalues of the feed matrix.

## 1. Over-representation is a covariance

**Proved** (Proposition 8). For any view,

    apparent share − true share = n × Cov(visibility of an account, whether it holds the view).

A view held by a random set of accounts has expected apparent share exactly p, for
every feed design.

**Measured.** Random 20% views stay within 0.6 points of 20% in all 25 settings of
the main comparison. The best-connected 20% receive 28% to 90%.

**Reading.** Neither the network nor the feed inflates views as such. They inflate
views held by accounts that are visible. How over-represented a real opinion is
depends on how strongly holding it goes with being well connected, and our data
cannot say anything about that.

## 2. The size of the distortion depends on structure and design, not on opinion

**Proved** (Theorem 4). The apparent share is Σ_j a_j (1 − α)/(1 − αλ_j). The view
enters only through the weights a_j; everything else is the network and the feed.

**Measured.** With nobody's view changing, the same 20% of accounts receive 57% of
exposure with a neutral feed, 90% with a popularity-biased one, and 35% or 59% once
15% of the feed is random.

**Reading.** An impression that "most people" hold a view can be produced without
anyone changing their mind. That is the precondition for pluralistic ignorance
(Prentice and Miller 1993) and the spiral of silence (Noelle-Neumann 1974). We show
the precondition, not either effect.

## 3. A small dose of outside exposure has a large effect, and more has less

**Proved** (Proposition 5). The exact formula can be rewritten as

    π(H) = (share with no random exposure) + Σ_{j≥2} a_j × ε / ((1 − λ_j) + ε λ_j).

The factor multiplying a_j rises from 0 to 1 and reaches one half at
ε = (1 − λ_j)/(2 − λ_j). So the part of a view that sits on eigenvalue λ_j is felt once
random exposure passes about 1 − λ_j: at 1% for λ_j = 0.99, at 33% for λ_j = 0.5.
The first-order effect of random exposure is Σ a_j/(1 − λ_j), which is large when
eigenvalues are close to 1.

**Measured.** On the Facebook sample the top-20% view has 13.3 points of (negative)
weight on six eigenvalues above 0.99. At 5% random exposure, 12.7 of those points are
already felt, out of a total drop of 18.3. The initial slope is 250 times what the
simple approximation predicts on Facebook, 4 times on LastFM, and equal to it on the
simulated network.

**Reading.** How much of a feed comes from outside a reader's own network is a strong
lever on who is seen, and most of its effect comes early. This is about exposure only.
A field experiment found that showing people opposing political views increased
polarisation (Bail et al. 2018), so it is not a claim that random exposure improves
anyone's beliefs.

## 4. Communities limit the reach of the best-connected accounts

**Proved** (Proposition 9, Cheeger's inequality, quoted from Levin and Peres). If a set
of accounts S is hard to leave, the second eigenvalue is close to 1:

    1 − λ₂ ≤ 2 × (chance of leaving S in one step).

For a neutral feed that chance is (friendships leaving S)/(sum of degrees in S), which
rewiring inside communities cannot change.

**Measured.** The hardest Facebook community to leave has a 0.18% chance per step,
which forces 1 − λ₂ ≤ 0.0035 (actual: 0.0008). With every account keeping its number
of friends, dissolving the communities raises the top-20% share from 35% to 52% and
the share of users who see that view as a majority among their own friends from 26%
to 77%. Keeping the communities but randomising their insides preserves 72% to 86% of
the gap on Facebook and 44% to 47% on LastFM, depending on how communities are found.

**Reading.** Tight communities are usually discussed as a problem (echo chambers,
"filter bubbles", Pariser 2011). In this model they are also what stops a few hubs from
dominating everyone's feed once there is any exposure from outside. Whether that is
good depends on who the hubs are. It restrains a loud, well-connected minority, and it
equally keeps a well-connected source of accurate information from reaching people.
The mathematics is indifferent between the two.

## 5. Ranking by popularity concentrates exposure

**Proved** (Lemma 1). With no random exposure, an account's share of exposure is
proportional to d_i^β × (sum of d^β over its friends).

**Measured.** On Facebook with β = 1, fewer than 5% of accounts receive half of all
exposure. The gap due to structure grows from 17 to 24 points between β = 0 and 0.5.

**Reading.** The choice of ranking rule is a choice about how unequal attention is, so
it is a question about fairness and voice as well as a technical one.

## What the findings do not show

- **Nothing about belief.** The model measures what is shown, not what is believed or
  done.
- **Nothing about real platforms.** The feed rule d^β is a stand-in. Real ranking uses
  engagement, recency and personal history.
- **Nothing about real opinions.** Views were assigned by degree or at random. When a
  view is only partly tied to connectedness the effect weakens in proportion
  (appendix C of the summary), as point 1 predicts.
- **Only two networks, both old and partial**, and the size of the effect differs
  threefold between them. No single number here is "the" effect.
- **Friendship is treated as mutual.** Follower networks are one-directional; the feed
  matrix is then not similar to a symmetric matrix and none of the proofs apply as
  written.

## A note on the data

Both networks are public research datasets with identities removed. We used only who
is connected to whom, drew no conclusions about any individual, and did not try to
re-identify anyone.

## Sources to check before citing

From memory, not looked up for this draft. Confirm each, including the theorem number
in Levin and Peres, before it goes in the report.

- D. Levin, Y. Peres, *Markov Chains and Mixing Times*, 2nd ed., Theorem 13.10 (Cheeger's inequality).
- D. Prentice, D. Miller (1993), "Pluralistic ignorance and alcohol use on campus",
  *Journal of Personality and Social Psychology*.
- E. Noelle-Neumann (1974), "The spiral of silence: a theory of public opinion",
  *Journal of Communication*.
- E. Pariser (2011), *The Filter Bubble*.
- C. Bail et al. (2018), "Exposure to opposing views on social media can increase
  political polarization", *PNAS*.
- K. Lerman, X. Yan, X.-Z. Wu (2016), "The 'Majority Illusion' in Social Networks",
  *PLoS ONE*. See also [RELATED_WORK.md](RELATED_WORK.md).
