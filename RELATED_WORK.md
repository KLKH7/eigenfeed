# Related work and where this project sits

Compiled November 2026 from a web search. Descriptions are from abstracts and
summaries, not from a close reading of each paper, so check the source before
citing any of them in the report.

## The majority illusion (the local measure)

- **Lerman, Yan, Wu (2016), "The 'Majority Illusion' in Social Networks."** The original
  paper: a trait held by a few well-connected nodes can look like the majority in most
  neighbourhoods. https://arxiv.org/abs/1506.03022
- **Grandi, Kanesh, Lisowski, Ramanujan, Turrini (2022–23), "On the Complexity of
  Majority Illusion in Social Networks" / "Identifying and Eliminating Majority Illusion".**
  Deciding whether a network admits a majority illusion, and removing one by editing
  edges, are NP-complete in general. https://arxiv.org/abs/2205.02056
- **Dippel, Dupré la Tour, Niu, Roy, Vetta (AAAI 2025), "Eliminating Majority Illusion is
  Easy."** Fully removing the illusion by adding or deleting edges is polynomial-time;
  partial elimination is hard. https://arxiv.org/abs/2407.20187
- **Fioravantes et al. (2025), "Eliminating Majority Illusions."** A more practical
  model of the elimination problem. https://arxiv.org/abs/2502.14353
- **Venema-Los, Christoff, Grossi (2025), "On the graph theory of majority illusions"**
  (Autonomous Agents and Multi-Agent Systems). No network structure guarantees that most
  agents see the true majority; experiments across graph classes.
  https://link.springer.com/article/10.1007/s10458-025-09720-w
- **Gehlot et al. (2025 preprint).** A continuous "perception gap index" generalising
  the majority illusion. https://arxiv.org/abs/2511.12106
- **2026 preprints:** "What Makes Majority Illusion Easy to Detect?"
  (https://arxiv.org/abs/2606.04260) and "Majority Illusions in Large Random Networks"
  (https://arxiv.org/abs/2607.22132), the latter reporting that illusions become
  unlikely in large random graphs and disappear under majority updates.

## Friendship paradox and perception bias

- **Alipourfard, Nettasinghe, Abeliuk, Krishnamurthy, Lerman (2020), "Friendship paradox
  biases perceptions in directed networks"** (Nature Communications). Explains perception
  bias through the friendship paradox and gives a polling method that recovers the true
  prevalence. https://www.nature.com/articles/s41467-020-14394-x
- **Nettasinghe et al. (2022), "Estimating Exposure to Information on Social Networks."**
  Compares uniform and friendship-paradox-based sampling for estimating exposure.
  https://arxiv.org/abs/2207.05980

## Minority visibility in rankings

- **Karimi et al. (2018), "Homophily influences ranking of minorities in social
  networks"** (Scientific Reports). Homophily and group size decide whether minorities
  rank above or below their share. https://doi.org/10.1038/s41598-018-29405-7
- **Espín-Noboa, Wagner, Strohmaier, Karimi (2022), "Inequality and inequity in
  network-based ranking and recommendation algorithms"** (Scientific Reports). PageRank
  and Who-to-Follow can reduce, replicate or amplify minority representation depending
  on homophily. https://arxiv.org/abs/2110.00072
- **Karimi et al. (2022), "Minorities in networks and algorithms."** A review covering
  visibility, perception bias and network algorithms together. https://arxiv.org/abs/2206.07113

## Feed ranking and amplification

- **Milli et al. (2023), engagement-based ranking on Twitter.** An audit finding that
  engagement ranking amplifies emotionally charged, out-group hostile content relative
  to a chronological feed. https://arxiv.org/abs/2305.16941
- **"Rewarding Engagement and Personalization in Popularity-Based Rankings Amplifies
  Extremism and Polarization" (2025).** Simulation plus human experiments on
  popularity-based ranking. https://arxiv.org/abs/2510.24354

## What is different here

1. **A global exposure measure.** Most of the majority-illusion literature studies the
   local measure (what fraction of *my friends* hold a view). We measure what a
   browsing user actually sees over time, the stationary distribution of a walk, and
   compare it with the local measure on the same networks.
2. **Two design knobs in one model.** The popularity boost β and random exposure α play
   the roles of engagement ranking and of a "discover"/chronological component, so the
   feed-design literature and the network-structure literature meet in one matrix `G`.
3. **Mixing speed as the control variable.** The ranking papers above explain minority
   visibility through homophily and group size. Our results point to a related but
   more general quantity, the spectral gap: on SNAP the same degree sequence gives a
   35% or a 52% apparent share depending only on whether friend circles are intact
   (task 10), and an exact eigenvalue formula says which eigenvalues are responsible
   (task 9).

We did not find a paper that states the task 9 formula or runs the task 10 experiment
for this model, but the search was short. Treat novelty as unverified.

## Directions the literature suggests

- **Homophily.** Assign views by community instead of by degree (SNAP comes with ego
  circles) and ask when a view concentrated in one circle looks global. This connects
  directly to Karimi et al. and Espín-Noboa et al.
- **Directed networks.** Twitter-style follower graphs (SNAP has ego-Twitter). The exact
  formula `π_i ∝ w_i s_i` relies on symmetry and fails there, as the
  respondent-driven-sampling literature notes.
- **Interventions.** The elimination papers edit edges. In our model the natural
  question is the smallest change to α or β (or the fewest rewired edges) that brings
  apparent share within a tolerance of the true share.
- **Correcting the estimate.** Following Alipourfard et al., can a user recover the
  true prevalence from what they see, given α and β?
- **More real networks.** One 2012 Facebook sample is thin; the spectral-gap claim
  should be checked on several networks with different community structure.
