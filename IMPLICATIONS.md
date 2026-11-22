# What the findings mean outside the mathematics

A draft for the group to rewrite in its own words. It says what the results suggest
about social media and public life, and, just as carefully, what they do not show.
Numbers are from [results/SUMMARY.md](results/SUMMARY.md).

## The finding in one paragraph

What a person sees online is not a fair sample of what people think. In our model the
share of a feed taken up by a view depends on who holds it, how the feed ranks posts,
and how the friendship network is arranged. A view held by the best-connected 20% of
accounts fills 57% of what is seen on the Facebook sample with a neutral feed and 90%
with a feed that favours popular accounts. In the second case fewer than 5% of accounts
supply half of everything seen. Showing people a random post 15% of the time brings
those figures down to 35% and 59%.

## Four things this suggests

**1. "What everyone is saying" can be a property of the network, not of opinion.**
The same 20% of people can look like 35% or 90% of the conversation without anyone
changing their mind. This is the setting for what social scientists call pluralistic
ignorance (privately disagreeing with a norm while believing most others accept it,
Prentice and Miller 1993) and the spiral of silence (people who think they are in the
minority speak less, Noelle-Neumann 1974). Our results do not show either effect. They
show that the raw material for them, a distorted picture of where the majority lies,
can be produced by structure alone. That matters for how much weight anyone should put
on a trending topic, a pile-on, or the feeling that "everyone" holds a view.

**2. Feed design is a choice with distributional consequences.** The two dials in the
model are dials that platforms actually have: how much ranking rewards accounts that
are already popular, and how much of the feed comes from outside a person's network.
Moving them changes who gets heard by tens of percentage points. A small dose of
random exposure does most of the work: the first 5% removes 18 points on the Facebook
sample, the next 45% only 11 more. So "how should a feed be ranked" is not a purely
technical question. It decides how concentrated attention is, and that is a question
about fairness and voice.

**3. Tight communities cut both ways.** Public discussion usually treats clustered
networks as a problem: echo chambers, filter bubbles (Pariser 2011). Our results add
a complication. Once there is any exposure from outside the network, it is the
community structure of the real networks that stops the best-connected accounts from
dominating: rewire the Facebook sample so that communities dissolve but everyone keeps
the same number of friends, and the top 20% go from 35% of exposure to 52%. In the
same rewired network 77% of users see that view as the majority among their own
friends, against 26% in the real one. Communities limit how far a few hubs reach.
Whether that is good depends on who the hubs are: it restrains a loud, well-connected
minority, and it equally keeps a well-connected source of accurate information from
reaching people.

**4. Being well connected is not being representative.** The accounts that dominate
exposure in the model are simply the ones with the most friends. In real life,
connectedness tracks things like fame, money, organisation and time spent online. If
any of those go with particular views, those views will look more common than they
are. The mechanism does not care whether the over-represented group is an elite, a
coordinated campaign or an enthusiastic fan base, which is why it is worth
understanding in general.

## What the findings do not show

- **Nothing about belief.** The model measures what is shown, not what is believed or
  done. Seeing more of a view may persuade, annoy or do nothing. One field experiment
  found that showing people opposing political views made them more polarised, not less
  (Bail et al. 2018), so "more random exposure" should not be read as "better
  informed" or "less divided".
- **Nothing about real platforms.** The feed rule (weight d^β) is a stand-in. Real
  ranking uses engagement, recency and personal history, which we do not model.
- **Nothing about real opinions.** We assigned the view to the best-connected accounts
  or at random. We have no data on what anyone in these networks thinks. In practice
  views are only partly tied to connectedness, and the effect weakens in proportion
  (appendix C of the summary).
- **Only two networks, both old and partial.** A 2012 Facebook sample built from ten
  people's friend lists and a Last.fm sample. The size of the effect differs threefold
  between them, so no single number here should be quoted as "the" effect.
- **Friendship is treated as mutual.** Follower networks such as X or Instagram are
  one-directional, and the mathematics here does not cover them.

## A note on the data

Both networks are public research datasets with identities removed. We used only who
is connected to whom, drew no conclusions about any individual, and did not try to
re-identify anyone. Network data can reveal more than it appears to, so we think this
restraint should be stated rather than assumed.

## Sources to check before citing

These are from memory, not looked up for this draft. Confirm each before it goes in
the report.

- D. Prentice, D. Miller (1993), "Pluralistic ignorance and alcohol use on campus",
  *Journal of Personality and Social Psychology*.
- E. Noelle-Neumann (1974), "The spiral of silence: a theory of public opinion",
  *Journal of Communication*.
- E. Pariser (2011), *The Filter Bubble*.
- C. Bail et al. (2018), "Exposure to opposing views on social media can increase
  political polarization", *PNAS*.
- K. Lerman, X. Yan, X.-Z. Wu (2016), "The 'Majority Illusion' in Social Networks",
  *PLoS ONE*. See also [RELATED_WORK.md](RELATED_WORK.md).
