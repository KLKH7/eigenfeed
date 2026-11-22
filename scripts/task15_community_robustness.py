"""Task 15: does the "which structure" answer depend on how we find communities?

Task 12 split each network into communities once (Louvain, seed 1) and found
that rewiring inside communities leaves 86% of the gap on SNAP Facebook and 46%
on LastFM. Community detection is not unique: another seed or another method
gives a different split. Here we repeat the within-community rewiring for

    - the Louvain method with five different seeds, and
    - a second method, greedy modularity maximisation (Clauset-Newman-Moore),

and report how much the surviving share of the gap moves.
"""

import networkx as nx
import pandas as pd

from scripts import task10_rewiring, task12_which_structure
from src import networks

RESULTS = networks.REPO_ROOT / "results"

LOUVAIN_SEEDS = [1, 2, 3, 4, 5]
REWIRING_SEEDS = [1, 2, 3]      # task 12 showed the rewiring itself adds almost no noise
ALPHA = 0.85


def partitions(graph):
    """(label, list of communities) for every way of splitting the network that we try."""
    for seed in LOUVAIN_SEEDS:
        yield f"louvain seed {seed}", nx.community.louvain_communities(graph, seed=seed)
    yield "greedy modularity", nx.community.greedy_modularity_communities(graph)


def membership(communities):
    """Dict account -> number of its community."""
    return {account: number for number, members in enumerate(communities) for account in members}


def gap(graph):
    """Shortcut minus exact share of the top-20% view at alpha = ALPHA, beta = 0."""
    rows = task10_rewiring.measure_graph(graph, 0.0, 0)
    return next(row["error"] for row in rows if row["alpha"] == ALPHA)


def robustness_table(name):
    load = task12_which_structure.GRAPHS[name]
    original = load()
    original_gap = gap(original)
    rows = []
    for label, communities in partitions(original):
        community_of = membership(communities)
        facts = task12_which_structure.community_facts(name, original, communities, community_of)
        gaps = []
        for seed in REWIRING_SEEDS:
            rewired = task12_which_structure.restricted_rewiring(load(), community_of, "within", seed)
            gaps.append(gap(rewired))
        gaps = pd.Series(gaps)
        rows.append({
            "network": name, "partition": label,
            "communities": facts["communities"],
            "modularity": facts["modularity"],
            "share_inside": facts["share_inside"],
            "gap_original": original_gap,
            "gap_within_mean": gaps.mean(),
            "gap_within_sd": gaps.std(ddof=0),
            "surviving_share": gaps.mean() / original_gap,
        })
        print(f"done: {name}, {label}", flush=True)
    return pd.DataFrame(rows)


def main():
    pd.set_option("display.width", 250)
    table = pd.concat([robustness_table(name) for name in task12_which_structure.GRAPHS])
    table.to_csv(RESULTS / "community_robustness.csv", index=False)
    print(table.round(4).to_string(index=False), "\n")
    spread = table.groupby("network", sort=False)["surviving_share"].agg(["min", "max", "mean"])
    print(spread.round(3))


if __name__ == "__main__":
    main()
