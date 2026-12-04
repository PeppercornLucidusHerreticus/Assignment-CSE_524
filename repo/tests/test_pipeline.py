import os, sys
import pandas as pd, networkx as nx
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
import fly_pipeline as fp


def make(tmp_path):
    # assignment example (A<->B: 3+4 and 1), one-way C->D, strong E<->F, medium G<->H, self-loop A->A
    rows = [("A", "B", "R1", 3), ("A", "B", "R2", 4), ("B", "A", "R2", 1),
            ("C", "D", "R1", 50),
            ("E", "F", "R1", 30), ("F", "E", "R1", 25),
            ("G", "H", "R1", 8), ("H", "G", "R1", 9), ("A", "A", "R1", 99)]
    p = tmp_path / "c.csv"
    pd.DataFrame(rows, columns=["pre_root_id", "post_root_id", "neuropil", "syn_count"]).to_csv(p, index=False)
    return p


def test_edges(tmp_path):
    m = fp.build_edges(make(tmp_path))
    pairs = {(r.a, r.b): r.tot for r in m.itertuples()}
    assert pairs == {("A", "B"): 8, ("E", "F"): 55, ("G", "H"): 17}   # one-way and self-loop excluded
    assert len(m[m.tot >= 5]) == 3 and len(m[m.tot >= 10]) == 2 and len(m[m.tot >= 20]) == 1


def test_stats_and_distances():
    G = nx.karate_club_graph()
    s = fp.basic_stats(G)
    assert s["N"] == 34 and s["E"] == 78
    assert abs(s["avg_degree"] - 2 * 78 / 34) < 1e-9
    d = fp.distances(G)
    assert d["diameter_lower_bound"] == 5 and 2.3 < d["avg_distance"] < 2.6
