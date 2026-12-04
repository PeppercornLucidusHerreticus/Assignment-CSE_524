#!/usr/bin/env python3
"""Run the complete analysis.

python src/run_all.py --conn data/connections.csv.gz --coords data/coordinates.csv.gz
"""
import argparse, json, os, sys
sys.path.insert(0, os.path.dirname(__file__))
import networkx as nx
import fly_pipeline as fp

ap = argparse.ArgumentParser()
ap.add_argument("--conn", required=True, help="Connections (Filtered) csv/csv.gz")
ap.add_argument("--coords", required=True, help="Marked Neuron Coordinates csv/csv.gz")
ap.add_argument("--out", default="results")
ap.add_argument("--quick", type=float, default=None, metavar="FRAC",
                help="smoke test: analyse only a random FRAC (0-1) of the neurons")
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)

m = fp.build_edges(a.conn, keep_fraction=a.quick)                  # (d)
nets = fp.write_edgelists(m, a.out)
Gs = {th: nx.from_pandas_edgelist(e, "a", "b") for th, e in nets.items()}
R = {th: {} for th in fp.THS}
for th, G in Gs.items():
    R[th]["basic"] = fp.basic_stats(G)                              # (e)
    R[th]["distance"] = fp.distances(G)                             # (g)
for th, r in fp.degree_plot(Gs, a.out).items(): R[th]["powerlaw"] = r          # (f)
for th, r in fp.knn_plot(Gs, a.out).items(): R[th]["assortativity"] = r        # (h)
coords = fp.load_coords(a.coords)
fit = (100, 1000) if not a.quick else (30, 1000)
for th, r in fp.conn_prob(nets, coords, a.out, fit_range=fit,
                          min_pairs=1000 if not a.quick else 50).items():
    R[th]["conn_prob_distance"] = r                                  # (i)
json.dump(R, open(f"{a.out}/results.json", "w"), indent=2)
print("done ->", a.out)
