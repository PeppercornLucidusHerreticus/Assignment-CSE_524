"""Part (i): connection probability vs distance. Usage: python part_i.py data/coordinates.csv.gz"""
import sys, json, pandas as pd, fly_assignment2 as f
coords_path = sys.argv[1] if len(sys.argv) > 1 else "data/coordinates.csv.gz"
nets = {th: pd.read_csv(f"out/edgelist_th{th}.txt", sep=" ", header=None, names=["a", "b"]) for th in f.THS}
r = f.conn_prob(nets, f.load_coords(coords_path))
json.dump(r, open("out/part_i.json", "w"), indent=1); print(r)
