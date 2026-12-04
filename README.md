# Assignment #2 – Drosophila Brain Network

Analysis of the FlyWire connectome (reciprocal-connection networks at synapse thresholds 5, 10, 20).

## Contents
- `fly_assignment2.py` – builds the edge lists (part d) and computes parts e–i
- `knn2.py` – k_nn(k) plot and assortativity numbers (part h, final version)
- `part_i.py` – connection probability vs. distance numbers (part i)
- `mkreport.py` – generates `out/report.pdf`
- `out/` – **deliverables**: `edgelist_th{5,10,20}.txt`, figures, JSON results, `report.pdf`
- `data/` – input data (not committed; see `data/README.md`)

## Reproduce
```
pip install -r requirements.txt
# put the two data files in data/ (see data/README.md)
./run_all.sh
```

## Note
The Codex "Connections (Filtered)" file only contains directed connections with >=5 synapses, so every
reciprocal pair has >=10 synapses in total: the th=5 and th=10 networks are identical. Details in `out/report.pdf`.
