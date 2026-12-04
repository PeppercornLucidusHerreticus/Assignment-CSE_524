# Drosophila whole-brain network analysis (FlyWire)

Builds undirected networks of *mutually* connected neurons from the FlyWire connectome
(synapse thresholds 5, 10, 20) and computes: nodes / average degree / clustering, degree
distributions (power-law tail fit), average distance and diameter, degree correlations
k_nn(k), and connection probability versus physical distance.

```
src/fly_pipeline.py   all analysis functions
src/run_all.py        entry point: data -> edge lists, figures, results.json
src/make_report.py    results/ -> report.pdf (no recomputation)
tests/                unit tests (edge construction rules, stats, distances)
data/                 put the downloaded datasets here (not committed, too large)
results/              committed results of the full run: edgelist_th5/10/20.txt,
                      fig_*.png, results.json
report.pdf            the written report answering parts e-i
```

## Quick start

```bash
git clone https://github.com/<your-user>/<your-repo>.git
cd <your-repo>
python -m venv .venv && source .venv/bin/activate     # Windows: .venv\Scripts\activate
pip install -r requirements.txt
```

1. Download the two datasets from <https://codex.flywire.ai/api/download> into `data/`
   (see `data/README.md`): **Connections (Filtered)** and **Marked Neuron Coordinates**.
2. Run:

```bash
python src/run_all.py --conn data/connections.csv.gz --coords data/coordinates.csv.gz
python src/make_report.py
```

`run_all.py` writes to `results/` (overwriting the committed copy with identical numbers):
`edgelist_th5.txt`, `edgelist_th10.txt`, `edgelist_th20.txt` (lines `id_1 id_2`), three figures
and `results.json`. `make_report.py` (optionally `--repo-url URL` to append the repository link at the end of the report) only reads `results/` and writes `report.pdf`; the tables and
figures come from the results, while the interpretation text was written for this dataset's
results (so re-check it if you change thresholds or data).
Use `--out some_dir` with `run_all.py` (and `--results some_dir` with `make_report.py`) to keep
a test run separate from the committed results.

**Smoke test (about 1 minute):** add `--quick 0.25 --out /tmp/quick` to `run_all.py` to analyse a random 25% of
neurons. Results from this mode are *not* the real results.

**Unit tests:** `python -m pytest tests` (or call the test functions manually).

## Method notes

* Synapses are summed over neuropils per directed pair; a link exists only if both directions
  exist; its weight is the sum over both directions; each link is written once.
* The filtered dataset already contains only directed connections with >= 5 synapses, so a
  reciprocal pair always has total >= 10: **the th=5 and th=10 networks are identical.**
* Clustering average ignores degree-1 nodes.
* Degree-tail exponent: continuous maximum-likelihood fit with k_min chosen by minimum KS
  distance. No goodness-of-fit test is run.
* Average distance uses 1,500 sampled BFS sources on the giant component; the diameter is a
  lower bound.
* Coordinates: several marked points per neuron are averaged; voxels (4x4x40 nm) are converted to
  micrometres. Connection probability is computed over all pairs of each network's nodes in 40
  log-spaced distance bins (0.1 um - 1000 um); the far-field exponent is fitted on 100-1000 um.
* Runtime on the full data: about 15-20 min on one core, around 3 GB RAM peak
  (the all-pairs distance step is chunked).
