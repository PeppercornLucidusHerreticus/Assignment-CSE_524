#!/usr/bin/env python3
"""
Assignment #2 - Drosophila brain network (parts d-i)

Usage:
    pip install pandas numpy scipy networkx matplotlib
    python fly_assignment2.py --conn connections.csv.gz --coords marked_neuron_coordinates.csv.gz

Outputs (in ./out):
    edgelist_th5.txt, edgelist_th10.txt, edgelist_th20.txt     (part d)
    results.json                                               (parts e, f, g, h, i numbers)
    fig_degree_dist.png, fig_knn.png, fig_conn_prob_distance.png
"""
import argparse, json, os, re
import numpy as np, pandas as pd, networkx as nx
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components, shortest_path
from scipy.spatial.distance import cdist

THS = [5, 10, 20]
OUT = "out"
rng = np.random.default_rng(0)


# ----------------------------------------------------------------- part d
def build_edges(conn_path):
    df = pd.read_csv(conn_path)
    cols = list(df.columns)
    pre, post = cols[0], cols[1]                     # first two columns = pre/post ids
    syn = [c for c in cols if "syn_count" in c.lower()][0]
    print("using columns:", pre, post, syn)
    # sum synapses over neuropils -> one weight per directed pair
    d = df.groupby([pre, post], sort=False)[syn].sum().reset_index()
    d.columns = ["a", "b", "w"]
    d = d[d.a != d.b]
    rev = d.rename(columns={"a": "b", "b": "a", "w": "w_rev"})
    m = d.merge(rev, on=["a", "b"], how="inner")    # both directions must exist
    m = m[m.a < m.b].copy()                          # each undirected link once
    m["tot"] = m.w + m.w_rev                         # sum of both directions
    return m


def write_edgelists(m):
    os.makedirs(OUT, exist_ok=True)
    nets = {}
    for th in THS:
        e = m[m.tot >= th][["a", "b"]]
        e.to_csv(f"{OUT}/edgelist_th{th}.txt", sep=" ", header=False, index=False)
        nets[th] = e
        print(f"th={th}: {len(e)} links")
    return nets


# ----------------------------------------------------------------- part e
def basic_stats(G):
    N, E = G.number_of_nodes(), G.number_of_edges()
    cl = nx.clustering(G)
    vals = [cl[n] for n in G if G.degree(n) > 1]     # ignore degree-1 nodes
    return dict(N=N, E=E, avg_degree=2 * E / N, avg_clustering=float(np.mean(vals)))


# ----------------------------------------------------------------- part f
def powerlaw_fit(deg, kmin_candidates=None):
    """Continuous MLE (Clauset-Shalizi-Newman), kmin chosen by min KS distance."""
    x = np.sort(np.asarray(deg, float))
    cands = kmin_candidates if kmin_candidates is not None else np.unique(x)[:-20]
    best = None
    for kmin in cands:
        t = x[x >= kmin]
        if len(t) < 50:
            continue
        g = 1 + len(t) / np.sum(np.log(t / (kmin - 0.5)))
        cdf_emp = np.arange(1, len(t) + 1) / len(t)
        cdf_mod = 1 - ((t) / (kmin - 0.5)) ** (1 - g)
        ks = np.max(np.abs(cdf_emp - cdf_mod))
        if best is None or ks < best[0]:
            best = (ks, kmin, g, len(t))
    return dict(ks=best[0], kmin=float(best[1]), gamma=float(best[2]), n_tail=int(best[3]))


def degree_plot(Gs):
    plt.figure(figsize=(6, 5))
    res = {}
    for th, G in Gs.items():
        deg = np.array([d for _, d in G.degree()])
        bins = np.unique(np.logspace(0, np.log10(deg.max() + 1), 40).astype(int))
        h, edges = np.histogram(deg, bins=bins, density=True)
        ctr = np.sqrt(edges[:-1] * (edges[1:] - 1 + 1e-9))
        ok = h > 0
        plt.loglog(ctr[ok], h[ok], "o-", ms=4, label=f"th={th}")
        res[th] = powerlaw_fit(deg)
    plt.xlabel("degree k"); plt.ylabel("P(k) (log-binned)"); plt.legend()
    plt.tight_layout(); plt.savefig(f"{OUT}/fig_degree_dist.png", dpi=200); plt.close()
    return res


# ----------------------------------------------------------------- part g
def distances(G, n_src=1500):
    """Giant component; avg distance from sampled BFS sources (exact if comp small).
    Diameter = max eccentricity found (sampled sources + double sweeps) -> lower bound."""
    comp = max(nx.connected_components(G), key=len)
    H = G.subgraph(comp)
    nodes = list(H.nodes()); idx = {n: i for i, n in enumerate(nodes)}
    n = len(nodes)
    rows = [idx[u] for u, v in H.edges()]; cols = [idx[v] for u, v in H.edges()]
    A = csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(n, n)); A = A + A.T
    src = np.arange(n) if n <= n_src else rng.choice(n, n_src, replace=False)
    tot, cnt, diam, far = 0.0, 0, 0, None
    for s in range(0, len(src), 100):
        D = shortest_path(A, method="D", unweighted=True, indices=src[s:s + 100])
        tot += D.sum(); cnt += D.size
        if D.max() > diam:
            diam = int(D.max()); far = int(src[s:s + 100][np.unravel_index(D.argmax(), D.shape)[0]])
    for _ in range(5):                               # double sweep refinement
        D = shortest_path(A, method="D", unweighted=True, indices=[far])
        if D.max() > diam: diam = int(D.max())
        far = int(D.argmax())
    N = G.number_of_nodes()
    avg = tot / cnt
    return dict(giant_size=n, avg_distance=avg, diameter_lower_bound=diam,
                lnN=float(np.log(N)), lnlnN=float(np.log(np.log(N))),
                sampled_sources=int(len(src)))


# ----------------------------------------------------------------- part h
def knn_plot(Gs):
    plt.figure(figsize=(6, 5)); res = {}
    for th, G in Gs.items():
        deg = dict(G.degree())
        ann = nx.average_neighbor_degree(G)
        by = {}
        for n, k in deg.items(): by.setdefault(k, []).append(ann[n])
        ks = np.array(sorted(by)); kn = np.array([np.mean(by[k]) for k in ks])
        plt.loglog(ks, kn, "o", ms=3, label=f"th={th}")
        slope = np.polyfit(np.log(ks), np.log(kn), 1)[0]
        res[th] = dict(pearson_r=float(nx.degree_assortativity_coefficient(G)),
                       knn_loglog_slope=float(slope))
    plt.xlabel("k"); plt.ylabel("k_nn(k)"); plt.legend()
    plt.tight_layout(); plt.savefig(f"{OUT}/fig_knn.png", dpi=200); plt.close()
    return res


# ----------------------------------------------------------------- part i
def load_coords(path):
    c = pd.read_csv(path)
    idc = [x for x in c.columns if "root_id" in x.lower()][0]
    low = {x.lower(): x for x in c.columns}
    if all(k in low for k in "xyz"):
        xyz = c[[low["x"], low["y"], low["z"]]].to_numpy(float)
    else:
        pc = [x for x in c.columns if "position" in x.lower() or "coord" in x.lower()][0]
        xyz = np.array([[float(v) for v in re.findall(r"-?\d+\.?\d*", str(s))[:3]] for s in c[pc]])
    # Codex coordinates are in voxels of 4 x 4 x 40 nm -> convert to micrometres.
    # (If your file is already in nm/um, change SCALE.)
    SCALE = np.array([4, 4, 40]) / 1000.0
    xyz = xyz * SCALE
    g = pd.DataFrame(xyz, columns=list('xyz')); g['id'] = c[idc].astype(np.int64).values
    g = g.groupby('id').mean()          # several marked points per neuron -> average
    return dict(zip(g.index, g.to_numpy()))


def conn_prob(nets, coords, nbins=40):
    lo, hi = -1.0, 3.0                                # log10 um (0.1 um .. 1000 um); adjust if needed
    edges = np.linspace(lo, hi, nbins + 1)
    plt.figure(figsize=(6, 5)); res = {}
    for th, e in nets.items():
        ids = sorted(set(e.a) | set(e.b))
        ids = [i for i in ids if i in coords]
        P = np.array([coords[i] for i in ids], np.float32)
        pos = {i: k for k, i in enumerate(ids)}
        n = len(ids)
        den = np.zeros(nbins)
        B = 400
        for s in range(0, n, B):                      # all pairs j>i, chunked
            blk = P[s:s + B]
            D = cdist(blk, P[s:], "euclidean").astype(np.float32)
            ii, jj = np.indices(D.shape)
            mask = (jj + s) > (ii + s)
            d = D[mask]; d = d[d > 0]
            b = np.floor((np.log10(d) - lo) / (hi - lo) * nbins).astype(int)
            b = b[(b >= 0) & (b < nbins)]
            den += np.bincount(b, minlength=nbins)
        ee = e[e.a.isin(pos) & e.b.isin(pos)]
        dd = np.linalg.norm(P[[pos[a] for a in ee.a]] - P[[pos[b] for b in ee.b]], axis=1)
        b = np.floor((np.log10(dd[dd > 0]) - lo) / (hi - lo) * nbins).astype(int)
        b = b[(b >= 0) & (b < nbins)]
        num = np.bincount(b, minlength=nbins)
        ctr = 10 ** ((edges[:-1] + edges[1:]) / 2)
        ok = (den >= 1000) & (num > 0)   # ignore bins with too few pairs
        p = num[ok] / den[ok]
        plt.loglog(ctr[ok], p, "o" if th!=5 else "s", ms=5 if th==5 else 3.5, mfc="none" if th==5 else None, label=f"th={th}")
        np.save(f"{OUT}/cp_th{th}.npy", np.c_[ctr[ok], p, num[ok], den[ok]])
        # power-law exponent by least squares on log-log (edit FIT_RANGE to the straight part)
        FIT = (ctr[ok] > 100) & (ctr[ok] < 1000)   # far-field regime
        a = np.polyfit(np.log10(ctr[ok][FIT]), np.log10(p[FIT]), 1)
        plt.loglog(ctr[ok][FIT], 10 ** np.polyval(a, np.log10(ctr[ok][FIT])), "--", lw=1)
        res[th] = dict(alpha=float(-a[0]), nodes_with_coords=n,
                       links_used=int(len(ee)), fit_range_um=[100, 1000])
    plt.xlabel("distance d (um)"); plt.ylabel("connection probability p(d)"); plt.legend()
    plt.tight_layout(); plt.savefig(f"{OUT}/fig_conn_prob_distance.png", dpi=200); plt.close()
    return res


# ----------------------------------------------------------------- main
if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--conn", required=True)
    ap.add_argument("--coords", required=True)
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)

    m = build_edges(a.conn)
    nets = write_edgelists(m)                                          # d
    Gs = {th: nx.from_pandas_edgelist(e, "a", "b") for th, e in nets.items()}

    results = {th: {} for th in THS}
    for th, G in Gs.items():
        results[th]["basic"] = basic_stats(G)                          # e
        results[th]["distance"] = distances(G)                         # g
    for th, r in degree_plot(Gs).items(): results[th]["powerlaw"] = r  # f
    for th, r in knn_plot(Gs).items(): results[th]["assortativity"] = r  # h
    for th, r in conn_prob(nets, load_coords(a.coords)).items():       # i
        results[th]["conn_prob_distance"] = r

    json.dump(results, open(f"{OUT}/results.json", "w"), indent=2)
    print(json.dumps(results, indent=2))
