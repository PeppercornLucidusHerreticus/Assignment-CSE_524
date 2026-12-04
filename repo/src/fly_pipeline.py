"""
Drosophila brain network analysis (FlyWire connectome).

Stages (all driven by run_all.py):
  build_edges / write_edgelists  -> undirected mutual-connection networks for thresholds 5, 10, 20
  basic_stats                    -> N, <k>, clustering
  degree_plot / powerlaw_fit     -> degree distributions and tail exponent
  distances                      -> average distance, diameter (sampled BFS)
  knn_plot                       -> k_nn(k) and assortativity
  conn_prob                      -> connection probability vs physical distance
"""
import re
import numpy as np, pandas as pd, networkx as nx
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path
from scipy.spatial.distance import cdist

THS = [5, 10, 20]
rng = np.random.default_rng(0)


# ------------------------------------------------------------ (d) edge lists
def build_edges(conn_path, keep_fraction=None):
    """Return DataFrame [a, b, w, w_rev, tot] of mutual pairs (a<b) with summed synapses.
    keep_fraction (0-1): only for quick tests, keeps a random subset of neurons."""
    df = pd.read_csv(conn_path)
    pre, post = df.columns[0], df.columns[1]
    syn = [c for c in df.columns if "syn_count" in c.lower()][0]
    d = df.groupby([pre, post], sort=False)[syn].sum().reset_index()
    d.columns = ["a", "b", "w"]
    d = d[d.a != d.b]
    if keep_fraction:
        ids = d.a.unique()
        keep = set(rng.choice(ids, int(len(ids) * keep_fraction), replace=False))
        d = d[d.a.isin(keep) & d.b.isin(keep)]
    rev = d.rename(columns={"a": "b", "b": "a", "w": "w_rev"})
    m = d.merge(rev, on=["a", "b"], how="inner")      # both directions present
    m = m[m.a < m.b].copy()                            # each undirected link once
    m["tot"] = m.w + m.w_rev                           # synapses summed over both directions
    return m


def write_edgelists(m, out):
    nets = {}
    for th in THS:
        e = m[m.tot >= th][["a", "b"]]
        e.to_csv(f"{out}/edgelist_th{th}.txt", sep=" ", header=False, index=False)
        nets[th] = e
        print(f"th={th}: {len(e)} links")
    return nets


# ------------------------------------------------------------ (e)
def basic_stats(G):
    N, E = G.number_of_nodes(), G.number_of_edges()
    cl = nx.clustering(G)
    vals = [cl[n] for n in G if G.degree(n) > 1]       # ignore degree-1 nodes
    return dict(N=N, E=E, avg_degree=2 * E / N, avg_clustering=float(np.mean(vals)))


# ------------------------------------------------------------ (f)
def powerlaw_fit(deg):
    """Continuous MLE with kmin chosen by minimum KS distance (Clauset-Shalizi-Newman)."""
    x = np.sort(np.asarray(deg, float))
    best = None
    for kmin in np.unique(x)[:-20]:
        t = x[x >= kmin]
        if len(t) < 50:
            continue
        g = 1 + len(t) / np.sum(np.log(t / (kmin - 0.5)))
        ks = np.max(np.abs(np.arange(1, len(t) + 1) / len(t) - (1 - (t / (kmin - 0.5)) ** (1 - g))))
        if best is None or ks < best[0]:
            best = (ks, kmin, g, len(t))
    if best is None:
        return dict(ks=None, kmin=None, gamma=None, n_tail=0)
    return dict(ks=float(best[0]), kmin=float(best[1]), gamma=float(best[2]), n_tail=int(best[3]))


def degree_plot(Gs, out):
    plt.figure(figsize=(6, 5)); res = {}
    for th, G in Gs.items():
        deg = np.array([d for _, d in G.degree()])
        bins = np.unique(np.logspace(0, np.log10(deg.max() + 1), 40).astype(int))
        h, edges = np.histogram(deg, bins=bins, density=True)
        ctr = np.sqrt(edges[:-1] * (edges[1:] - 1 + 1e-9)); ok = h > 0
        plt.loglog(ctr[ok], h[ok], "o-", ms=4, label=f"th={th}")
        res[th] = powerlaw_fit(deg)
    plt.xlabel("degree k"); plt.ylabel("P(k) (log-binned)"); plt.legend()
    plt.tight_layout(); plt.savefig(f"{out}/fig_degree_dist.png", dpi=200); plt.close()
    return res


# ------------------------------------------------------------ (g)
def distances(G, n_src=1500):
    """Giant component. Average distance from sampled BFS sources (exact if component small);
    diameter = max eccentricity found (sampled sources + double sweeps) -> lower bound."""
    comp = max(nx.connected_components(G), key=len)
    H = G.subgraph(comp)
    nodes = list(H.nodes()); idx = {n: i for i, n in enumerate(nodes)}; n = len(nodes)
    r = [idx[u] for u, v in H.edges()]; c = [idx[v] for u, v in H.edges()]
    A = csr_matrix((np.ones(len(r)), (r, c)), shape=(n, n)); A = A + A.T
    src = np.arange(n) if n <= n_src else rng.choice(n, n_src, replace=False)
    tot, cnt, diam, far = 0.0, 0, 0, int(src[0])
    for s in range(0, len(src), 100):
        D = shortest_path(A, method="D", unweighted=True, indices=src[s:s + 100])
        tot += D.sum(); cnt += D.size
        if D.max() > diam:
            diam = int(D.max()); far = int(src[s:s + 100][np.unravel_index(D.argmax(), D.shape)[0]])
    for _ in range(5):
        D = shortest_path(A, method="D", unweighted=True, indices=[far])
        diam = max(diam, int(D.max())); far = int(D.argmax())
    N = G.number_of_nodes()
    return dict(giant_size=n, avg_distance=tot / cnt, diameter_lower_bound=diam,
                lnN=float(np.log(N)), lnlnN=float(np.log(np.log(N))), sampled_sources=int(len(src)))


# ------------------------------------------------------------ (h)
def knn_plot(Gs, out):
    fig, ax = plt.subplots(figsize=(6.5, 5)); res = {}
    for th, c, mk in [(5, "tab:blue", "s"), (10, "tab:green", "o"), (20, "tab:red", "o")]:
        G = Gs[th]
        deg = dict(G.degree()); ann = nx.average_neighbor_degree(G); by = {}
        for n, k in deg.items(): by.setdefault(k, []).append(ann[n])
        ks = np.array(sorted(by)); kn = np.array([np.mean(by[k]) for k in ks])
        if th != 5: ax.loglog(ks, kn, ".", ms=3, color=c, alpha=.35)
        k = np.array(list(deg.values())); a = np.array([ann[n] for n in deg])
        b = np.unique(np.logspace(0, np.log10(k.max() + 1), 25).astype(int)); idx = np.digitize(k, b)
        x, y = [], []
        for i in range(1, len(b)):
            s = idx == i
            if s.sum() >= 5: x.append(k[s].mean()); y.append(a[s].mean())
        ax.loglog(x, y, "-" + mk, color=c, mfc="none" if th == 5 else c, ms=5, label=f"th={th} (log-binned)")
        res[th] = dict(pearson_r=float(nx.degree_assortativity_coefficient(G)),
                       slope_all_k=float(np.polyfit(np.log(ks), np.log(kn), 1)[0]),
                       slope_logbinned=float(np.polyfit(np.log(x), np.log(y), 1)[0]),
                       knn_k1=float(kn[0]), knn_kmax=float(kn[-1]), kmax=int(ks[-1]))
    ax.set_xlabel("k"); ax.set_ylabel("k_nn(k)"); ax.legend()
    ax.set_title("small dots: k_nn(k) for each k; lines: log-binned")
    plt.tight_layout(); plt.savefig(f"{out}/fig_knn.png", dpi=200); plt.close()
    return res


# ------------------------------------------------------------ (i)
def load_coords(path):
    c = pd.read_csv(path)
    idc = [x for x in c.columns if "root_id" in x.lower()][0]
    low = {x.lower(): x for x in c.columns}
    if all(k in low for k in "xyz"):
        xyz = c[[low["x"], low["y"], low["z"]]].to_numpy(float)
    else:
        pc = [x for x in c.columns if "position" in x.lower() or "coord" in x.lower()][0]
        xyz = np.array([[float(v) for v in re.findall(r"-?\d+\.?\d*", str(s))[:3]] for s in c[pc]])
    xyz = xyz * (np.array([4, 4, 40]) / 1000.0)        # voxels (4x4x40 nm) -> micrometres
    g = pd.DataFrame(xyz, columns=list("xyz")); g["id"] = c[idc].astype(np.int64).values
    g = g.groupby("id").mean()                         # several marked points per neuron -> mean
    return dict(zip(g.index, g.to_numpy()))


def conn_prob(nets, coords, out, nbins=40, fit_range=(100, 1000), min_pairs=1000):
    lo, hi = -1.0, 3.0                                 # log10 micrometres
    edges = np.linspace(lo, hi, nbins + 1)
    plt.figure(figsize=(6, 5)); res = {}
    for th, e in nets.items():
        ids = [i for i in sorted(set(e.a) | set(e.b)) if i in coords]
        P = np.array([coords[i] for i in ids], np.float32)
        pos = {i: k for k, i in enumerate(ids)}; n = len(ids)
        den = np.zeros(nbins); B = 400
        for s in range(0, n, B):                        # all unordered pairs, chunked
            D = cdist(P[s:s + B], P[s:], "euclidean").astype(np.float32)
            ii, jj = np.indices(D.shape)
            d = D[(jj + s) > (ii + s)]; d = d[d > 0]
            b = np.floor((np.log10(d) - lo) / (hi - lo) * nbins).astype(int)
            den += np.bincount(b[(b >= 0) & (b < nbins)], minlength=nbins)
        ee = e[e.a.isin(pos) & e.b.isin(pos)]
        dd = np.linalg.norm(P[[pos[a] for a in ee.a]] - P[[pos[b] for b in ee.b]], axis=1)
        b = np.floor((np.log10(dd[dd > 0]) - lo) / (hi - lo) * nbins).astype(int)
        num = np.bincount(b[(b >= 0) & (b < nbins)], minlength=nbins)
        ctr = 10 ** ((edges[:-1] + edges[1:]) / 2)
        ok = (den >= min_pairs) & (num > 0); p = num[ok] / den[ok]
        plt.loglog(ctr[ok], p, "s" if th == 5 else "o", ms=5 if th == 5 else 3.5,
                   mfc="none" if th == 5 else None, label=f"th={th}")
        fit = (ctr[ok] > fit_range[0]) & (ctr[ok] < fit_range[1])
        alpha = None
        if fit.sum() >= 3:
            a = np.polyfit(np.log10(ctr[ok][fit]), np.log10(p[fit]), 1); alpha = float(-a[0])
            plt.loglog(ctr[ok][fit], 10 ** np.polyval(a, np.log10(ctr[ok][fit])), "--", lw=1)
        res[th] = dict(alpha=alpha, nodes_with_coords=n, links_used=int(len(ee)), fit_range_um=list(fit_range))
    plt.xlabel("distance d (um)"); plt.ylabel("connection probability p(d)"); plt.legend()
    plt.tight_layout(); plt.savefig(f"{out}/fig_conn_prob_distance.png", dpi=200); plt.close()
    return res
