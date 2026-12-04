import json, argparse, os
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib import colors
from reportlab.lib.units import inch
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Image, Table, TableStyle, PageBreak
ap=argparse.ArgumentParser(description="Build the PDF report from results/ (no recomputation)")
ap.add_argument("--results",default="results"); ap.add_argument("--pdf",default="report.pdf")
ap.add_argument("--repo-url",default=None); ap.add_argument("--authors",default=None)
A=ap.parse_args(); RD=A.results
R=json.load(open(f"{RD}/results.json"))
ss=getSampleStyleSheet(); B=ParagraphStyle("b",parent=ss["BodyText"],fontSize=10,leading=13.5,spaceAfter=6)
H=ss["Heading2"]; T=ss["Title"]
def P(t): return Paragraph(t,B)
def img(f,w=5.4):
    from PIL import Image as I; f=f"{RD}/{f}"; a,b=I.open(f).size; return Image(f,w*inch,w*inch*b/a)
def tbl(data,cw=None):
    t=Table(data,colWidths=cw); t.setStyle(TableStyle([("GRID",(0,0),(-1,-1),.5,colors.grey),("BACKGROUND",(0,0),(-1,0),colors.lightgrey),("FONTSIZE",(0,0),(-1,-1),9)])); return t
hdr=[Paragraph("Assignment #2 &mdash; Drosophila Brain Network",T)]
if A.authors: hdr.append(P(f"<b>Team:</b> {A.authors}"))
s=hdr+[
 P("Data: FlyWire Codex <i>Connections (Filtered)</i> (5,342,446 rows) and <i>Marked Neuron Coordinates</i> (238,909 rows, 139,255 neurons). All tables and figures below were produced by <font face='Courier'>src/run_all.py</font> (numbers in <font face='Courier'>results/results.json</font>). The edge lists are in <font face='Courier'>results/</font> ."),
 Paragraph("(d) Construction of the three undirected networks",H),
 P("Synapse counts were summed over neuropils for every directed pair (A&rarr;B). A pair was kept as an undirected link only if both A&rarr;B and B&rarr;A exist; its weight is w(A&rarr;B)+w(B&rarr;A). Links with weight &ge; th (5, 10, 20) were written once each as &ldquo;id_1 id_2&rdquo; ."),
 P("<b>Important observation:</b> the filtered dataset already contains only directed connections with &ge;5 synapses. A reciprocal pair therefore always has total &ge;10, so the th=5 and th=10 networks are <b>identical</b> (310,090 links). Only th=20 differs (198,167 links). All results for th=5 and th=10 coincide for this reason (the only tiny difference, in the average distance, comes from random sampling of BFS sources)."),
 Paragraph("(e) Nodes, average degree, clustering",H)]
rows=[["","N (nodes)","Links","Avg degree","Avg clustering (deg&ge;2 nodes)"]]
for th in ["5","10","20"]:
    b=R[th]["basic"]; rows.append([f"th={th}",f"{b['N']:,}",f"{b['E']:,}",f"{b['avg_degree']:.3f}",f"{b['avg_clustering']:.4f}"])
s+= [tbl(rows),Spacer(1,6),
 P("Going from th=5/10 to th=20 removes ~21% of nodes (nodes whose only mutual partners are weak) and 36% of links, so the average degree falls from 6.04 to 4.87. The clustering coefficient is high in all networks (0.23&ndash;0.24) and rises slightly with the threshold: strongly-coupled reciprocal links are more embedded in triangles. For comparison, an Erd&#337;s&ndash;R&eacute;nyi graph of the same size and density would have C&asymp;&lt;k&gt;/N&asymp;6&times;10<super>-5</super>, i.e. the real networks are ~4,000 times more clustered than random."),
 Paragraph("(f) Degree distributions",H),img("fig_degree_dist.png",4.8),
 P("(th=5 and th=10 curves overlap exactly, since the networks are the same.)")]
rows=[["","k_min","gamma","tail size","KS dist."]]
for th in ["5","10","20"]:
    p=R[th]["powerlaw"]; rows.append([f"th={th}",f"{p['kmin']:.0f}",f"{p['gamma']:.2f}",p['n_tail'],f"{p['ks']:.3f}"])
s+=[tbl(rows),Spacer(1,6),
 P("All distributions are broad and heavy-tailed, spanning more than three decades in k with a hub of degree ~4,000, which is far from Poisson. In the tail the log-log plot is approximately straight, and a maximum-likelihood fit (Clauset&ndash;Shalizi&ndash;Newman, k_min chosen by minimum KS distance) gives <b>&gamma; &asymp; 2.46</b> (th=5/10) and <b>&gamma; &asymp; 2.55</b> (th=20), for k &ge; 25. Caveats: the fit covers only ~3% of the nodes (about 3,100 and 2,000 neurons), the body of the distribution is curved (flattening at small k), and no formal goodness-of-fit test was run, so the power law should be read as an approximate description of the tail rather than an established scale-free law. Raising the threshold slightly steepens the tail (fewer hubs, since hubs lose weak partners)."),
 Paragraph("(g) Average distance and diameter",H)]
rows=[["","Giant comp.","Avg distance","Diameter (&ge;)","ln N","ln ln N"]]
for th in ["5","10","20"]:
    d=R[th]["distance"]; rows.append([f"th={th}",f"{d['giant_size']:,}",f"{d['avg_distance']:.2f}",d['diameter_lower_bound'],f"{d['lnN']:.2f}",f"{d['lnlnN']:.2f}"])
s+=[tbl(rows),Spacer(1,6),
 P("Distances are computed on the giant connected component (96% of nodes for th=5/10, 93% for th=20). The average distance is estimated from 1,500 randomly chosen BFS sources (each reaching all nodes of the component), which gives a very precise estimate; the diameter is the largest eccentricity found by these BFS runs plus double-sweep refinement, so it is a <i>lower bound</i> on the true diameter, though normally very close."),
 P("<b>Classification:</b> the average distance (6.9&ndash;7.7) is well below ln N (11.3&ndash;11.5), so with the very high clustering all three networks are <b>small-world</b>. They are <b>not ultra-small-world</b>, which would require &lt;d&gt; ~ ln ln N &asymp; 2.4; the observed distances are about three times larger, even though &gamma;&asymp;2.5 would formally lie in the ultra-small range for a purely scale-free network. The mutual-link networks are also longer-range than the full directed connectome of the paper (3.91 hops), as expected, since requiring reciprocity removes many shortcuts. A higher threshold makes the network longer (7.65 vs 6.9) and slightly larger in diameter."),
 PageBreak(),Paragraph("(h) Degree correlations",H),img("fig_knn.png",4.8)]
K={t:R[t]["assortativity"] for t in R}
rows=[["","Pearson r","k_nn(1)","k_nn(k_max)","log-log slope (log-binned)"]]
for th in ["5","10","20"]:
    a=K[th]; rows.append([f"th={th}",f"{a['pearson_r']:.3f}",f"{a['knn_k1']:.0f}",f"{a['knn_kmax']:.1f} (k={a['kmax']})",f"{a['slope_logbinned']:.2f}"])
s+=[tbl(rows),Spacer(1,6),
 P("Small dots show k_nn(k) for every k from 1 to k_max; the lines are log-binned averages, which smooth the strong noise at large k where very few neurons share the same degree. k_nn(k) decreases with k over almost the whole range: neurons of degree 1 have neighbors of average degree ~570 (th=5/10) and ~710 (th=20), i.e. they attach to hubs, while the highest-degree neurons (k&asymp;4,400) have neighbors of average degree below 3. The log-binned slope is &asymp; &minus;0.5 in all networks. The curve is not a perfect power law: it is flat around k&asymp;20&ndash;100 and has a small bump at k&asymp;100&ndash;300, so the slope is only a rough summary. The Pearson coefficient is negative (&minus;0.05 to &minus;0.06) but close to zero because it is dominated by the many low-degree nodes. Since k_nn(k) clearly decreases with k, the networks are <b>disassortative</b> (hubs connect preferentially to low-degree neurons); a k_nn that is flat would indicate uncorrelated. The three networks behave alike."),
 PageBreak(),Paragraph("(i) Connection probability vs. physical distance",H),img("fig_conn_prob_distance.png",4.8),
 P("Method: every neuron was given one 3-D position (the mean of its marked coordinates; voxel units 4&times;4&times;40 nm converted to &micro;m). For each network, all pairs of its nodes (up to 5.3&times;10<super>9</super> pairs) were binned into 40 logarithmic distance bins between 0.1 &micro;m and 1000 &micro;m; p(d) = (linked pairs in bin) / (all pairs in bin). Bins with &lt;1000 pairs were dropped.")]
rows=[["","alpha (fit 100&ndash;1000 &micro;m)"]]
for th in ["5","10","20"]: rows.append([f"th={th}",f"{R[th]['conn_prob_distance']['alpha']:.2f}"])
s+=[tbl(rows),Spacer(1,6),
 P("<b>Results.</b> p(d) decays with distance over three orders of magnitude, from ~0.13 at 1 &micro;m to ~10<super>-4</super> at 900 &micro;m. Beyond ~100 &micro;m the decay is a clean power law p &prop; d<super>&minus;&alpha;</super> with &alpha;&asymp;1.4 for all networks (the th=5/10 and th=20 points practically coincide there). At short distances (&lt;60 &micro;m) there is a faster decline followed by a shoulder/bump at ~50&ndash;100 &micro;m, so a single power law does not describe the full range."),
 P("<b>Comparison with Fig. 1(g&ndash;i) of the Geometric Scaling Law paper.</b> Qualitatively we agree: connection probability falls off as a power law in distance rather than exponentially (on log-log axes the long-range part is straight, whereas an exponential would curve sharply downward), and long-range connections remain relatively likely. Quantitatively we do not match: the paper reports &alpha;=0.70 for the whole brain, while we obtain &alpha;&asymp;1.4 in the far field, and we see a non-monotonic region at 10&ndash;100 &micro;m that their fit does not show. Differences in the analysis likely contribute: they use soma positions and <i>all</i> directed connections (any number of synapses), whereas we use mean marked-point positions and only reciprocal links with &ge;5 synapses, and we restricted the fit to the far field. Which of these factors explains the difference was not tested, so this is a hypothesis, not a result."),
 P("<b>Comparison among the networks.</b> The th=5 and th=10 curves are identical. The th=20 network has lower probability at short range (&lt;60 &micro;m; about 3&ndash;4 times lower at ~1&ndash;3 &micro;m), because strong (&ge;20 synapse) reciprocal links are a minority of the nearby connections, whereas at &gt;100 &micro;m the curves nearly coincide with the same exponent (1.41 vs 1.43). Thus the threshold mostly affects local connectivity, while the long-range power-law tail is robust to it.")]
if A.repo_url:
    s+=[Spacer(1,10),P(f"<b>Code repository:</b> <link href='{A.repo_url}' color='blue'>{A.repo_url}</link>")]
SimpleDocTemplate(A.pdf,pagesize=letter,leftMargin=.8*inch,rightMargin=.8*inch,topMargin=.7*inch,bottomMargin=.7*inch).build(s)

print("wrote",A.pdf)
