import numpy as np, pandas as pd, networkx as nx, json, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
res={}; fig,ax=plt.subplots(figsize=(6.5,5))
for th,c,m in [(5,"tab:blue","s"),(10,"tab:green","."),(20,"tab:red","o")]:
    e=pd.read_csv(f"out/edgelist_th{th}.txt",sep=" ",header=None); G=nx.from_pandas_edgelist(e,0,1)
    deg=dict(G.degree()); ann=nx.average_neighbor_degree(G); by={}
    for n,k in deg.items(): by.setdefault(k,[]).append(ann[n])
    ks=np.array(sorted(by)); kn=np.array([np.mean(by[k]) for k in ks])
    if th!=5: ax.loglog(ks,kn,".",ms=3,color=c,alpha=.35)
    # log-binned (all nodes pooled)
    k=np.array(list(deg.values())); a=np.array([ann[n] for n in deg])
    b=np.unique(np.logspace(0,np.log10(k.max()+1),25).astype(int)); idx=np.digitize(k,b)
    x=[];y=[]
    for i in range(1,len(b)):
        s=idx==i
        if s.sum()>=5: x.append(k[s].mean()); y.append(a[s].mean())
    ax.loglog(x,y,"-"+("s" if th==5 else "o"),color=c,mfc="none" if th==5 else c,ms=5,label=f"th={th} (log-binned)")
    res[th]=dict(pearson_r=float(nx.degree_assortativity_coefficient(G)),
      slope_all_k=float(np.polyfit(np.log(ks),np.log(kn),1)[0]),
      slope_logbinned=float(np.polyfit(np.log(x),np.log(y),1)[0]),
      knn_k1=float(kn[0]),knn_kmax=float(kn[-1]),kmax=int(ks[-1]),mean_knn_all=float(a.mean()),mean_deg=float(k.mean()))
ax.set_xlabel("k"); ax.set_ylabel("k_nn(k)"); ax.legend(); ax.set_title("small dots: k_nn(k) for each k; lines: log-binned")
plt.tight_layout(); plt.savefig("out/fig_knn.png",dpi=200); json.dump(res,open("out/knn2.json","w"),indent=1); print(json.dumps(res,indent=1))
