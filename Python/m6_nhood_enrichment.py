#!/usr/bin/env python3
# M6: squidpy neighborhood enrichment — test whether high-myeloid spots are
# spatially adjacent to high-CD-principal spots (replace over-interpreted rho).
import os, pickle, numpy as np, pandas as pd
import anndata as ad, scanpy as sc, squidpy as sq

BASE="/home/user/Doubao/chats/606101212221954/stone_sc"
OUT=os.path.join(BASE,"v11/out"); FIG=os.path.join(BASE,"v11/fig")
maps=pickle.load(open(os.path.join(BASE,"spatial/out/spatial_maps.pkl"),"rb"))

RADIUS=150.0   # um, immediate-neighbor ring (~1-2 spots)
N_PERM=500
rows=[]
for key,(coords,df) in maps.items():
    m=df["Myeloid immune"].values; p=df["CD principal"].values
    qm=np.quantile(m,0.75); qp=np.quantile(p,0.75)
    lab=np.array(["Other"]*len(df),dtype=object)
    hm=(m>=qm); hp=(p>=qp)
    lab[hm & ~hp]="HighMyeloid"
    lab[hp & ~hm]="HighPrincipal"
    a=ad.AnnData(np.zeros((len(df),1)),obs=pd.DataFrame({"label":pd.Categorical(lab)}))
    a.obsm["spatial"]=coords
    if ("HighMyeloid" not in set(lab)) or ("HighPrincipal" not in set(lab)):
        rows.append(dict(slide=key,n=len(df),n_hm=int(hm.sum()),n_hp=int(hp.sum()),
                         adj_count=np.nan,z_myeloid_principal=np.nan,
                         mean_myeloid=round(float(m.mean()),3),mean_principal=round(float(p.mean()),3),
                         note="missing one category, skipped"))
        continue
    sq.gr.spatial_neighbors(a,coord_type="generic",radius=RADIUS)
    sq.gr.nhood_enrichment(a,cluster_key="label",n_perms=N_PERM,rng=0)
    ne=a.uns["label_nhood_enrichment"]
    z=ne["zscore"]; cnt=ne["count"]; cats=list(a.obs["label"].cat.categories)
    i=cats.index("HighMyeloid"); j=cats.index("HighPrincipal")
    rows.append(dict(slide=key,n=len(df),n_hm=int(hm.sum()),n_hp=int(hp.sum()),
                     adj_count=int(cnt[i,j]),z_myeloid_principal=round(float(z[i,j]),3),
                     mean_myeloid=round(float(m.mean()),3),mean_principal=round(float(p.mean()),3),
                     note=""))
res=pd.DataFrame(rows)
res.to_csv(os.path.join(OUT,"m6_nhood_enrichment.csv"),index=False,encoding="utf-8-sig")
print(res.to_string(index=False))
print("\nmean z:",round(res.z_myeloid_principal.mean(),3),
      "| z>1.96:",(res.z_myeloid_principal>1.96).sum(),"/",len(res),
      "| z<-1.96:",(res.z_myeloid_principal<-1.96).sum())
