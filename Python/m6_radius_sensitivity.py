#!/usr/bin/env python3
# M6 reproducibility check + radius sensitivity (100/150/200/250 um).
import os, pickle, numpy as np, pandas as pd
import anndata as ad, squidpy as sq

BASE="/home/user/Doubao/chats/606101212221954/stone_sc"
OUT=os.path.join(BASE,"v11/out")
maps=pickle.load(open(os.path.join(BASE,"spatial/out/spatial_maps.pkl"),"rb"))
RADII=[100.0,150.0,200.0,250.0]
N_PERM=500

def run(radius):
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
            rows.append(dict(slide=key,radius=radius,n=len(df),z=np.nan,note="missing category")); continue
        sq.gr.spatial_neighbors(a,coord_type="generic",radius=radius)
        sq.gr.nhood_enrichment(a,cluster_key="label",n_perms=N_PERM,rng=0)
        ne=a.uns["label_nhood_enrichment"]
        z=ne["zscore"]; cats=list(a.obs["label"].cat.categories)
        i=cats.index("HighMyeloid"); j=cats.index("HighPrincipal")
        rows.append(dict(slide=key,radius=radius,n=len(df),z=round(float(z[i,j]),3),note=""))
    return pd.DataFrame(rows)

allres=[]
for r in RADII:
    df=run(r); allres.append(df)
    print(f"\n=== radius {r} um === mean z={df.z.mean():.3f} | z<-1.96: {(df.z<-1.96).sum()}/{len(df)} | z>1.96: {(df.z>1.96).sum()}/{len(df)}")
    print(df[["slide","z"]].to_string(index=False))

allres=pd.concat(allres,ignore_index=True)
allres.to_csv(os.path.join(OUT,"m6_radius_sensitivity.csv"),index=False,encoding="utf-8-sig")

# pivot for manuscript
piv=allres.pivot(index="slide",columns="radius",values="z")
piv.to_csv(os.path.join(OUT,"m6_radius_sensitivity_pivot.csv"),encoding="utf-8-sig")
print("\n=== pivot (z by radius) ===")
print(piv.round(3).to_string())
print("\nmean z per radius:")
print(allres.groupby("radius").z.mean().round(3).to_string())
