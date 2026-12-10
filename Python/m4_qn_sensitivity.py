#!/usr/bin/env python3
# Sensitivity: score single-cell with qn-camera up-gene list, compare direction vs old GSEA-LE list.
import os, numpy as np, pandas as pd, scanpy as sc
V11="/home/user/Doubao/chats/606101212221954/stone_sc/v11"
SC="/home/user/Doubao/chats/606101212221954/stone_sc/out"
OUT=os.path.join(V11,"out")

a=sc.read_h5ad(os.path.join(SC,"04_scored.h5ad"))
qn=[g.strip() for g in open(os.path.join(OUT,"qn_focus_le_up.txt")) if g.strip()]
avail=set(a.raw.var_names)
qn_map=[g for g in qn if g in avail]
print("qn list:",len(qn),"| mapped:",len(qn_map))
sc.tl.score_genes(a, qn_map, score_name="MS_qnFocus", use_raw=True, random_state=0)

# old GSEA-LE delta from prior csv
old=pd.read_csv(os.path.join(OUT,"m4_le_focus_delta_celltype.csv"))
old=old.set_index("celltype")["Stone_minus_Healthy"]

new=a.obs.groupby(["celltype","group"],observed=True)["MS_qnFocus"].mean().round(3)
pn=new.reset_index().pivot(index="celltype",columns="group",values="MS_qnFocus")
new_d=(pn.Stone-pn.Healthy).round(3)

res=pd.DataFrame({"old_GSEA_LE_delta":old,"qn_camera_delta":new_d})
res["same_sign"]=np.sign(res.old_GSEA_LE_delta)==np.sign(res.qn_camera_delta)
res=res.sort_values("qn_camera_delta")
print("\n=== delta Stone-Healthy per celltype ===")
print(res.to_string())
res.to_csv(os.path.join(OUT,"m4_qn_sensitivity_delta.csv"),encoding="utf-8-sig")
print("\nall same sign:", bool(res.same_sign.all()))
