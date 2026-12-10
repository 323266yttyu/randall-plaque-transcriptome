#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Prefetch KEGG and GO-BP gene sets from Enrichr via gseapy, save GMT."""
import os
import gseapy as gp
OUT = "/home/user/Doubao/chats/606101212221954/stone_sc/v11/data/gmt"
os.makedirs(OUT, exist_ok=True)
for lib, fn in [("KEGG_2021_Human", "kegg.gmt"),
                ("GO_Biological_Process_2023", "go_bp.gmt")]:
    try:
        gs = gp.get_library(name=lib, organism="human")
        with open(os.path.join(OUT, fn), "w") as f:
            for term, genes in gs.items():
                f.write(term + "\tNA\t" + "\t".join(genes) + "\n")
        print("OK", lib, len(gs), "terms")
    except Exception as e:
        print("FAIL", lib, repr(e))
