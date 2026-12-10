import gzip, re
from collections import defaultdict

rows = {}
with gzip.open("/home/user/Doubao/chats/606101212221954/stone_sc/v11/data/GSE73680_series_matrix.txt.gz", "rt", errors="ignore") as f:
    for line in f:
        if line.startswith("!Sample_title"):
            title = [x.strip('"') for x in line.rstrip().split("\t")[1:]]
        elif line.startswith("!Sample_source_name_ch1"):
            src = [x.strip('"') for x in line.rstrip().split("\t")[1:]]
        elif line.startswith("!Sample_characteristics_ch1\t\"lesion"):
            les = [x.strip('"') for x in line.rstrip().split("\t")[1:]]

def key(t):
    m = re.search(r"ST(\d+)_([FM])_([NPC])", t)
    return (m.group(1), m.group(2), m.group(3)) if m else (None, None, None)

byst = defaultdict(dict)
for t, s, l in zip(title, src, les):
    st, sex, grp = key(t)
    if st:
        byst[st][grp] = (t, s, l)

print("=== N/P 配对 ===")
n_pairs = 0
for st, d in sorted(byst.items(), key=lambda x: int(x[0])):
    if "N" in d and "P" in d:
        n_pairs += 1
        n, p = d["N"], d["P"]
        print(f"{st}: N[{n[1]} | {n[2]}]  P[{p[1]} | {p[2]}]")
print("\n配对数:", n_pairs)

print("\n=== 对照 C ===")
for st, d in sorted(byst.items()):
    if "C" in d:
        print(st, d["C"][1])
