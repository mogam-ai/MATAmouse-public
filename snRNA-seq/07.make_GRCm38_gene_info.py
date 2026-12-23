"""
Build a GRCm38 (Ensembl release 102, the last GRCm38 release) gene table
(Ensembl, Entrez, Symbol, Biotype) for ZN11090497, which was aligned to GRCm38 (mm10).
The output is read by 07.ORA_pipeline.R.

Input files (included in this folder; source: Ensembl release 102, public):
  https://ftp.ensembl.org/pub/release-102/gtf/mus_musculus/Mus_musculus.GRCm38.102.gtf.gz
  https://ftp.ensembl.org/pub/release-102/tsv/mus_musculus/Mus_musculus.GRCm38.102.entrez.tsv.gz

Usage:  python3 07.make_GRCm38_gene_info.py
Output: ginfo1_GRCm38_102.csv
"""
import collections
import csv
import gzip
import re

GTF = "Mus_musculus.GRCm38.102.gtf.gz"
ENTREZ = "Mus_musculus.GRCm38.102.entrez.tsv.gz"
OUT = "ginfo1_GRCm38_102.csv"

symbol = {}
biotype = {}
with gzip.open(GTF, "rt") as f:
    for line in f:
        if line.startswith("#"):
            continue
        p = line.split("\t")
        if p[2] != "gene":
            continue
        attr = p[8]
        gene_id = re.search(r'gene_id "([^"]+)"', attr).group(1)
        name = re.search(r'gene_name "([^"]+)"', attr)
        bt = re.search(r'gene_biotype "([^"]+)"', attr)
        symbol[gene_id] = name.group(1) if name else gene_id
        biotype[gene_id] = bt.group(1) if bt else ""

entrez = collections.defaultdict(set)
with gzip.open(ENTREZ, "rt") as f:
    for line in f:
        p = line.rstrip("\n").split("\t")
        if p[0] == "gene_stable_id":
            continue
        entrez[p[0]].add(p[3])

rows = []
for gene_id, ids in entrez.items():
    if gene_id in symbol:
        for e in sorted(ids):
            rows.append((gene_id, e, symbol[gene_id], biotype[gene_id]))

with open(OUT, "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["Ensembl", "Entrez", "Symbol", "Biotype"])
    w.writerows(rows)

print("genes in GTF:", len(symbol), "| genes with Entrez:", len(entrez),
      "| rows:", len(rows), "| unique symbols:", len(set(r[2] for r in rows)))
