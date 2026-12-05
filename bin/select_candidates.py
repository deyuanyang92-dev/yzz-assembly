#!/usr/bin/env python3
"""hifi-mt: list Annelida species with HiFi runs AND a same-sample mitogenome, with HiFi runs linked to the assembly specimen."""
import csv, sys, collections
D = sys.argv[1]
sp = list(csv.DictReader(open(f"{D}/Annelida_species.tsv"), delimiter="\t"))
runs = list(csv.DictReader(open(f"{D}/Annelida_runs.tsv"), delimiter="\t"))
hifi = collections.defaultdict(list)
for r in runs:
    if r["category_derived"] == "HiFi":
        hifi[r["species_tax_id"]].append(r)
print("species\tclass\torder\tHiFi_runs\tHiFi_Gb\tsame_specimen_runs\tmito_acc\tmito_bp\tmito_source\tgenome_Mb")
rows = []
for s in sp:
    h = hifi.get(s["tax_id"], [])
    if not h or not s["mito_accession"]:
        continue
    src = s["mito_source_derived"]
    if not src.startswith("same sample"):
        continue
    same = [r for r in h if "same specimen" in r["specimen_derived"]]
    rows.append((len(same), s, h, src))
rows.sort(key=lambda x: -x[0])
for n, s, h, src in rows:
    gb = sum(float(r["bases_Gb"] or 0) for r in h)
    print("\t".join([s["organism_name"], s["class"], s["order"], str(len(h)), f"{gb:.1f}", str(n), s["mito_accession"], s["mito_length_bp"], src, s["rep_total_length_Mb"]]))
