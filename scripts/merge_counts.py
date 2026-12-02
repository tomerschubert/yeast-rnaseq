import pandas as pd
from Bio import SeqIO

def get_name(record):
    desc = record.description
    if "[gene=" in desc:
        start = desc.find("[gene=") + 6
        end = desc.find("]", start)
        return desc[start:end]
    return record.id

# 1. Dictionary: FASTA ID -> gene name
names = {}
for record in SeqIO.parse("ref/yeast_cds.fna", "fasta"):
    names[record.id] = get_name(record)
print("Gene names loaded:", len(names))

# 2. Read every sample, keep its TPM column
samples = pd.read_csv("samples.csv")
table = pd.DataFrame()

for i in range(len(samples)):
    run = samples["run"][i]
    name = samples["sample"][i]
    quant = pd.read_csv("results/salmon/" + run + "/quant.sf", sep="\t")
    table[name] = quant["TPM"]

# 3. Add gene names as the first column
table.insert(0, "gene", quant["Name"].map(names))

print(table.head())
print(table[table["gene"] == "HSP12"])

# 4. Average each group and compare
table["control"] = (table["control_A"] + table["control_B"]) / 2
table["heatshock"] = (table["heatshock_A"] + table["heatshock_B"]) / 2
table["fold_change"] = (table["heatshock"] + 1) / (table["control"] + 1)

# 5. Sort, save, and show the extremes
table = table.sort_values("fold_change", ascending=False)
table.to_csv("results/tpm_table.csv", index=False)

cols = ["gene", "control", "heatshock", "fold_change"]
print("Most UP in heat shock:")
print(table[cols].head(10).round(1))
print("Most DOWN in heat shock:")
print(table[cols].tail(10).round(2))