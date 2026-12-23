import pandas as pd
import matplotlib.pyplot as plt

callers = ["deepvariant", "haplotypecaller", "freebayes"]
labels = {"deepvariant": "DeepVariant", "haplotypecaller": "HaplotypeCaller", "freebayes": "FreeBayes"}

df = pd.concat(pd.read_csv(f"happy/{c}.summary.csv").assign(caller=c) for c in callers)
df = df[df["Filter"] == "PASS"]

fig, axes = plt.subplots(1, 2, figsize=(10, 4))
for ax, vtype, title in zip(axes, ["SNP", "INDEL"], ["SNPs", "Indels"]):
    d = df[df["Type"] == vtype].set_index("caller").loc[callers]
    x = range(len(callers))
    fn = ax.bar([i - 0.2 for i in x], d["TRUTH.FN"], width=0.4, label="False negatives (missed)")
    fp = ax.bar([i + 0.2 for i in x], d["QUERY.FP"], width=0.4, label="False positives (wrong)")
    ax.bar_label(fn, fontsize=8)
    ax.bar_label(fp, fontsize=8)
    ax.set_xticks(list(x), [labels[c] for c in callers])
    ax.set_title(f"{title}, GIAB HG001 chr20")
    ax.set_ylabel("Count")
    ax.margins(y=0.12)
axes[1].legend(loc="upper left")
fig.tight_layout()
fig.savefig("figures/errors_by_caller.png", dpi=150)
print("saved figures/errors_by_caller.png")
