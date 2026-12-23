import pandas as pd
import matplotlib.pyplot as plt

callers = ["deepvariant", "haplotypecaller", "freebayes"]
labels = {"deepvariant": "DeepVariant", "haplotypecaller": "HaplotypeCaller", "freebayes": "FreeBayes"}

df = pd.concat(
    pd.read_csv(f"happy/{c}.summary.csv").assign(caller=c) for c in callers
)
df = df[df["Filter"] == "PASS"]

fig, axes = plt.subplots(1, 2, figsize=(10, 4))
for ax, vtype in zip(axes, ["SNP", "INDEL"]):
    d = df[df["Type"] == vtype].set_index("caller").loc[callers]
    x = range(len(callers))
    ax.bar([i - 0.2 for i in x], d["TRUTH.FN"], width=0.4, label="False negatives (missed)")
    ax.bar([i + 0.2 for i in x], d["QUERY.FP"], width=0.4, label="False positives (wrong)")
    ax.set_xticks(list(x), [labels[c] for c in callers])
    ax.set_title(f"{vtype}s, GIAB HG001 chr20")
    ax.set_ylabel("Count")
axes[0].legend()
fig.tight_layout()
fig.savefig("figures/errors_by_caller.png", dpi=150)
print("saved figures/errors_by_caller.png")
