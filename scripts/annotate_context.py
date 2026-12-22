"""Label each variant by reference sequence context: homopolymer, tandem repeat, or non-repetitive."""
import re
import subprocess
import sys
import pandas as pd

REF = "ref/chr20.fa"
FLANK = 12

def window(chrom, pos, ref):
    start = max(1, pos - FLANK)
    end = pos + len(ref) - 1 + FLANK
    out = subprocess.run(["samtools", "faidx", REF, f"{chrom}:{start}-{end}"],
                         capture_output=True, text=True, check=True).stdout
    return "".join(out.splitlines()[1:]).upper()

def longest_homopolymer(s):
    return max(len(m.group(0)) for m in re.finditer(r"(.)\1*", s))

def longest_tandem_repeat(s):
    best = 0
    for k in (2, 3, 4):
        for m in re.finditer(rf"(.{{{k}}})\1+", s):
            best = max(best, len(m.group(0)))
    return best

def classify(hp, tr):
    if hp >= 6:
        return "homopolymer"
    if tr >= 8:
        return "tandem_repeat"
    return "non_repetitive"

rows = []
for name in sys.argv[1:]:
    df = pd.read_csv(f"errors/{name}.tsv", sep="\t", header=None,
                     names=["chrom", "pos", "ref", "alt"])
    for r in df.itertuples():
        w = window(r.chrom, r.pos, r.ref)
        hp, tr = longest_homopolymer(w), longest_tandem_repeat(w)
        rows.append(dict(set=name, chrom=r.chrom, pos=r.pos, ref=r.ref, alt=r.alt,
                         homopolymer_len=hp, tandem_repeat_len=tr, context=classify(hp, tr)))

out = pd.DataFrame(rows)
out.to_csv("errors/annotated.tsv", sep="\t", index=False)
summary = pd.crosstab(out["set"], out["context"], normalize="index").mul(100).round(1)
counts = out["set"].value_counts().rename("n")
summary = summary.join(counts)
summary.to_csv("errors/context_summary.tsv", sep="\t")
print("Percent of each set by sequence context:\n")
print(summary)
