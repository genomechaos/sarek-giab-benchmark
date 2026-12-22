"""Measure, at each error site, the evidence you would otherwise read off IGV."""
import re
import subprocess
import pandas as pd

BAM = "errors/sites.bam"
REF = "ref/chr20.fa"
ann = pd.read_csv("errors/annotated.tsv", sep="\t")


def load(name, label, ann_set):
    df = pd.read_csv(f"errors/{name}.tsv", sep="\t", header=None,
                     names=["chrom", "pos", "ref", "alt"])
    df["set"] = label
    df["ann_set"] = ann_set
    return df


sites = pd.concat([
    load("hc_fp_10", "HC false-positive SNP", "hc_fp_snp"),
    load("fb_fn_10", "FreeBayes missed indel", "fb_fn_indel"),
], ignore_index=True)


def pileup(chrom, pos):
    out = subprocess.run(
        ["samtools", "mpileup", "-B", "-Q", "0", "-q", "0", "-f", REF,
         "-r", f"{chrom}:{pos}-{pos}", BAM],
        capture_output=True, text=True).stdout.strip()
    if not out:
        return 0, ""
    f = out.split("\t")
    return int(f[3]), f[4]


def parse_bases(bases, alt_base):
    i = 0
    ref_f = ref_r = alt_f = alt_r = ind_f = ind_r = 0
    prev = None
    while i < len(bases):
        c = bases[i]
        if c == "^":
            i += 2
            continue
        if c == "$":
            i += 1
            continue
        if c in "+-":
            m = re.match(r"[+-](\d+)", bases[i:])
            n = int(m.group(1))
            if prev is not None and (prev == "." or prev.isupper()):
                ind_f += 1
            else:
                ind_r += 1
            i += len(m.group(0)) + n
            continue
        if c == ".":
            ref_f += 1
        elif c == ",":
            ref_r += 1
        elif alt_base and c == alt_base.upper():
            alt_f += 1
        elif alt_base and c == alt_base.lower():
            alt_r += 1
        prev = c
        i += 1
    return ref_f, ref_r, alt_f, alt_r, ind_f, ind_r


def read_stats(chrom, pos):
    out = subprocess.run(
        ["samtools", "view", "-F", "0xF04", BAM, f"{chrom}:{pos}-{pos}"],
        capture_output=True, text=True).stdout.splitlines()
    mq = [int(line.split("\t")[4]) for line in out]
    cig = [line.split("\t")[5] for line in out]
    n = len(mq)
    if n == 0:
        return 0, 0.0, 0.0, 0.0
    return n, sum(m == 0 for m in mq) / n, sum(mq) / n, sum("S" in c for c in cig) / n


rows = []
for r in sites.itertuples():
    is_snp = len(r.ref) == 1 and len(r.alt) == 1
    depth, bases = pileup(r.chrom, r.pos)
    ref_f, ref_r, alt_f, alt_r, ind_f, ind_r = parse_bases(bases, r.alt if is_snp else None)
    if not is_snp:
        alt_f, alt_r = ind_f, ind_r
    alt = alt_f + alt_r
    n_reads, mq0, mean_mq, soft = read_stats(r.chrom, r.pos)
    ctx = ann[(ann["set"] == r.ann_set) & (ann["pos"] == r.pos)]["context"]
    rows.append(dict(
        set=r.set, position=f"{r.chrom}:{r.pos}", change=f"{r.ref}>{r.alt}",
        depth=depth, alt_reads=alt, alt_fwd=alt_f, alt_rev=alt_r,
        alt_frac=round(alt / depth, 2) if depth else 0.0,
        mapq0_pct=round(100 * mq0), mean_mapq=round(mean_mq, 1),
        softclip_pct=round(100 * soft),
        context=ctx.iloc[0] if len(ctx) else "unknown",
    ))

df = pd.DataFrame(rows)


def cause(row):
    c = []
    if row.depth < 15:
        c.append("low coverage")
    if row.mapq0_pct >= 10 or row.mean_mapq < 50:
        c.append("mis-mapping (low MAPQ)")
    if row.softclip_pct >= 20:
        c.append("soft-clipped reads")
    if row.alt_reads >= 4 and min(row.alt_fwd, row.alt_rev) <= 0.1 * row.alt_reads:
        c.append("strand bias")
    if 0 < row.alt_reads and row.alt_frac < 0.25:
        c.append("low allele fraction")
    if row.context in ("tandem_repeat", "homopolymer"):
        c.append(row.context.replace("_", " "))
    if row.alt_reads == 0 and row.set.startswith("FreeBayes"):
        c.append("no reads show the indel at this position")
    return "; ".join(c) or "unclear: check in IGV"


df["suggested_cause"] = df.apply(cause, axis=1)
df.to_csv("errors/site_evidence.tsv", sep="\t", index=False)

pd.set_option("display.width", 250)
pd.set_option("display.max_colwidth", 60)
cols = ["position", "change", "depth", "alt_reads", "alt_fwd", "alt_rev",
        "alt_frac", "mapq0_pct", "mean_mapq", "softclip_pct", "suggested_cause"]
for s, g in df.groupby("set"):
    print(f"\n=== {s}")
    print(g[cols].to_string(index=False))

print("\n=== Cause tally (a site can have more than one)")
tally = (df.assign(c=df["suggested_cause"].str.split("; ")).explode("c")
           .groupby(["set", "c"]).size().rename("sites"))
print(tally.to_string())
