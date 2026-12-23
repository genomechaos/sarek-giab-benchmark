# sarek-giab-benchmark

Benchmarking germline variant callers (HaplotypeCaller, DeepVariant, FreeBayes) with
nf-core/sarek 3.12.0 on GIAB HG001 (NA12878), chromosome 20, GRCh38, scored with hap.py.


## At a glance

Germline variant calling on GIAB HG001 (NA12878), chr20, 30x+ WGS, run end to end with
nf-core/sarek 3.12.0 on a 16 GB laptop, then benchmarked against the GIAB v4.2.1 truth set with
hap.py and taken apart site by site to explain each caller's errors.

| Caller | SNP F1 | Indel F1 | Main weakness found |
| --- | --- | --- | --- |
| **DeepVariant** | **0.9969** | **0.9958** | Fewest errors of every kind |
| HaplotypeCaller | 0.9918 | 0.9925 | 799 false-positive SNPs (6x DeepVariant) |
| FreeBayes | 0.9926 | 0.9616 | 562 missed indels (10x DeepVariant) |

![False negatives and false positives by caller](figures/errors_by_caller.png)

**Key findings**

1. **57% of HaplotypeCaller's false-positive SNPs come from one 1.5 Mb region** beside the chr20
   centromere (about 2% of the chromosome): low mapping quality and strand-biased reads, consistent
   with mis-mapping from paralogous sequence. DeepVariant sees the same reads but makes 18x fewer
   errors there.
2. **Tighter hard filters don't fix it.** Thresholds on QD or MQ removed up to 94% of the false
   positives but lost more true SNPs than they saved, lowering F1.
3. **FreeBayes misses long and repeat-embedded indels** (43% of its misses are 5 bp or longer, vs
   14% of its correct calls). Aligners under-represent these reads; callers that reassemble locally
   recover them. My initial hypothesis, homopolymers, was wrong.

**Stack:** Nextflow, nf-core/sarek, Docker, BWA, GATK4, DeepVariant, FreeBayes, samtools/bcftools,
hap.py with vcfeval, Python (pandas, matplotlib), IGV.

**Reproduce:** `params_chr20.yaml` (pipeline inputs), `local.config` (resource caps),
`scripts/run_happy.sh` (benchmark), `scripts/annotate_context.py` and `scripts/site_evidence.py`
(error analysis), `scripts/plot_errors.py` (figure).

## Setup notes: problems hit and how they were solved

Environment: Windows laptop, WSL2 Ubuntu, 16 GB RAM (12 GB given to WSL), Docker inside WSL,
Nextflow 26.04.6, Java 17, nf-core/sarek 3.12.0.

### Getting sarek running (test profile)

| Problem | Cause | Fix |
| --- | --- | --- |
| WSL could only use ~8 GB | WSL2 defaults to half of host RAM | Created `%USERPROFILE%\.wslconfig` with `memory=12GB`, `processors=8`, `swap=16GB`; `wsl --shutdown` |
| `docker: command not found` | Docker not installed in WSL | `apt install docker.io`; avoided the snap package |
| `permission denied ... docker.sock` | User not yet in the docker group in the running session | `usermod -aG docker $USER`, then `wsl --shutdown` to start a fresh session |
| `Process requirement exceeds available memory -- req: 12 GB; avail: 11.7 GB` | A step requested more RAM than WSL exposes | `local.config` with `process.resourceLimits = [cpus: 8, memory: 10.GB, time: 24.h]`, passed via `-c local.config` |
| Container pull failed: `connection reset by peer` | Flaky network during parallel image downloads | Reran with `-resume`; cached tasks were skipped |

Test profile baseline on this laptop: 6m 24s, 0.2 CPU-hours, 20 tasks succeeded, 2 cached.

### Getting the chr20 inputs

| Problem | Cause | Fix |
| --- | --- | --- |
| NA12878 missing from the "698 related samples" index | NA12878 is listed in the 2,504-sample index instead | Searched both `.sequence.index` files; found `ERR3239334/NA12878.final.cram` |
| `Failed to open reference .../GRCh38_full_analysis_set_plus_decoy_hla.fa` | CRAM is reference-compressed and its header points to NYGC's internal reference path | Supplied our own chr20 with `samtools view -T ref/chr20.fa` (same sequence as their chr20) |
| Download from EBI stalled at ~145 MB | Slow or stalled HTTPS transfer from EBI | Switched to the AWS mirror of the same CRAM; chr20 finished in minutes |

Inputs as built:

- Reference: GRCh38 chr20 (UCSC per-chromosome FASTA), interval BED, dbSNP 146 and Mills indels sliced to chr20
- Truth: GIAB HG001 v4.2.1, chr20 only: 82,818 variants plus the high-confidence BED
- Reads: NA12878 (NYGC 1000 Genomes high coverage) chr20, 8,575,093 read pairs (~40x on chr20)

Known trade-off: aligning to chr20 alone forces some reads that belong elsewhere in the genome
onto chr20, which adds false positives a whole-genome run would avoid. Accepted to keep the run
laptop-sized; noted when interpreting precision.

## Hands-on alignment check (before running sarek)

Aligned a 1 Mb slice by hand (chr20:35,000,000-36,000,000) with bwa mem -> samtools fixmate -> sort -> markdup,
to understand each preprocessing step sarek automates.

| Metric | Value |
| --- | --- |
| Read pairs | 126555 |
| Mapped | 99.89% |
| Properly paired | 99.73% |
| Duplicates | 26274 reads (10.4%) |
| MAPQ 0 (ambiguous placement) | 485 reads (0.2%) |

Lesson: my first slice, chr20:30-31 Mb, sits beside the centromere. The GIAB truth set has zero
variants there because it is excluded from the high-confidence regions; it is repetitive sequence
where short reads cannot be placed uniquely. Choosing benchmark regions inside the high-confidence
BED matters.

## Full chr20 run (sarek 3.12.0)

Wall-clock runtime: 3h 27m 27s on a 16 GB laptop (WSL2, 8 CPUs, 10 GB cap), 8.6M read pairs, all three callers.

Run with `-params-file params_chr20.yaml` and `-c local.config`: chr20-only reference, dbSNP 146 and
Mills indels for BQSR, callers HaplotypeCaller, DeepVariant and FreeBayes. Note: on Nextflow 26, boolean
flags given on the command line (`--save_reference`) arrived as strings and failed sarek's parameter
validation; moving all parameters into a YAML params file fixed it and records exactly what was run.

### Raw call counts (before benchmarking)

| Caller | Raw records | Passing calls | SNPs | Indels | MNP / complex |
| --- | --- | --- | --- | --- | --- |
| DeepVariant | 187,265 | 106,778 | 87,222 | 19,685 | |
| HaplotypeCaller | 134,709 | 132,460 | 111,746 | 20,832 | |
| FreeBayes | 182,654 | 115,838 | 94,596 | 16,217 | 5,342 |
| GIAB HG001 truth (high-confidence regions only) | | 82,818 | | | |

Counts are for passing calls; FreeBayes SNP + indel + complex slightly exceeds its total because
multi-allelic records are counted in more than one class.

What these counts show before any benchmarking:

- **Each caller filters differently.** DeepVariant labels rejected candidates `RefCall` in the FILTER
  column; sarek's FreeBayes filter removes failing records entirely (182,654 -> 115,838, about 37%
  dropped) and leaves `.` in FILTER; HaplotypeCaller's hard filters let almost everything pass
  (132,460 of 134,709).
- **HaplotypeCaller calls ~24,500 more SNPs than DeepVariant.** Likely false positives from light
  filtering, plus reads from elsewhere in the genome forced onto chr20 by the chr20-only reference.
  To be tested with hap.py.
- **Raw counts are not comparable across callers.** FreeBayes reports some nearby changes as single
  complex records, and every caller calls the whole chromosome while the truth set covers only the
  high-confidence regions. Benchmarking uses hap.py with `--engine vcfeval` (representation-aware
  matching) restricted to the high-confidence BED.

## Benchmark results: hap.py vs GIAB HG001 v4.2.1 (chr20, high-confidence regions)

Scored with hap.py v0.3.12 using `--engine=vcfeval` (representation-aware matching), restricted to the
GIAB high-confidence BED. PASS calls only, so each caller's own filtering is applied. Reproduce with
`scripts/run_happy.sh`.

| Caller | Type | Recall | Precision | F1 | TP | FN | FP |
| --- | --- | --- | --- | --- | --- | --- | --- |
| DeepVariant | SNP | 0.9957 | 0.9980 | **0.9969** | 68,877 | 298 | 136 |
| DeepVariant | Indel | 0.9947 | 0.9970 | **0.9958** | 9,921 | 53 | 31 |
| HaplotypeCaller | SNP | 0.9951 | 0.9885 | 0.9918 | 68,838 | 337 | 799 |
| HaplotypeCaller | Indel | 0.9913 | 0.9938 | 0.9925 | 9,887 | 87 | 64 |
| FreeBayes | SNP | 0.9910 | 0.9942 | 0.9926 | 68,550 | 625 | 397 |
| FreeBayes | Indel | 0.9437 | 0.9802 | 0.9616 | 9,412 | 562 | 196 |

### Findings

1. **DeepVariant led on both SNPs and indels** (F1 0.9969 and 0.9958), with the fewest errors of
   every kind.
2. **HaplotypeCaller's weakness is SNP precision.** Recall matched DeepVariant, but it made 799
   false-positive SNPs, about 6x DeepVariant's 136, under light hard filtering.
3. **Raw call counts overstated that gap.** HaplotypeCaller made ~24,500 more SNP calls than
   DeepVariant overall, yet only 799 were false positives inside the high-confidence regions. Most
   of its extra calls fall outside the regions GIAB can score (repeats, segmental duplications,
   and reads forced onto chr20 by the chr20-only reference).
4. **FreeBayes's weakness is indel recall** (0.9437): it missed 562 true indels, more than 10x
   DeepVariant's 53, even with vcfeval matching its complex multi-base records fairly. hap.py
   flagged 16,310 FreeBayes records with more than one base of reference padding, its complex
   representation, which simple position matching would have scored unfairly.

Next: error analysis in IGV on HaplotypeCaller's false-positive SNPs and FreeBayes's missed indels,
classified by context (homopolymer, low complexity, low coverage, alignment artifact).
## Error analysis: why the callers failed where they did

Method: pulled every error from hap.py's annotated output (HaplotypeCaller false-positive SNPs,
FreeBayes missed indels, DeepVariant false-positive SNPs) plus 1,000 random correct calls of each
type as a baseline; classified each by reference sequence context (`scripts/annotate_context.py`);
compared GATK annotations between false and true positives; measured read-level evidence at 20
sampled sites (`scripts/site_evidence.py`) and confirmed a subset visually in IGV.

### HaplotypeCaller false-positive SNPs: mis-mapping, concentrated in one region

| Evidence | False positives | True positives |
| --- | --- | --- |
| In the 25.0-26.5 Mb pericentromeric window | **57.1%** (456 of 799) | 0.2% |
| Non-repetitive sequence context | 88.7% | 87.5% |
| Median QD (quality by depth) | 5.0 | 16.1 |
| Median FS (strand bias) | 5.7 | 0.0 |
| Median MQ (mapping quality) | 54.2 | 60.0 |
| Median depth | 38 | 33 |

- Sequence context does not explain the errors; read placement does. False positives have weaker
  evidence, strand bias and lower mapping quality, and more than half sit in a 1.5 Mb window beside
  the chr20 centromere (about 2% of the chromosome). At the sampled sites, alt reads were often all
  on one strand and mean MAPQ was 38-48. This is the signature of reads from paralogous sequence
  mapping to the wrong place, likely worsened by the chr20-only reference.
- All median annotation values sit above GATK's default hard-filter cutoffs (QD < 2, FS > 60,
  MQ < 40), so the filters kept them.
- **DeepVariant sees the same region but handles it far better:** 25 of its 136 false-positive SNPs
  (18.4%) fall in the same window, against 456 for HaplotypeCaller, about 18x fewer. The region is
  hard for every caller; DeepVariant largely recognizes the mis-mapped reads as noise.

**Filter trade-off.** Tighter thresholds raise precision but cost more true SNPs than they remove
false ones (true SNPs outnumber false positives about 86 to 1):

| Rule | FPs removed | True SNPs lost (est.) | Est. F1 |
| --- | --- | --- | --- |
| Current filters | | | 0.9918 |
| QD < 6 | 57.8% | ~620 | 0.9906 |
| MQ < 58 | 82.8% | ~826 | 0.9905 |
| QD < 6 or MQ < 58 | 94.4% | ~1,446 | 0.9866 |

True-positive losses are estimated from a 1,000-site sample (about +/-0.7 percentage points).
Handling the pericentromeric window would remove more false positives than any threshold, at
almost no cost; DeepVariant reaches higher precision and recall together because it learns from
all the evidence jointly rather than cutting one annotation at a time.

### FreeBayes missed indels: long and repeat-embedded, hidden in the alignments

| Evidence | Missed indels | Correctly called indels |
| --- | --- | --- |
| Indel length 5 bp or longer | **43.4%** (244 of 562) | 13.5% |
| In a tandem repeat (2-4 bp unit) | **44.5%** | 20.6% |
| In a homopolymer | 31.0% | 45.7% |

- The hypothesis that homopolymers were FreeBayes's weak spot was wrong; homopolymer indels are
  under-represented among its misses. The enrichment is in long indels and tandem repeats.
- At every sampled site the indel was supported by reads (4-19 reads, MAPQ 60), but at an
  apparent allele fraction of about 0.2 instead of the expected 0.5: aligners often soft-clip or
  mismatch reads carrying a long indel instead of writing the indel. HaplotypeCaller and
  DeepVariant recover these reads through local reassembly; FreeBayes calls from the alignments as
  given.

### Limitations

- Context labels are heuristic (12 bp flanks; homopolymer checked before tandem repeat, so some
  repeat-unit insertions near a homopolymer are labeled homopolymer).
- The chr20-only reference likely inflates false positives in paralogous regions; a whole-genome
  run with decoys would test how much.
- Single sample (HG001) at ~40x; results may differ for other samples and depths.
