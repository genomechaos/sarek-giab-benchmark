# sarek-giab-benchmark

Benchmarking germline variant callers (HaplotypeCaller, DeepVariant, FreeBayes) with
nf-core/sarek 3.12.0 on GIAB HG001 (NA12878), chromosome 20, GRCh38, scored with hap.py.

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
