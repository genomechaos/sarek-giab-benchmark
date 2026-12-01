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
