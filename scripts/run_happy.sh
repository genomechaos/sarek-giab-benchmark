#!/usr/bin/env bash
# Benchmark each caller against GIAB HG001 v4.2.1 (chr20, high-confidence regions) with hap.py + vcfeval.
set -euo pipefail
VC=results_chr20/variant_calling
declare -A Q=(
  [deepvariant]=$VC/deepvariant/NA12878/NA12878.deepvariant.vcf.gz
  [haplotypecaller]=$VC/haplotypecaller/NA12878/NA12878.haplotypecaller.filtered.vcf.gz
  [freebayes]=$VC/freebayes/NA12878/NA12878.freebayes.filtered.vcf.gz
)
mkdir -p happy
for c in deepvariant haplotypecaller freebayes; do
  docker run --rm -v "$PWD":/data -w /data jmcdani20/hap.py:v0.3.12 \
    /opt/hap.py/bin/hap.py truth/HG001_chr20_truth.vcf.gz "${Q[$c]}" \
      -f truth/HG001_chr20_highconf.bed -r ref/chr20.fa -l chr20 \
      --engine=vcfeval --threads 8 -o happy/$c
done
