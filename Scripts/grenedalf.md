# Processing poolseq samples using Grenedalf

We used [grenedalf](https://doi.org/10.1093/bioinformatics/btae508) v0.6.3 to handle our poolseq analyses (Czech et al. 2024). We used our filtered and indexed bam files (see [trim_align.md](https://github.com/poppynorthing/pere_landscape_genomics/blob/main/Scripts/trim_align.md)) as our input.

First, we calculated mean depth for each sample across the genome using [mosdepth](https://doi.org/10.1093/bioinformatics/btx699) v0.3.14 (Pederson and Quinlan 2017).

```
#!/bin/bash

#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --mem-per-cpu=4gb
#SBATCH --cpus-per-task=16
#SBATCH --time=1:00:00
#SBATCH --array=1-28%14

file=$(cat ./file_lists/samples.txt | sed -n ${SLURM_ARRAY_TASK_ID}p)

export MAMBA_ROOT_PREFIX=/home/u5/pcnorthing/micromamba
eval "$(/opt/ohpc/pub/apps/micromamba/2.0.2-2/bin/micromamba shell hook --shell bash)"
micromamba activate grenedalf

ALIGNDIR=sequences/aligned/dedup

# Calculate depth 
do mosdepth -t 8 -n "$file" "$file".dedup.bam

# Summarize
grep total *.mosdepth.summary.txt >> depth.txt
```
### Creating sync file

```
#!/bin/bash

#SBATCH --ntasks=1
#SBATCH --nodes=1
#SBATCH --mem-per-cpu=4gb
#SBATCH --cpus-per-task=16
#SBATCH --time=12:00:00

export MAMBA_ROOT_PREFIX=/home/u5/pcnorthing/micromamba
eval "$(/opt/ohpc/pub/apps/micromamba/2.0.2-2/bin/micromamba shell hook --shell bash)"
micromamba activate grenedalf

BAMS=sequences/aligned/dedup

grenedalf sync \
  --sam-path $BAMS \
  --reference-genome-fasta $REF \
  --sam-min-map-qual 20 \
  --sam-min-base-qual 20 \
  --out-dir sequences/sync_out \
  --file-prefix pools_ \
  --threads 8
```

### Calculating allele frequencies per locus in each pool

```
# Calculate allele frequency at each position in each pool
grenedalf frequency \
  --sam-path $BAMS/*.bam \
  --reference-genome-fasta $REF \
  --sam-min-map-qual 20 \
  --sam-min-base-qual 20 \
  --write-sample-alt-freq \
  --out-dir grenedalf_frequency
```

### Filtering allele frequencies

```
# Remove sites w/ data in fewer than 25 pools and a minor allele freq of less than 0.01

awk -F',' -v OFS=',' -v minpools=25 -v minmaf=0.01 '
NR==1 {print; next}
{
  n=0; s=0
  for (i=5;i<=NF;i++) if ($i ~ /^[0-9.eE+-]+$/) {n++; s+=$i}
  if (n < minpools) next
  p = s/n
  if (p < minmaf || p > 1-minmaf) next
  print
}' frequency.csv > frequency_filtered.csv

wc -l frequency_filtered.csv
ls -lh frequency_filtered.csv

# Remove sites w/ data in fewer than 25 pools and a minor allele freq of less than 0.01 and only keep one SNP per 10,000 bp

awk -F',' -v OFS=',' -v minpools=25 -v minmaf=0.05 -v bin=10000 '
NR==1 {print; next}
{
  n=0; s=0
  for (i=5;i<=NF;i++) if ($i ~ /^[0-9.eE+-]+$/) {n++; s+=$i}
  if (n < minpools) next
  p = s/n
  if (p < minmaf || p > 1-minmaf) next
  b = int($2/bin)
  if ($1==lastchr && b==lastbin) next
  lastchr=$1; lastbin=b
  print
}' frequency.csv > frequency_filtered.csv

wc -l frequency_filtered.csv
ls -lh frequency_filtered.csv
```

### Calculating overall between-pool Fst

```
grenedalf fst \
  --sync-path "$SYNC" \
  --reference-genome-fasta $REF \
  --method unbiased-hudson \
  --pool-sizes $SIZES \
  --window-type genome \
  --filter-sample-min-read-depth 20 \
  --filter-sample-max-read-depth 200 \
  --filter-sample-min-count 2 \
  --filter-total-only-biallelic-snps \
  --window-average-policy valid-loci \
  --threads 8 \
  --out-dir fst_out \
  --file-prefix genome_wide_
```

### Calculating Fst in sliding 50kb windows
```
grenedalf fst \
  --sync-path $SYNC \
  --reference-genome-fasta $REF \
  --method unbiased-hudson \
  --pool-sizes $SIZES \
  --window-type interval \
  --window-sliding-width 50000 \
  --window-sliding-stride 10000 \
  --window-average-policy valid-loci \
  --omit-na-windows \
  --filter-sample-min-read-depth 20 \
  --filter-sample-max-read-depth 200 \
  --filter-sample-min-count 2 \
  --filter-total-only-biallelic-snps \
  --threads 8 \
  --out-dir fst_out \
  --file-prefix window_50kb_
```

### References

Brent S Pedersen, Aaron R Quinlan, Mosdepth: quick coverage calculation for genomes and exomes, Bioinformatics, Volume 34, Issue 5, March 2018, Pages 867–868, https://doi.org/10.1093/bioinformatics/btx699

Lucas Czech, Jeffrey P Spence, Moisés Expósito-Alonso, grenedalf: population genetic statistics for the next generation of pool sequencing, Bioinformatics, Volume 40, Issue 8, August 2024, btae508, https://doi.org/10.1093/bioinformatics/btae508
