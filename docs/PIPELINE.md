# How hSieve works

Each FASTQ pair is one SLURM job. In that job `bwa mem` maps the pair to the
hybrid genome, and three programs read its output at the same time:

```
bwa mem -t 8 INDEX R1 R2
   |--> species counter    --> counts table
   |--> samtools stats     --> mapping metrics
   '--> samtools view -e FILTER | samtools fastq --> human R1 and R2
```

No BAM is written. Per-sample numbers are sums over the pairs of the sample.

| Step | Script | Where it runs |
|---|---|---|
| `NORMALIZE_INPUT` | `scripts/normalizeInput.R` | head job |
| `SIEVE_PAIR`, one per pair | `scripts/sievePair.sh` | SLURM |
| `COLLECT` | `scripts/collectSamples.R` | head job |
| `REPORT` | `scripts/hSieveReport.R` | SLURM |

## Sample sheets

The format is told by the content, not the file name. Examples are in
`examples/`.

| Format | Columns |
|---|---|
| BIC mapping file | tab-separated, no header: library, sample, run, FASTQ folder, `PE` |
| Directory sheet | CSV with the header `sample,fastq_dir` |
| File sheet | CSV with the header `sample,fastq` or `sample,fastq,fastq_2` |

- A sample can have several rows.
- FASTQ folders are searched with their subfolders, and links are followed.
- R1 files end in `_R1_<digits>.fastq.gz` or `_R1.fastq.gz`, or have `.R1.`
  in the name. `.fq.gz` works too. An `R1` anywhere else is ignored.
- `fastq` is the R1 file. When `fastq_2` is empty or missing, the R2 name is
  worked out from the R1 name.
- Relative paths start from the project folder.
- Single-end reads (`SE`) are not supported.

The sheet, the FASTQ files, and the genome are checked before any SLURM job
is submitted. Every problem of a kind is listed, not only the first.

## Output

```
out/
  FASTQ/Project_<tag>/Sample_<sample>/
      <input R1 name>                     human reads, one pair of files
      <input R2 name>                     per input pair
      <sample>___hSieve.tsv               counts, one row per pair
  meta/hSieve_sample_mapping.txt          BIC mapping file, all samples
  meta/<sample>___hSieve_sample_mapping.txt
  qc/hSieve_species.tsv                   species counts per sample
  qc/hSieve_mapping.tsv                   mapping metrics per sample
  qc/hSieve_report.pdf
  runlog/
```

If two pairs of a sample have the same file name, each output name gets a
tag in front, `<tag>__<name>`: the run of the BIC mapping file, or the
nearest parent folder that differs.

`runlog/` holds the command (`cmd.sh.log`), the sample sheet, the list of
pairs (`units.csv`), `warnings.txt`, and Nextflow's trace, report, and
timeline.

Columns of `<sample>___hSieve.tsv`. All counts are reads, two per pair:

| Column | Meaning |
|---|---|
| `sample`, `fastq_1`, `out_1` | sample, input R1 file, output R1 name |
| `reads` | reads in the pair of files |
| `human`, `mouse`, `ambiguous`, `unmapped` | reads per class, see below |
| `kept` | reads the filter keeps |
| `written` | reads in the output FASTQ |
| `singletons` | reads left out because their mate was missing |
| `warning` | `none`, or what does not add up |
| `mouse_prefix`, `genome`, `version` | what the pair was run with |

## Species classes

A pair is judged by the contig of each end. MAPQ is not used.

| Class | Pair | Filter |
|---|---|---|
| `human` | every mapped end on a human contig | kept |
| `mouse` | every mapped end on a mouse contig | dropped |
| `ambiguous` | one end on a human contig, the other on a mouse contig | dropped |
| `unmapped` | neither end maps | kept, dropped with `drop_unmapped` |

The species estimate is human / (human + mouse). It is a fraction of reads,
not of cells.

## Checks

`sievePair.sh` compares numbers that are counted independently:

1. The reads given to bwa, the reads counted by class, and the reads in
   `samtools stats` are the same number. A difference means that a program
   missed part of the data. It always fails the job.
2. The reads written are the reads the filter keeps, and no read lost its
   mate. A difference means that the mate fields of the alignments do not
   agree. The pair gets a `warning`, and the run stops in `COLLECT` before
   the tables and mapping files are written.

With `-w` the pairs of point 2 are published, and listed in
`runlog/warnings.txt` and at the end of the job log. Resuming with `-w` does
not map anything again.

## Failures and resuming

A failed task is run once more with more memory and time. When it fails
again, the running tasks finish, their FASTQ are published, and the run
stops. The tables, the mapping files, and the report are written only when
every pair is done.

To resume, start `hSieve.sh` from the same project folder with the same
sample sheet. Finished pairs are found through `.nextflow/` in the project
folder, and their work folder must still exist. Do not start another
`nextflow run` from that folder in between. A resumed task starts again with
the resources of a first attempt, so a task that needs more than its retry
got needs a change in `conf/iris.config`.

Nothing is cleaned up. Work folders are in
`/scratch/core001/bic/socci/HSieve/`, temporary files in
`/localscratch/soccin/hSieve/` on each node.

## Settings

| File | Content |
|---|---|
| `conf/params.yaml` | `drop_unmapped`, `long_pair_gb` |
| `conf/genome_hg38_mm39.config` | genome name, FASTA index, bwa index, mouse prefix |
| `conf/iris.config` | SLURM partitions, resources, retries, temporary files |
| `conf/TOOLS.sh` | paths of bwa, samtools, R, and the R library |
| `conf/ENV.sh` | Nextflow version, home, and work folder |

`SIEVE_PAIR` asks for 12 CPUs, 32 GB, and 2 h 55 min, or 3 days when R1 and
R2 together are larger than `long_pair_gb` (6 GiB). These numbers are
estimates. Set them from `peak_rss` and `realtime` in the trace of a
full-size run.

For another hybrid genome, add a genome config and name it in `hSieve.sh`.
The mouse contigs need a common prefix that no human contig has.
