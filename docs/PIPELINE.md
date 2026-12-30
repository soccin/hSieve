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
  in the name. `.R1_<digits>.fastq.gz` and `.fq.gz` work too. An `R1`
  anywhere else is ignored.
- `fastq` is the R1 file. When `fastq_2` is empty or missing, the R2 name is
  worked out from the R1 name.
- Relative paths start from the project folder.
- Sample names hold letters, digits, `_`, `.`, and `-`, and start with a
  letter or digit. FASTQ names may also hold `+` and start with `_`, and end
  in `.fastq.gz` or `.fq.gz`.
- A FASTQ that is used twice, also through a link, stops the run. So does an
  R2 without its R1 in a FASTQ folder.
- Single-end reads (`SE`) are not supported.

The sheet, the FASTQ files, and the genome are checked before any SLURM job
is submitted. Every problem of a kind is listed, not only the first.

These checks run on the node of the head job. They do not show whether the
compute nodes can read the FASTQ. `/ifs/datadelivery`, for example, is
mounted on `isca006` but was missing on the compute nodes that were tried
(2026-12-29). Each pair then fails within seconds with
`[sievePair] ERROR: cannot read in_1/<R1 name>`. Copy the FASTQ to `/scratch`
or `/data1`, and change the sheet. Links to the files are not enough.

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

Use one project folder per sample sheet. Nothing is removed from `./out`:
when the sheet changes, FASTQ of pairs that are no longer in it, or that now
get a tag, stay in the `Sample_` folders, and the remap would read them too.
Move `./out` away before a run with a changed sheet.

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

`hSieve_species.tsv` has the sums of these counts per sample, and:

| Column | Meaning |
|---|---|
| `pairs` | FASTQ pairs of the sample |
| `pct_human`, `pct_mouse`, `pct_ambiguous`, `pct_unmapped`, `pct_kept` | percent of `reads` |
| `est_pct_human`, `est_pct_mouse` | species estimate, percent of `human` + `mouse` |

Columns of `hSieve_mapping.tsv`. The numbers are from `samtools stats`, for
human and mouse reads together, before the filter:

| Column | Meaning |
|---|---|
| `pairs`, `reads`, `reads_mapped` | FASTQ pairs, reads, and mapped reads |
| `pct_mapped`, `pct_properly_paired` | percent of `reads` |
| `error_rate` | mismatches per mapped base, a fraction; the PDF shows percent |
| `mean_read_length` | bases |
| `insert_mean`, `insert_sd` | insert size in bases, without the largest 1% |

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

At the end, `hSieve.sh` looks in `./out` for every output FASTQ of
`runlog/units.csv`. It lists those that are missing and exits 1.

## Failures and resuming

A failed `SIEVE_PAIR` or `REPORT` is run again with more memory, and
`SIEVE_PAIR` also with more time: once when it exits 1, as bwa, samtools, and
the checks do, and up to three times when it was killed (memory, time limit,
node problem). After the last attempt no new task starts, the running ones
finish, and the run stops. The two steps in the head job are not run again.

FASTQ of pairs that finished before the failure are in `./out`. Those that
finished after it are published by the resume. The tables, the mapping files,
and the report are written only when every pair is done.

To resume, start `hSieve.sh` from the same project folder with the same
sample sheet, and give the work folder of the last run as second argument. It
is printed as `NXF_WORK` and is in `runlog/cmd.sh.log`. Finished pairs are
taken from it and published again.

- Without a work folder every pair is mapped again, in a new one.
- A work folder that is not that of the last run is refused. Nextflow
  resumes only the last run, and publishes only files from the current work
  folder.
- So do not start `hSieve.sh` without a work folder, or another
  `nextflow run`, from the project folder before you resume.
- `-p` and `-w` can change in a resume. A change of `drop_unmapped` or of
  `scripts/sievePair.sh` maps every pair again.
- Nextflow does not notice a change in `conf/TOOLS.sh`. After a change of the
  bwa or samtools version, start without a work folder.
- A resumed task starts again with the resources of a first attempt. If it
  failed on every attempt for lack of memory or time, raise them in
  `conf/iris.config` first.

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

hSieve runs on IRIS only, for one user: the paths in these files, in
`hSieve.sh`, and in `00.SETUP.sh` are fixed.

`SIEVE_PAIR` asks for 12 CPUs, 32 GB, and 2 h 55 min, or 3 days when R1 and
R2 together are larger than `long_pair_gb` (6 GiB). Measured on two full-size
pairs:

| R1 + R2 | Read pairs | Time | Peak memory |
|---|---|---|---|
| 1.8 GiB | 11.9 million | 19 min | 10.9 GB |
| 7.2 GiB | 54.2 million | 82 min | 10.9 GB |

That is about 11 minutes per GiB, so a pair of 6 GiB needs about 70 minutes.
For other data, look at `realtime` and `peak_rss` in the trace.

For another hybrid genome, add a genome config and name it in `hSieve.sh`.
The mouse contigs need a common prefix that no human contig has.

## Changes from 1.x

hSieve 2 is a new program. Options, file names, and output folders of 1.x do
not work with it. The filter, the species classes, and the format of the
mapping file are the same.

| 1.x | 2.0 |
|---|---|
| input is a BAM mapped to a hybrid genome | input is a sample sheet of FASTQ; hSieve maps them |
| one sample per run | all samples of the sheet in one run |
| one pair of FASTQ per read group, named by lane | one per input pair, with the input names |
| `-S` submits the job | `sbatch hSieve.sh` |
| `-c` and `___hSieve.status` | exit status of the run, resume |
| `-u` | `drop_unmapped` in `conf/params.yaml` |
| `-m` | `mouse_prefix` in the genome config |
| `-b` keeps the human BAM | no BAM is written |
| `-e` counts only | gone; every run counts |
| `___hSieve.stats.txt`, `___hSieve.species.tsv` | `___hSieve.tsv`, `qc/hSieve_species.tsv` |
| `hSieveReport.R` started by hand | part of every run |
| a mapping file per sample, joined by hand | `meta/hSieve_sample_mapping.txt` |
