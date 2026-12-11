# hSieve

Extract the human reads from a PDX BAM that was mapped to a combined
human+mouse (hybrid) genome, and convert them back to FASTQ ready for
remapping against a human-only reference.

`hSieve.sh` does both steps in one pass: hybrid BAM in, per-read-group
`R1`/`R2` FASTQ out. Every run also counts the reads of the input by species
(human, mouse, ambiguous, unmapped) and estimates the human and mouse
content of the sample; `hSieveReport.R` collects those counts across samples
into one table and one plot.

## Quick start

```bash
# Submit to SLURM (the usual case)
./hSieve.sh -S -p 17653_C /path/to/Sample___MD.bam

# Run here and now
./hSieve.sh -p 17653_C /path/to/Sample___MD.bam

# See what it would do without doing it
./hSieve.sh -n -p 17653_C /path/to/Sample___MD.bam

# How did all the runs end?
./hSieve.sh -c FASTQ

# Species counts only, e.g. for a BAM converted before they existed
./hSieve.sh -S -e -p 17653_C /path/to/Sample___MD.bam

# Table and plot of the species counts of every sample under FASTQ
Rscript hSieveReport.R FASTQ
```

Output, with the sample name taken from the `@RG` `SM` tag:

```
FASTQ/Project_17653_C/Sample_HCC9m1OT/
    HCC9m1OT_L001_R1_000.fastq.gz
    HCC9m1OT_L001_R2_000.fastq.gz
    HCC9m1OT_L002_R1_000.fastq.gz
    ...
    HCC9m1OT___hSieve.stats.txt
    HCC9m1OT___hSieve.species.tsv
./HCC9m1OT___hSieve_sample_mapping.txt
```

One `R1`/`R2` pair per read group, so the lane structure of the original
FASTQ survives the round trip. With `-S` the job log lands in
`SLM/hSieve.<jobid>.out`.

The mapping file is written into the directory `hSieve.sh` was run from, one
per sample. Concatenate them into a BIC mapping file for the remap:

```bash
cat *___hSieve_sample_mapping.txt > Proj_17653_C_sample_mapping.txt
```

## Input

A BAM mapped to a hybrid reference in which the mouse contigs were renamed

```
chr1  ==>  MM<build>_chr1
```

The build number is read off the `@SQ` lines, so `MM10_`, `MM39_`, and
whatever comes next all work without editing anything. Use `-m` to name the
prefix by hand if auto-detection picks the wrong one.

## What it does

0. **Count.** Reads the input once and counts its reads by species, with
   the same rule the filter uses. See *Species content* below.

1. **Filter.** Drops every alignment whose own contig *or* whose mate contig
   is mouse, using a samtools filter expression:

   ```
   !(rname =~ "^MM39_" || mrname =~ "^MM39_")
   ```

   The test is mate-symmetric, so both ends of a pair are always kept or
   dropped together and no orphan mates are produced.

2. **Rewrite the header.** The mouse `@SQ` lines are removed, so the filtered
   data is a plain human BAM rather than a hybrid one with dead contigs. This
   only happens when all mouse contigs sit after all human ones in the header;
   otherwise dropping them would shift the reference ids stored in the
   records, and the script says so and keeps them.

3. **Split by read group**, then name-collate each group and write gzipped
   FASTQ. Secondary and supplementary alignments are excluded, since only the
   primary alignment carries the original sequence. Reverse-strand reads are
   restored to their original orientation.

Nothing but the per-read-group pieces is written unless you ask for the BAM
with `-b`, so the filtered BAM never has to be materialized in full.

## Options

```
  -o DIR   FASTQ output root                      [FASTQ]
  -p TAG   project tag for the output path        [NNNN]
  -s NAME  sample name                            [@RG SM of the BAM]
  -m PRE   mouse contig prefix                    [auto-detect, e.g. MM39_]
  -b       also keep the filtered human BAM, in   [hsBAM]
  -c DIR   report how the runs under DIR ended and stop
  -e       only count reads by species: no FASTQ, no status file
  -u       drop pairs with both ends unmapped     [keep them]
  -t N     threads                                [8]
  -T DIR   scratch directory for temporary files  [/localscratch/$USER]
  -S       submit to SLURM with sbatch
  -n       dry run: report the plan and stop
  -V       print version
  -h       help
```

Environment:

| Variable | Meaning |
| --- | --- |
| `HSIEVE_PARTITION` | SLURM partition for `-S`, default `cmobic_cpu` |
| `HSIEVE_SBATCH_OPTS` | further sbatch options, appended last so they win |

`-S` re-submits the same command line with `-c $THREADS --mem 16G -t
24:00:00`. Submitting from inside an existing allocation works, so you can
call it from an interactive session.

The job asks for the `priority` QOS when every partition in
`HSIEVE_PARTITION` allows it (`cmobic_cpu` and `cmobic_short` do). If one
does not (`cpushort` allows only `normal`), it is left out and the job runs
under the default QOS; the script says so. The 24-hour limit is longer than
the short partitions allow, so with them also pass a time limit, e.g.
`HSIEVE_SBATCH_OPTS="-t 2:00:00"`.

## Output in detail

| File | Contents |
| --- | --- |
| `<sample>_<lane>_R1_000.fastq.gz` | first ends |
| `<sample>_<lane>_R2_000.fastq.gz` | second ends |
| `<sample>_<lane>_UP_000.fastq.gz` | reads whose mate did not survive, only if any |
| `<sample>___hSieve.stats.txt` | reads kept per read group, reads by species |
| `<sample>___hSieve.species.tsv` | reads by species as a one-row table, see below |
| `<sample>___hSieve.status` | how the run ended, see below |
| `hsBAM/<input>___Hs.bam` | filtered human BAM and index, only with `-b` |
| `./<sample>___hSieve_sample_mapping.txt` | BIC mapping line, in the run directory, see below |

The lane label comes from the `@RG` `PU` tag, which for IGO read groups ends
in the flowcell lane. If that is missing, or two read groups would collide,
the read groups are numbered in header order instead and the script says so.

Empty `UP` files are deleted rather than left behind.

The stats file lists what was kept, then the species content of the input:

```
read_group   lane     reads_kept
1            L001     514576
1.1          L006     512368
...
TOTAL                 3062770

# reads in the input by species, pairs judged by the filter rule
class               reads      pct
human             3062174    97.68
mouse               70864     2.26
ambiguous            1302     0.04
unmapped              596     0.02
total             3134936

# species estimate, from human and mouse reads only
human_pct       97.74
mouse_pct        2.26
```

The mapping file is one tab-separated line in the BIC format: library,
sample, run, FASTQ directory (absolute), and `PE`. hSieve FASTQ has no
sequencing run of its own, so the run column is `hSieve_<version>`:

```
_1	HCC9m1OT	hSieve_1.4.0	/abs/path/FASTQ/Project_17653_C/Sample_HCC9m1OT	PE
```

It is written only when a conversion finishes, and removed when a new one
starts, so a failed re-run leaves no stale line. `-e` does not write it.

## Species content

Before filtering, every run reads the input once more and sorts its read
pairs into four classes by the rule the filter itself uses: the contig each
end is placed on. MAPQ plays no part, since it plays none in the filter.

| Class | Pair | Filter |
| --- | --- | --- |
| `human` | every mapped end on a human contig | kept |
| `mouse` | every mapped end on a mouse contig | dropped |
| `ambiguous` | one end on a human contig, the other on a mouse contig | dropped |
| `unmapped` | neither end maps | kept, dropped with `-u` |

A pair with one end unmapped takes the species of the other end. Counts are
in reads (two per pair), primary records only, duplicates included, so they
add up to the reads of the input that `samtools fastq` would write.

The **species estimate** is human / (human + mouse): ambiguous and unmapped
reads are left out, which is the same as splitting them in the proportion
of the rest. It is a fraction of reads, not of cells.

The same count tells how many reads the filter keeps, and after the
conversion the script checks that against the reads written. A difference
means the input's mate fields disagree, and the stats file then ends with a
`WARNING` line.

`<sample>___hSieve.species.tsv` holds the same numbers as one row with a
header, for `hSieveReport.R`:

| Column | Meaning |
| --- | --- |
| `reads` | primary reads in the input |
| `human` `mouse` `ambiguous` `unmapped` | reads per class |
| `pct_*` | the same as % of `reads` |
| `est_pct_human` `est_pct_mouse` | species estimate |
| `kept` | reads the filter keeps, which a conversion writes |
| `mouse_prefix` `version` `input` | provenance |

`-e` runs only this count and writes only this file, into the usual sample
directory. Use it on BAMs converted before the count existed; it leaves
their FASTQ and status file alone. The count reads the whole BAM once, at about
1.4M reads a second with 8 threads (23 s for the 31M-read test BAM), so a
full 260M-read sample adds three to four minutes.

## Report across samples

```bash
Rscript hSieveReport.R [-o PREFIX] DIR [DIR ...]
```

Finds every `*___hSieve.species.tsv` under the given directories and writes,
in the current directory,

- `PREFIX.tsv`: one row per sample, the columns above, with percentages
  recomputed from the counts;
- `PREFIX.pdf`: the species estimate per sample as a human/mouse bar, and
  the four classes as % of all reads, one panel per class, each with its own
  scale so the small classes are readable.

`PREFIX` defaults to `hSieve_species`. A sample found in more than one table
stops the report; pass narrower directories.

## Checking how the runs ended

Every run writes a status file into its sample directory. It is opened when
the conversion starts and closed by an exit trap, so a run that dies still
leaves a record of how it died:

```
sample        HCC9m1OT
input         /path/to/HCC9m1OT___MD.bam
host          isco006
pid           1651827
slurm_job     12545927
log           /path/to/SLM/hSieve.12545927.out
started       2026-09-12 10:06:11
status        RUNNING
finished      2026-09-12 10:07:05
elapsed_sec   54
reads         3062770
status        COMPLETE
```

`-c` walks an output root, reads those files, and summarises:

```
$ ./hSieve.sh -c FASTQ
SAMPLE                   LANES        READS  STATUS
Crash02                      0            -  FAILED (exit 143)
Done01                       6      3062770  COMPLETE
Killed03                     0            -  FAILED (job 12495262 left the queue unfinished)
Legacy05                     1            -  UNKNOWN (no status file)
Queued04                     0            -  RUNNING (job 11722596)

5 samples: 1 complete, 2 failed, 1 running, 1 unknown

look at:
  Crash02                  /path/to/FASTQ/Project_A/Sample_Crash02
  Killed03                 /path/to/SLM/hSieve.12495262.out
```

A run that is still marked `RUNNING` is cross-checked before being believed:
against `squeue` if it has a SLURM job id, against the process if it started
on this host. A job killed outright never gets to write its ending, so
`RUNNING` with no job in the queue is reported as failed.

`-c` needs neither samtools nor scratch space, and exits non-zero if any run
failed, so it can gate the next step of a pipeline.

## Requirements

- samtools 1.13 or newer, for the `mrname` filter expression. The script
  loads the `samtools` module if samtools is not already on `PATH`.
- Scratch space for collating. The default is node-local `/localscratch`,
  since `/tmp` is small; override with `-T`.

## Notes

Reads with both ends unmapped carry no contig, so they are neither human nor
mouse and are kept by default. They are candidate human reads that simply
failed to map against the hybrid reference. Use `-u` to drop them.

The conversion uses `samtools collate` and `samtools fastq` rather than
Picard `RevertSam` and `SamToFastq`. It is much faster, needs no JVM, and on
the test data produced pairs in perfect lock step with zero singletons.
