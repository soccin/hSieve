# hSieve

Extract the human reads from a PDX BAM that was mapped to a combined
human+mouse (hybrid) genome, and convert them back to FASTQ ready for
remapping against a human-only reference.

`hSieve.sh` does both steps in one pass: hybrid BAM in, per-read-group
`R1`/`R2` FASTQ out.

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
```

Output, with the sample name taken from the `@RG` `SM` tag:

```
FASTQ/Project_17653_C/Sample_HCC9m1OT/
    HCC9m1OT_L001_R1_000.fastq.gz
    HCC9m1OT_L001_R2_000.fastq.gz
    HCC9m1OT_L002_R1_000.fastq.gz
    ...
    HCC9m1OT___hSieve.stats.txt
```

One `R1`/`R2` pair per read group, so the lane structure of the original
FASTQ survives the round trip. With `-S` the job log lands in
`SLM/hSieve.<jobid>.out`.

## Input

A BAM mapped to a hybrid reference in which the mouse contigs were renamed

```
chr1  ==>  MM<build>_chr1
```

The build number is read off the `@SQ` lines, so `MM10_`, `MM39_`, and
whatever comes next all work without editing anything. Use `-m` to name the
prefix by hand if auto-detection picks the wrong one.

## What it does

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

## Output in detail

| File | Contents |
| --- | --- |
| `<sample>_<lane>_R1_000.fastq.gz` | first ends |
| `<sample>_<lane>_R2_000.fastq.gz` | second ends |
| `<sample>_<lane>_UP_000.fastq.gz` | reads whose mate did not survive, only if any |
| `<sample>___hSieve.stats.txt` | reads kept per read group |
| `<sample>___hSieve.status` | how the run ended, see below |
| `hsBAM/<input>___Hs.bam` | filtered human BAM and index, only with `-b` |

The lane label comes from the `@RG` `PU` tag, which for IGO read groups ends
in the flowcell lane. If that is missing, or two read groups would collide,
the read groups are numbered in header order instead and the script says so.

Empty `UP` files are deleted rather than left behind.

The stats file lists what was kept:

```
read_group   lane     reads_kept
1            L001     514576
1.1          L006     512368
...
TOTAL                 3062770
```

When the input BAM is indexed, a second block reports the human, mouse, and
unmapped split of the input from `samtools idxstats`, which costs nothing
extra. Without an index that block is simply omitted.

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
