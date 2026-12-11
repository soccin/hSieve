# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

A bash script, `hSieve.sh`, that turns a PDX BAM mapped to a hybrid
human+mouse genome into human-only FASTQ and counts the input's reads by
species, plus `hSieveReport.R`, which collects those counts across samples
into a table and a PDF. There is no build, no package, and no test suite.
`README.md` documents the user-facing interface; this file covers what you
need to change the scripts safely.

## Verifying a change

```bash
bash -n hSieve.sh                                    # syntax
./hSieve.sh -n ../testBams/HCC9m1OT___Dn100.bam      # dry run, parses the header only
./hSieve.sh -p 17653_C -T /scratch/core001/bic/socci ../testBams/HCC9m1OT___Dn100.bam
./hSieve.sh -e -p 17653_C ../testBams/HCC9m1OT___Dn100.bam    # species counts only
Rscript hSieveReport.R FASTQ                                  # table + PDF
Rscript -e 'lintr::lint("hSieveReport.R")'
```

Test BAMs live outside the repo in `../testBams/`: `HCC9m1OT___Dn100.bam`
(177 MB, 3,137,086 records, ~90 s end to end) and `HCC9m1OT___Dn10.bam`
(1.3 GB). Both are hg38+mm39 hybrids with 6 read groups, one per lane, and no
index. Known-good result for `Dn100.bam`: 3,062,770 reads written, 0
singletons discarded.

The invariants worth re-checking after any change to the filter or the
conversion:

- R1 and R2 read names match line for line, and `samtools fastq` reports
  `discarded 0 singletons`.
- `./hSieve.sh -c <outroot>` reports COMPLETE with the expected read count.
- The `-b` BAM has no `SN:MM*` header line and no record referencing one.
- A reverse-strand record round-trips: the FASTQ sequence is the reverse
  complement of the BAM `SEQ`.
- The stats file has no `WARNING` line: the species count's `kept` equals
  the reads written, with and without `-u`.
- The species classes agree with counts taken straight from samtools
  filter expressions over all primary records (`-F 0x900`), for example
  ambiguous is
  `!flag.unmap && !flag.munmap && ((rname =~ "^MM39_" && !(mrname =~ "^MM39_")) || (!(rname =~ "^MM39_") && mrname =~ "^MM39_"))`.

To exercise edge paths, build variants of the test BAM with
`samtools reheader`: strip the `@RG` lines, rename `MM39_` to `MM10_`, or
remove the mouse `@SQ` lines entirely. The `-c` states are easiest to cover
by hand-writing status files into a throwaway tree, one per state, rather
than by trying to produce real failures.

Scratch and throwaway test trees belong under `/scratch/core002/nds`, not
`/tmp`.

## Design constraints in the script

These are not obvious from reading any single block, and breaking them
produces silently wrong FASTQ rather than an error.

**The filter must stay mate-symmetric.** It tests both `rname` and `mrname`,
so both ends of a pair are always kept or dropped together. A one-sided test
would orphan mates and singletons would start appearing.

**Mouse `@SQ` lines can only be dropped when they all sit after the human
ones.** BAM records store reference ids as positional integers into the
header, and `samtools reheader` does not remap them. The script checks the
ordering and falls back to keeping the mouse contigs. Do not remove that
check.

**`samtools split` numbers its output files by `@RG` order in the header.**
The `RG_IDS` and `LANES` arrays are built in that same order, so index `i`
corresponds to `rg_i.bam`. Keep them in step.

**`samtools fastq` excludes secondary and supplementary records by default**
(`-F 0x900`), which is what makes it safe for the filtered BAM to still
contain a stray secondary alignment whose primary was dropped.

**The status file is append-only after its opening block**, so a re-run
truncates it but a finishing run only adds lines. Readers must take the
*last* `status` line, which is what `status_value` does. `-c` never trusts a
`RUNNING` line on its own: a killed job never reaches the exit trap, so
`RUNNING` is confirmed against `squeue`, or against the pid when the run
started on the host doing the checking.

**The species count is a second copy of the filter.** `species_counts`
classifies each pair by the contig of each end, exactly as `FILTER` decides
what to keep (no MAPQ), and its awk works out the reads the filter keeps
from the same fields. Change the two together. After a conversion the
script compares that number with the reads written and writes a `WARNING`
into the stats file if they differ.

**The species count reads only first-in-pair primary records** and takes the
mate's side from `mrname` and flag `0x8`, counting two reads per pair. That
relies on consistent mate fields, which bwa followed by MarkDuplicates
gives; a BAM missing mates would show up as a kept-reads mismatch and as
singletons.

**`-e` never touches the status file**, because it may run beside a
conversion that already finished, and `-c` reads that file. It does not
write the mapping file either.

**The mapping file goes to `LAUNCH_DIR`, not the sample directory.** It is
`$PWD` captured at the top of the script; a job submitted with `-S` starts
in its submit directory, so the batch copy sees the same value. Do not add a
`--chdir` to the sbatch options without passing the launch directory
through. The file is removed when a conversion starts and written as the
last step, so it exists only for a run that finished.

**Lane labels come from the `@RG` `PU` tag**, which for IGO read groups ends
in `_L001`. The script falls back to numbering read groups when a `PU` has no
lane or two would collide.

## Cluster facts

- samtools is not on `PATH` by default; the script runs `module load
  samtools` (currently 1.20). Filter expressions using `mrname` need 1.13+.
- The default SLURM partition `cpu` is **not** usable by the `core001` or
  `test01` accounts: submission fails with "Invalid account or
  account/partition combination specified". Use `cmobic_cpu`, which validates
  without naming an account. Check combinations with
  `sbatch --test-only ... --wrap true`, which queues nothing.
- The `priority` QOS is allowed for account `core001` on `cmobic_cpu` and
  `cmobic_short`, but `cpushort` has `AllowQos=normal`, and sbatch rejects
  the whole job ("Invalid qos specification") if any partition in the list
  disallows the QOS. So the QOS is not an `#SBATCH` line: `-S` adds
  `--qos=priority` only when `qos_allowed` finds it in the `AllowQos` of
  every partition. `HSIEVE_SBATCH_OPTS="--test-only"` checks a submission
  end to end without queuing it.
- Sessions here frequently run **inside** an existing allocation, so
  `SLURM_JOB_ID` is set even at an interactive prompt. It cannot be used to
  detect "am I the batch job". The script passes an internal `-X` argument
  when it re-submits itself instead.
- `~/bin/sbatch` is a wrapper that copies the script to `.<name>.XXXXXX` in
  the script's directory and bakes in exports **after** the leading comment
  block. All `#SBATCH` directives must therefore precede the first executable
  line. Those temp copies are gitignored.
- `/tmp` is only 137 GB and shared; `/localscratch` is 2.8 TB and node-local,
  which is why it is the default scratch. On the login host
  `/localscratch/soccin` exists as a stray zero-byte regular file, so the
  script warns and falls back there; inside a job it is a usable directory.

## Conventions

- `FASTQ/`, `hsBAM/`, `SLM/`, and `*___hSieve_sample_mapping.txt` are
  outputs and are gitignored.
- Bump `VERSION` in the script when behaviour changes; it is written into the
  `@PG` line of the filtered BAM, the stats file, and the species table.
- `hSieveReport.R` follows the tidyverse style in `~/.claude/CLAUDE.md` and
  the user's `~/.lintr`; its colors come from the dataviz reference palette
  (slots 1-4), validated for adjacent use.

## Other agent configs

A Codex config exists at `~/.codex/config.toml`. If you want its user-level
items (MCP servers, slash commands, subagents, skills, instructions) brought
over, reply `/import` to see what is importable, then
`/import --yes=<digest>` to apply it. If `/import` is unavailable on this
surface, run `claude import` from a terminal.
