# CLAUDE.md

Guidance for Claude Code when working in this repository.

hSieve 2 is a Nextflow pipeline (26.10, static typing) for IRIS that writes
human-only FASTQ from PDX paired-end FASTQ. `docs/PIPELINE.md` says how it
works, `docs/NF_SCRIPTING_INFO.md` holds the rules for wrapping pipelines on
IRIS and the lessons from building this one. Read both before a change.

## Rules

- The repo is public. No real sample, project, or flowcell name in any file.
  Use `SAMPLE01`, `Project_00000_A`, and made-up data.
- The repo is cloned into a project folder and run from there. Nothing a run
  writes belongs in the repo.
- Never write to a node's `/tmp`, and nothing under `~`.
- Do not start `hSieve.sh` or `00.SETUP.sh` unless the user asks.
- The README holds install and run commands only, in lines of at most 80
  characters. Details go in `docs/`.
- The version is set in `nextflow.config` (`manifest.version`) and nowhere
  else. Tool paths are set in `conf/TOOLS.sh`, the Nextflow version in
  `conf/ENV.sh`.

## Checks after a change

Run them from the project folder, with `TMPDIR` and `NXF_HOME` set to
folders on `/localscratch` or `/scratch`:

```bash
bash -n hSieve/hSieve.sh
shellcheck -x -P hSieve hSieve/hSieve.sh hSieve/00.SETUP.sh \
    hSieve/scripts/sievePair.sh hSieve/tests/*.sh
hSieve/tests/run.sh
hSieve/bin/nextflow -log $TMPDIR/nf.log lint hSieve/main.nf \
    hSieve/modules hSieve/nextflow.config hSieve/conf/*.config
Rscript -e 'lintr::lint_dir("hSieve/scripts")'
```

`tests/run.sh` needs samtools, `Rscript`, and testthat, and no SLURM. It does
not run the workflow. A change to `main.nf`, `modules/`, or `iris.config`
needs a run with stand-ins for bwa and SLURM (`docs/NF_SCRIPTING_INFO.md`,
section 18), and a second run from the same project folder. A change to
`sievePair.sh` also needs a run on a real pair in a SLURM job, because bwa
loads the whole hybrid index.

## What breaks without an error

**The output FASTQ have the names of the input FASTQ.** Nextflow stages
inputs as links, so a task that writes `X_R1.fastq.gz` next to a staged
`X_R1.fastq.gz` writes into the raw data. The inputs are staged in `in_1/`
and `in_2/`, and `sievePair.sh` refuses an output path that exists. Keep
both.

**The filter must treat both ends alike.** It tests `rname` and `mrname`, so
both ends of a pair are kept or dropped together. The species counter is a
second copy of the same rule. Change the two together; the check of `kept`
against `written` compares them.

**bwa exits 0 when R1 and R2 have different numbers of reads.** It only
prints a warning. `sievePair.sh` looks for it in bwa's log.

**Every program that reads the stream is waited for.** Do not replace the
named pipes with `tee >(...)`: bash does not report a failure inside
`>(...)`.

**bwa always gets 8 threads.** Without `-K` its batch size follows the thread
count, so another number can change alignments.

**`samtools stats` runs with `-m 1`.** By default it cuts the insert-size
histogram at 99% of the pairs, and such histograms cannot be added up. The
report applies the 99% rule after summing.

**Task inputs decide what is mapped again.** The version, the genome name,
and `-w` are left out of the inputs of `SIEVE_PAIR` for that reason. `-w`
takes effect in `COLLECT` and in the `publish:` section of `main.nf`.

**Nextflow publishes only files from the current work folder.** With
`-resume` and a new work folder, finished pairs are taken from the cache but
their FASTQ do not reach `./out`, and the run exits 0. `hSieve.sh` passes
`-resume` only with `WORK_DIR`, refuses a `WORK_DIR` that is not that of the
last run, and checks at the end that every FASTQ is there. Keep all three.

**The last failure of a task must be `'finish'`.** A `'retry'` beyond
`maxRetries` kills the running pairs, and `'terminate'` cuts FASTQ that are
being copied to `./out`.
