# hSieve

Human-only FASTQ from PDX paired-end FASTQ. Reads are mapped to a hybrid
human+mouse genome, read pairs with an end on a mouse contig are dropped,
and the rest is written as FASTQ, with a BIC mapping file and a QC report.

Details: [docs/PIPELINE.md](docs/PIPELINE.md)

## Install

From the project folder, once per clone:

```bash
git clone git@github.com:soccin/hSieve.git
./hSieve/00.SETUP.sh
```

## Run

From the project folder:

```bash
sbatch ./hSieve/hSieve.sh -p 00000_A mapping.txt
```

Or without SLURM for the head job:

```bash
./hSieve/hSieve.sh -p 00000_A mapping.txt
```

The sample sheet is a BIC mapping file or a CSV. One of each kind is in
`examples/`.

The FASTQ must be on a file system that the compute nodes can read, such as
`/scratch` or `/data1`. Copy them there first if they are not.

Output goes to `./out`. The input of the remap is
`out/meta/hSieve_sample_mapping.txt`; the report is
`out/qc/hSieve_report.pdf`.

## Resume

From the same project folder, with the same sample sheet and the work folder
of the last run. It is printed as `NXF_WORK` in the job log, and is also in
`out/runlog/cmd.sh.log`:

```bash
sbatch ./hSieve/hSieve.sh -p 00000_A mapping.txt \
    /scratch/core001/bic/socci/HSieve/20261227_193000
```

Without the work folder, every pair is mapped again.

## Publish pairs that failed the read count check

```bash
sbatch ./hSieve/hSieve.sh -w -p 00000_A mapping.txt \
    /scratch/core001/bic/socci/HSieve/20261227_193000
```

## Help

```bash
./hSieve/hSieve.sh -h
```

## BAM input

hSieve 2 does not read BAM files. hSieve 1.x, which does, is at commit
`05a22d8`:

```bash
git clone git@github.com:soccin/hSieve.git hSieve1
git -C hSieve1 checkout 05a22d8
```

What changed from 1.x:
[docs/PIPELINE.md](docs/PIPELINE.md#changes-from-1x)
