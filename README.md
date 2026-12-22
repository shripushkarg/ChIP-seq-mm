# Mouse ChIP-seq pipeline

A Snakemake workflow for single-end ChIP-seq with input controls, built for a RUNX1 experiment on GRCm39.

```
FASTQ -> fastp -> bowtie2 -> filter and deduplicate -> HOMER peaks vs input -> blacklist filter -> reproducible peaks -> annotation, motifs
                                 -> bigWig, fingerprint, correlation, TSS profile, FRiP, MultiQC
```

## Run it

1. Install Snakemake 8 or later: `conda create -n snakemake -c conda-forge -c bioconda "snakemake>=8" pandas`
2. List your samples in `config/samples.csv`. Each IP sample names its input sample in `control`.
3. Check the genome, blacklist and cutoffs in `config/config.yaml`.
4. Preview, then run:

```bash
./run_pipeline.sh --cores 16 --dry-run
./run_pipeline.sh --cores 16
```

For an SGE cluster, install `snakemake-executor-plugin-cluster-generic` and use the command at the top of `run_pipeline.sh`. Tool versions are pinned in `workflow/envs/`, and Snakemake installs them on first run.

## Output

| Path | What it is |
|---|---|
| `results/peaks/reproducible.bed` | Peaks found in at least `min_replicates` IP samples |
| `results/annotation/reproducible.txt` | Nearest gene and genomic feature for each peak |
| `results/motifs/reproducible/` | Known and de novo motifs. Set `motifs: false` to skip |
| `results/plots/fingerprint.png` | IP curves should bend away from input curves |
| `results/plots/correlation.png` | Spearman correlation between samples |
| `results/qc/frip.tsv` | Fraction of reads in peaks |

## Blacklist

The widely used ENCODE mouse blacklist is in mm10 coordinates and this genome is GRCm39 (mm39). Convert it with UCSC liftOver, then set `blacklist` in the config. It is off by default, because filtering with the wrong build removes the wrong regions.

## Status of the original results

`report/` holds the 2024 write-up and its figures. They came from the earlier version of this workflow and should be regenerated before anyone relies on them:

- **Peaks were called without the input control.** The input directory was passed to `findPeaks` without `-i`, and HOMER ignores it there.
- **Genome builds were mixed.** Reads were aligned to mm39, but the blacklist and annotation used mm10.
- **Sample correlation was 1.00 for every pair**, IP and input included. That usually means a few extreme bins dominate Pearson correlation, so it says nothing about replicate quality.
- **Peak counts do not add up.** The report lists 17,623 reproducible peaks and 17,989 after blacklist filtering, but filtering can only lower the count.

## Test it

This simulates a small genome with 38 known sites, runs everything, and checks the peaks:

```bash
python tests/make_toy_data.py toy
snakemake -s workflow/Snakefile --configfile toy/config.yaml --cores 2 --software-deployment-method conda
python tests/make_toy_data.py toy --check
```
