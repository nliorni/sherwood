<p align="center">
  <img alt="sherwood" src="images/logo.svg" width="420">
</p>

**sherwood** finds tandem duplications at a chosen locus in targeted DNA sequencing made with
**primer-anchored (anchored multiplex) PCR**: every read pair starts at a gene-specific primer
and ends at a random fragmentation point, tagged with a UMI. It was built for **FLT3 internal
tandem duplications (FLT3-ITD)** and works for any locus described in its catalog.

For each duplication it reports the exact length and junction, and the allele fraction twice:
the **naive** estimate most pipelines report, and a **reach-matched** estimate that removes the
bias against long duplications, with a 95% confidence interval. For each sample it reports
library saturation and the detection limit, which show whether deeper sequencing or more input
DNA would improve sensitivity.

<p align="center">
  <img alt="Naive and reach-matched allele fractions against the simulated truth" src="images/af_comparison.png" width="640">
</p>

## Start here

| | |
|---|---|
| [Installation](installation.md) | Conda environment, pip, reference genome |
| [Tutorial](tutorial.md) | A simulated cohort from FASTQ to report in about a minute |
| [Usage](usage.md) | Commands, options, the Snakemake workflow, Slurm |
| [Inputs](inputs.md) | Read structure, panel files, presets, loci |
| [Outputs](outputs.md) | Every file and column, and how to read them |
| [Methods](methods.md) | The algorithm and the estimator, with its derivation and limitations |
| [FAQ](faq.md) | Common questions and problems |

```bash
git clone https://github.com/nliorni/sherwood.git && cd sherwood
conda env create -f environment.yml && conda activate sherwood
bash examples/tutorial.sh
```

sherwood is research software and is not a medical device.
