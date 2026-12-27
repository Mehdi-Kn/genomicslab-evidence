# GenomicsLab · Evidence guide

[Read the guide](https://mehdi-kn.github.io/genomicslab/website/evidence.html) · [Source records](modules/public/sources.json) · [Evidence register](modules/public/evidence.tsv)

## Which numbers can we verify?

![Ten arithmetic checks with seven within tolerance and three outside](results/figures/checks.png)

[Check the numbers](results/tables/checks.tsv) · [Audit code](scripts/audit.py)

Seven of ten comparisons agree under the stated rules. **Outside** means a numerical difference needs interpretation. The ten checks include two thresholds on the same workbook, so this is not an estimate of study reliability.

- The frozen 1 library gives 464,408,860 reads versus 465 million. Rounding only the total to the nearest million permits a gap of 500,000. The residual exceeds that by 91,140.
- The drought analysis counts a target once across days. Adjusted P below 0.01 recovers 12,523 genes. Using 0.05 adds 727. The comparison uses the number reported in Figure 1C and the accompanying text as the reference.
- The soil table sums to 334,359 versus 334,356 in the narrative. The source discrepancy remains unresolved.

A matching number verifies that calculation only. The remaining public studies below include new descriptive comparisons. Original sequencing files were unavailable.

| Study | Check or observation | Unresolved question |
|---|---|---|
| [01 · Linux and Bash](https://mehdi-kn.github.io/genomicslab/website/public/01-linux.html) | 45 of 50 chicks measured on day 21 | Reason for missed visits |
| [02 · R for biology](https://mehdi-kn.github.io/genomicslab/website/public/02-r.html) | Mean supplement difference by dose | Equivalence of supplements |
| [03 · Python for biology](https://mehdi-kn.github.io/genomicslab/website/public/03-python.html) | 37 flowers in the overlapping range | Accuracy in a new collection |
| [04 · Biological statistics](https://mehdi-kn.github.io/genomicslab/website/public/04-statistics.html) | Two tests agree on one adjusted contrast | Treatment mechanism |
| [05 · NGS fundamentals](https://mehdi-kn.github.io/genomicslab/website/public/05-ngs.html) | One total outside rounding tolerance | Cause of the discrepancy |
| [06 · Small variant discovery and annotation](https://mehdi-kn.github.io/genomicslab/website/public/06-variants.html) | 125,484,020 alternate alleles | Accuracy of variant discovery |
| [07 · Long reads and structural variants](https://mehdi-kn.github.io/genomicslab/website/public/07-structural-variants.html) | 173,366 structural variant loci | Long-read sensitivity |
| [08 · Bulk and small RNA transcriptomics](https://mehdi-kn.github.io/genomicslab/website/public/08-transcriptomics.html) | 12,523 genes at the methods cutoff | Original model fit and adjusted P values |
| [09 · Single-cell transcriptomics](https://mehdi-kn.github.io/genomicslab/website/public/09-single-cell.html) | 435 fewer genes per median cell on average after freezing | Generalization beyond one donor |
| [10 · Microbiome and metagenomics](https://mehdi-kn.github.io/genomicslab/website/public/10-metagenomics.html) | Direction differs by land use | Effect of river distance alone |
| [11 · Structural bioinformatics](https://mehdi-kn.github.io/genomicslab/website/public/11-proteins.html) | Resolution ranges from 0.48 to 1.50 Å | Local model accuracy |
| [12 · Reproducible workflows and HPC](https://mehdi-kn.github.io/genomicslab/website/public/12-workflows.html) | Table sum exceeds narrative by three | Which total is correct |
| [13 · Population genetics](https://mehdi-kn.github.io/genomicslab/website/public/13-population-genetics.html) | 13 groups have higher observed than expected heterozygosity | Mating mechanism |
| [14 · Evolutionary and comparative genomics](https://mehdi-kn.github.io/genomicslab/website/public/14-evolution.html) | 32,986 families and four rounded shares | Evolutionary origin of private families |

[All study figures](results/figures) · [Public tables](results/tables)


## Reproduce the results

Use Python 3.12 and R 4.5 with its standard datasets package on Linux or macOS. From the repository root run

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python scripts/reproduce.py
```

The script rebuilds in a temporary folder without copying any results. It checks each generated table against [the reference hashes](study.json) and checks figure dimensions and pixel variation. To save the regenerated outputs use `python scripts/reproduce.py --write`. Font rendering may differ by platform. The [GitHub workflow](.github/workflows/reproduce.yml) repeats this on Ubuntu.

The calculations use local inputs after installation. [Source snapshot](https://github.com/Mehdi-Kn/genomicslab/tree/de5f8d10df63724e44eca9c96df3f6c636b3d0f1) · [Code license](LICENSE) · [Content license](CONTENT-LICENSE.md). Third-party data retain their own terms.

## Related repositories

[GenomicsLab](https://github.com/Mehdi-Kn/genomicslab) · [Learning path](https://github.com/Mehdi-Kn/genomicslab-learning-path) · [Public experiments](https://github.com/Mehdi-Kn/genomicslab-public-experiments) · [Transcriptomics](https://github.com/Mehdi-Kn/genomicslab-transcriptomics)
