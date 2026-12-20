# Genet-level population genetic analyses of trembling aspen (*Populus tremuloides*)

This repository contains the R code and associated input files used to perform the genet-level population genetic analyses reported in the following publication.

## Associated publication

**Quiescent subterranean genotype bank in trembling aspen (*Populus tremuloides*) revealed by disturbance and maintained through root grafting**

Nataliia Kryvda, Ilga M. Porth, Roos Goessen, Mebarek Lamara, and Annie DesRochers.

*New Phytologist*

First published: 03 December 2026

**DOI:** [10.1111/nph.71802](https://doi.org/10.1111/nph.71802)

[View the published article](https://nph.onlinelibrary.wiley.com/doi/10.1111/nph.71802)

## Repository contents

This repository contains the R script and input files used for the genet-level population genetic analyses reported in the published manuscript and supplementary material.

| File | Description |
|---|---|
| `genet_level_population_genetics.R` | Main R script for genet-level population genetic analyses |
| `clonal_groups.xlsx` | Information on clonal groups |
| `dataset_1.xlsx` | Dataset used in the analyses |
| `README.md` | Repository documentation |

## Analyses

The R script performs the following analyses:

- Construction of consensus genotypes
- Observed heterozygosity (Ho)
- Expected heterozygosity (Hs)
- Inbreeding coefficient (FIS)
- Average number of alleles per locus
- Allelic richness
- Weir and Cockerham's FST
- Hedrick's standardized G''ST
- Jost's D

## Input data

The analyses require the following input files.

### VCF file

`second_filters_m4_p80_x0_s3.canonical.unlinked_0.5_100k.vcf`

The VCF file is available from Zenodo:

[https://doi.org/10.5281/zenodo.23169870](https://doi.org/10.5281/zenodo.23169870)

### Additional input files

The following Excel files are available directly in this GitHub repository:

- `clonal_groups.xlsx`
- `dataset_1.xlsx`

## Software and R packages

The analyses were performed using R and require the following packages:

- `vcfR`
- `openxlsx`
- `dplyr`
- `adegenet`
- `hierfstat`
- `mmod`

The required packages can be installed using:

```r
install.packages(c(
  "vcfR",
  "openxlsx",
  "dplyr",
  "adegenet",
  "hierfstat",
  "mmod"
))
```

## Reproducibility

The R code provided in this repository corresponds to the genet-level population genetic analyses reported in the published manuscript and supplementary material.

To reproduce the analyses:

1. Download the VCF file from Zenodo.
2. Download `clonal_groups.xlsx` and `dataset_1.xlsx` from this GitHub repository.
3. Install the required R packages.
4. Run `genet_level_population_genetics.R` in R.

## Code and data availability

The R scripts and associated input files used for the genet-level population genetic analyses are publicly available in this repository.

The original VCF file is archived on Zenodo:

[https://doi.org/10.5281/zenodo.23169870](https://doi.org/10.5281/zenodo.23169870)

These resources support the reproducibility of the analyses reported in the associated *New Phytologist* publication.

## Citation

If you use the code or associated data provided in this repository, please cite the original publication:

Kryvda, N., Porth, I. M., Goessen, R., Lamara, M., & DesRochers, A. (2026). Quiescent subterranean genotype bank in trembling aspen (*Populus tremuloides*) revealed by disturbance and maintained through root grafting. *New Phytologist*. https://doi.org/10.1111/nph.71802

## Contact

For questions regarding the code or analyses, please contact the authors of the associated publication.
