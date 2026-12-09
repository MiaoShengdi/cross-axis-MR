# Data sources and retrieval

Raw summary statistics are not redistributed in this repository. This file
records exactly what was downloaded and how the region files for colocalisation
were produced, so that the analysis can be rebuilt from scratch.

## 1. Exposures

MiBioGen consortium gut microbiome GWAS (18,340 individuals, 24 cohorts,
European ancestry). The release used here is the whole-genome significant plus
suggestive hit table (`MBG.allHits.p1e4.txt`, 122,110 rows). Place it at:

```
data/raw/MBG.allHits.p1e4.txt
```

`01_prepare_exposure.R` keeps rows with P < 1e-4, removes palindromic A/T and C/G
pairs, and keeps one record per SNP per taxon. The cleaned table has 2,804 rows,
2,195 unique SNPs and 211 taxa (197 unique names). Note that the release does not
carry allele frequencies, so palindromic SNPs cannot be resolved by frequency and
are dropped instead.

Two other practical points: coordinates in this release are hg19, so matching to
the outcomes relies on rsID only; and three taxon names (*Actinobacteria*,
*unknownfamily*, *unknowngenus*) each appear at two taxonomic levels, which is
why 211 entries correspond to 197 names.

## 2. Outcomes

FinnGen release 12 (https://r12.finngen.fi/), 18 endpoints:

| Axis | Endpoint | Cases | Controls |
|---|---|---|---|
| Gut | K11_IBS | 13,268 | 394,725 |
| Gut | K11_IBD_STRICT | 10,960 | 489,388 |
| Gut | K11_UC_STRICT2 | 7,220 | 492,160 |
| Gut | K11_CD_STRICT2 | 2,489 | 497,622 |
| Gut | K11_COELIAC | 5,130 | 478,189 |
| Skin | L12_ATOPIC | 31,245 | 432,874 |
| Skin | L12_PSORIASIS | 12,760 | 482,181 |
| Skin | L12_PSORI_VULG | 7,912 | 482,181 |
| Skin | L12_URTICARIA | 13,990 | 482,901 |
| Skin | L12_ACNE | 4,617 | 476,404 |
| Skin | L12_ROSACEANAS | 3,232 | 476,404 |
| Brain | F5_DEPRESSIO | 59,333 | 434,831 |
| Brain | KRA_PSY_ANXIETY_EXMORE | 56,552 | 362,304 |
| Brain | G6_MIGRAINE | 26,894 | 374,605 |
| Metabolic-liver | NAFLD | 3,504 | 496,844 |
| Metabolic-liver | CIRRHOSIS_BROAD | 5,545 | 494,803 |
| Metabolic-liver | T2D | 82,878 | 403,489 |
| Metabolic-liver | E4_OBESITY | 31,499 | 468,693 |

Files go to `data/raw/finngen/<ENDPOINT>.csv.gz`. Coordinates are hg38; only
rsID is used for matching, so the build mismatch with the exposures does not
matter.

## 3. eQTL regions for colocalisation

Tissues: liver, transverse colon, sun-exposed skin (GTEx v8) and DLPFC
(eQTL Catalogue). Query identifiers in eQTL Catalogue:

| Tissue | QTD |
|---|---|
| Liver | QTD000266 |
| Colon transverse | QTD000231 |
| Skin sun exposed | QTD000316 |
| Brain DLPFC | QTD000176 |

Each region file is one gene, ±500 kb around the gene body, with columns
`snp`, `beta`, `se`, `pval`, `maf`, `n`. Naming convention:

```
data/raw/regions/<exposure>_<endpoint>_<gene>.tsv
```

`05_coloc.R` globs on that pattern. A note on what did not work, in case anyone
tries the same routes: the eQTL Catalogue REST v2 endpoints returned 410 for
bulk region queries during this work, eQTLGen returned 503, and the GTEx
portal does not provide genome-wide cis-eQTL summary statistics as a single
download. Region files were therefore assembled tissue by tissue.

## 4. External reference panels

LD clumping uses the 1000 Genomes phase 3 European panel (n = 633) bundled with
`TwoSampleMR`. If you use the high-coverage 2020 release instead, the VCFs are
indexed at:

```
https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/
  working/20201028_3202_phased/CCDG_14151_B01_GRM_WGS_2020-08-05_chr<CHR>.filtered.shapeit2-duohmm-phased.vcf.gz
```

Only chromosomes 9 and 19 were needed (ABO and chr19q13 regions).

## 5. Taxon to GWAS Catalog accession map

The reverse MR reads MiBioGen harmonised files whose names carry a GCST
accession, and the accession cannot be recovered from the file name. Supply the
linking table as:

```
data/raw/taxon_gcst_map.csv      # columns: taxon,GCST
```

One row per taxon used in the reverse analysis (the 25 nominal exposures). The
mapping was taken from the GWAS Catalog study records for the MiBioGen 2021
release; `02_results/nominal_taxa_gcst_exact.csv` holds the same table for the
25 pairs as analysed here.