# Acetazolamide and topiramate reporting in IIH

Code for the manuscript comparing adverse-event reporting in FAERS for acetazolamide and topiramate used for idiopathic intracranial hypertension (IIH). The secondary comparison is acetazolamide for IIH versus glaucoma.

## Download the code

```sh
git clone https://github.com/ArvinZaker/acetazolamide_IIH_FAERS.git
cd acetazolamide_IIH_FAERS
```

The [ZIP download](https://github.com/ArvinZaker/acetazolamide_IIH_FAERS/archive/refs/heads/main.zip) holds the same files.

## Run

Requires R, `unzip`, and the R packages `data.table`, `openxlsx`, `forestploter`, `ComplexHeatmap`, `circlize`, `ggsci`, `logistf`, and `DescTools`. Install CRAN packages with `install.packages()` and ComplexHeatmap with `BiocManager::install("ComplexHeatmap")`.

From the repository root:

```sh
FAERS_ARCHIVE=/path/to/FDA_FAERS_files Rscript --vanilla run_analysis.R
```

## Download and store the FAERS inputs

Download the **ASCII ZIP** for every quarter from **2012 Q4 through 2026 Q2**, inclusive, from the [FDA quarterly data files page](https://www.fda.gov/drugs/fdas-adverse-event-reporting-system-faers/fda-adverse-event-reporting-system-faers-latest-quarterly-data-files) and its linked [quarterly extract browser](https://fis.fda.gov/extensions/FPD-QDE-FAERS/FPD-QDE-FAERS.html). Quarterly releases are not cumulative, so the final quarter alone is insufficient. Use the ASCII archives, not XML files or dashboard exports. Download the files as is in the same folder. It should look like this: 

```text
/path/to/FDA_FAERS_files/
├── faers_ascii_2012q4.zip
├── faers_ascii_2013q1.zip
├── ...
├── faers_ascii_2026q1.zip
└── faers_ascii_2026q2.zip
```

Set `FAERS_ARCHIVE` to the **folder containing the ZIPs**, not to an individual ZIP or the repository folder. Quote paths containing spaces. From the repository root, run:

```sh
FAERS_ARCHIVE="/path/to/FDA_FAERS_files" Rscript --vanilla run_analysis.R
```

The manuscript used the September 15, 2026 source snapshot.

## Rerun prepared data

The first two stages select the latest report versions and prepare linked study records. They can take substantial time and memory. After those stages have completed, rerun downstream analyses with:

```sh
Rscript --vanilla run_analysis.R --prepared
```

## Within-IIH and post hoc analyses

`code/13_extract_within_iih.R` and `code/14_within_iih_analyses.R` produce the within-IIH comparison. `code/15_post_hoc_analyses.R` covers single-drug and co-listed reports, off-label-only reports, the topiramate label composite and eye events. `code/16_publication_title_dedup.R` keeps one report per publication title. `code/17_canada_vigilance.R` runs when `CANADA_VIGILANCE_DIR` points to a Canada Vigilance extract (May 2026).

## Canada Vigilance input

Download the data extract from [Health Canada](https://www.canada.ca/en/health-canada/services/drugs-health-products/medeffect-canada/adverse-reaction-database/canada-vigilance-online-database-data-extract.html), unzip it, and run with both folders:

```sh
FAERS_ARCHIVE=/path/to/FDA_FAERS_files CANADA_VIGILANCE_DIR=/path/to/cvponline_extract Rscript --vanilla run_analysis.R
```

`code/18_supplementary_2016_inventory.R` produces the 2016 to 2026 sensitivity analysis and the observed drug-name inventory.

## Outputs

`results/` in this repository holds the aggregate results of the latest run. Report-level files are not included.


`results/analysis_results.xlsx` contains aggregate estimates and definitions. `results/tables/` contains the underlying aggregate tables, and `results/sessionInfo.txt` records software versions.
