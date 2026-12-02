# Metabolomics & Proteomics: Delta and Log Fold Change Calculation

R code to prepare metabolomics and proteomics data from a crossover study with
two treatments (**A** and **H**), each measured before (**pre**) and after
(**post**) the intervention.

For each omics layer, the script calculates:

| Comparison  | Delta (difference)          | LFC (natural log fold change)  |
|-------------|-----------------------------|--------------------------------|
| A effect    | `Apost - Apre`              | `log(Apost / Apre)`            |
| H effect    | `Hpost - Hpre`              | `log(Hpost / Hpre)`            |
| Pre         | `Hpre - Apre`               | `log(Hpre / Apre)`             |
| Post        | `Hpost - Apost`             | `log(Hpost / Apost)`           |
| H vs A      | `H_delta - A_delta`         | `H_lfc - A_lfc`                |

## Data availability

The input data are **not included** in this repository because they contain
participant-level data. To run the code with your own data, place the Excel
files in an `InData/` folder (see the format below).

## Expected input format

```
InData/
├── Data analysis.xlsx        # sheets: "Anthropometric", "proteins"
└── Data analysis_new.xlsx    # sheet:  "Metabolites"
```

In the `Metabolites` and `proteins` sheets:

- **First column:** sample ID
- **Other columns:** one column per analyte (metabolite or protein)
- **Rows:** 100 samples (25 participants × 4 occasions), in this order:
  1. rows 1–25: A-pre
  2. rows 26–50: A-post
  3. rows 51–75: H-pre
  4. rows 76–100: H-post

  Participants must be in the same order within each block.

Zero values are replaced with `0.01` before the log fold changes are calculated,
so that all values stay finite.

## Requirements

- R (≥ 4.1)
- R package: [`readxl`](https://cran.r-project.org/package=readxl)

```r
install.packages("readxl")
```

## Usage

Run the script from the project root:

```r
source("01_import_data.R")
```

or from the terminal:

```bash
Rscript 01_import_data.R
```

## Output

These files are written to `OutData/`:

| File                       | Contents                                         |
|----------------------------|--------------------------------------------------|
| `metabolites_trt_data.rda` | Metabolite data split into the 4 occasions       |
| `metabolites_delta.rda`    | Metabolite delta data                            |
| `metabolites_lfc.rda`      | Metabolite log fold changes                      |
| `proteins_trt_data.rda`    | Protein data split into the 4 occasions          |
| `proteins_delta.rda`       | Protein delta data                               |
| `proteins_lfc.rda`         | Protein log fold changes                         |

Object names follow the pattern `<omics>_<comparison>`, for example
`metabolites_A_delta` or `proteins_lfc_delta`.

## License

This code is released under the MIT License. See [LICENSE](LICENSE).
