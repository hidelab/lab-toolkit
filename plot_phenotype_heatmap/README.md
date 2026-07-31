# Phenotype Heatmap Tool

Standalone R tool that draws a multi-panel clinical / phenotype annotation heatmap
(participants as columns, traits as rows). Missing or cohort-inapplicable values
can be shown with diagonal hatching so they are distinct from real zeros.

This tool is independent of `bulk_rna_pipeline`.

## Layout

```
plot_phenotype_heatmap/
├── README.md
├── config/
│   ├── config-heart.yml           # public heart-disease test example
│   ├── config-breast-cancer.yml   # public breast-cancer test example
│   ├── config.yml                 # split RADCO / BUADRC example (private CSV)
│   └── config-combined.yml        # combined RADCO / BUADRC comparison
├── input/
│   ├── heart.csv                  # public
│   ├── breast-cancer.csv          # public
│   └── RADCOBUADRC_*.csv          # internal; gitignored
├── scripts/
│   └── plot_phenotype_heatmap.R
└── output/
    ├── heart_heatmap.png
    ├── breast_cancer_heatmap.png
    └── RADCO_BUADRC_*.png         # internal RADCO / BU outputs; gitignored
```

## Requirements

```r
install.packages(c("yaml", "ggplot2"))
# optional, nicer multi-panel layout:
install.packages(c("patchwork"))   # or cowplot
```

## Quick start

From this tool directory:

```bash
cd /path/to/lab-toolkit/plot_phenotype_heatmap

# Public test datasets (included in the repo)
Rscript scripts/plot_phenotype_heatmap.R --config config/config-heart.yml
Rscript scripts/plot_phenotype_heatmap.R --config config/config-breast-cancer.yml
```

Overrides:

```bash
# Both legend styles
Rscript scripts/plot_phenotype_heatmap.R --config config/config-heart.yml --legend-style both

# Plain white missing cells instead of hatching
Rscript scripts/plot_phenotype_heatmap.R --config config/config-heart.yml --missing-style white

# Custom paths / size
Rscript scripts/plot_phenotype_heatmap.R \
  --config config/config-heart.yml \
  --output output/my_heatmap.png \
  --legend-style continuous \
  --width 14 --height 6.5 --dpi 300
```

## Bundled / example datasets

| File | Config | Public? | Description |
|------|--------|---------|-------------|
| `input/heart.csv` | `config/config-heart.yml` | Yes | UCI Heart Disease (Cleveland-style, 303 samples) |
| `input/breast-cancer.csv` | `config/config-breast-cancer.yml` | Yes | Wisconsin Breast Cancer (569 samples) |
| `input/RADCOBUADRC_phenotype_processed.csv` | `config/config.yml`, `config/config-combined.yml` | **No** | Internal lab phenotype table (gitignored) |

The RADCO / BUADRC CSV and any heatmaps generated from it are **internal / not for public release**. They are listed in the repo `.gitignore` and should not be committed. `config/config.yml` draws separate cohort panels with cohort-specific trait rows; `config/config-combined.yml` draws both cohorts in one panel for comparison.

Run the private comparisons locally with:

```bash
# Separate panels with different trait rows/order
Rscript scripts/plot_phenotype_heatmap.R --config config/config.yml

# Both cohorts in one panel
Rscript scripts/plot_phenotype_heatmap.R --config config/config-combined.yml
```

### Heart disease (`config-heart.yml`)

**Source:** UCI Machine Learning Repository — [Heart Disease](https://archive.ics.uci.edu/dataset/45/heart+disease) (Cleveland subset; 14 commonly used attributes). The copy in this repo is a headered CSV mirror of that classic processed table (303 subjects).

Used as a **single-panel** demo with 6 traits:

- Heart disease (`target`), Age, Sex, Chest pain type (`cp`), Cholesterol, Max heart rate (`thalach`)

No sample-ID column is present, so IDs are auto-generated as `sample_001`, …
Omit `filter_value` on the panel so every row is plotted together.

### Breast cancer (`config-breast-cancer.yml`)

**Source:** Wisconsin Diagnostic Breast Cancer (WDBC), originally from the UCI ML Repository and distributed with [scikit-learn](https://scikit-learn.org/stable/modules/generated/sklearn.datasets.load_breast_cancer.html) as `load_breast_cancer()`. The CSV here was built from that dataset with descriptive feature names and a `diagnosis` column (`malignant` / `benign`).

Used as a **two-panel** demo split by `diagnosis`:

- Panels: Malignant / Benign
- Traits: Mean radius, Mean texture, Mean perimeter, Mean area, Mean smoothness, Mean concavity

Sample IDs are also auto-generated.

## Input CSV

| Column role | Config key | Required? | Notes |
|-------------|------------|-----------|-------|
| Sample ID | `input.sample_id_column` | No | If omitted, IDs are generated from row number (`sample_001`, …) |
| Panel grouping | `input.group_column` | Only for filtered panels | Needed when a panel sets `filter_value` |
| Trait columns | listed under `traits` | Yes | Any CSV columns you want as heatmap rows |

## Config overview

Public demos use `config/config-heart.yml` and `config/config-breast-cancer.yml`.
`config/config.yml` is a local multi-panel example for the private RADCO / BUADRC
table. Point `--config` at any YAML, or copy one and edit it.

### Panels

Each panel can filter samples by `group_column == filter_value`, sort samples,
and select/order its own trait rows:

```yaml
panels:
  - title: "RADCO"
    filter_value: "RADCO"
    sort_by: [RADCO_Endophenotype, RADCO_Cognition_Classification, subjid]
    trait_labels: ["Res status", "Cogsup. status", "HVLT", "Braak", "Thal", "Sex", "ApoE"]
  - title: "BU"
    filter_value: "BUADRC"
    sort_by: [AD_status, CDR, subjid]
    trait_labels: ["AD status", "CDR", "Braak", "Thal", "Sex", "ApoE"]
```

For a single panel over the full table, omit `filter_value` (see `config-heart.yml`):

```yaml
panels:
  - title: "Heart disease cohort"
    sort_by: [target, sex, age]
```

If `trait_labels` is omitted, that panel uses all globally defined `traits`.
This allows either aligned rows across panels or cohort-specific rows that
avoid variables which do not apply to a cohort.

### Traits

```yaml
traits:
  - label: "Sex"          # row name on the plot
    column: "Sex"         # CSV column
    type: categorical
  - label: "Braak"
    column: "Braak"
    type: continuous
    limits: [0, 6]        # low / high for gradient
```

Add, remove, or reorder traits freely. Keep `label` names in sync with the
`colors` section below.

### Derived AD status (optional)

For the BUADRC AD vs Control example, `derived_columns.ad_status` creates an
`AD_status` column from CDR / neuritic plaques / Braak. Disable with
`enabled: false` if your CSV already has the label you want. The public test
configs do not use this section.

### Relabeling and excluding values

Optional transformations run after derived columns. Use `recode` for wording
changes and `exclude_rows` to remove unwanted groups:

```yaml
transformations:
  recode:
    - column: "AD_status"
      values:
        non_AD: "Control"
  exclude_rows:
    - column: "RADCO_Endophenotype"
      values: ["maybe_impaired"]
      # Optional: apply the exclusion only within selected rows
      where:
        column: "cohort"
        values: ["RADCO"]
```

To retain subjects but treat a placeholder category as missing, recode it to
an empty string (see `config-combined.yml`):

```yaml
values:
  maybe_impaired: ""
```

### Plot options

```yaml
plot:
  legend_style: continuous   # discrete | continuous | both
  missing_style: hatch       # hatch | white
  show_sample_ids: true      # false hides IDs/ticks for a final figure
```

`legend_style`, `missing_style`, and the figure size/DPI can also be passed as
CLI flags, which override the config. `show_sample_ids` is set in the config only.

## Changing colors

All colors live under `colors:` in the config YAML.

### Categorical traits

Map each level to a hex color:

```yaml
colors:
  categorical:
    Sex:
      Female: "#7B68EE"
      Male: "#E67E22"
    "AD status":
      AD: "#E41A1C"
      Control: "#377EB8"
```

Tips:

- Level names must match the CSV values exactly (`Female`, not `female`).
- Trait keys under `colors.categorical` must match the trait `label`s.
- Unknown levels fall back to `colors.unknown` (default grey).

### Continuous traits

Provide 2+ hex colors for a low → high gradient:

```yaml
colors:
  continuous:
    Braak: ["#F0F0F0", "#969696", "#252525"]
    HVLT: ["#FFF7BC", "#FEC44F", "#D95F0E"]
```

The plot uses the trait `limits` together with this gradient. In continuous
legend mode, these traits get a scale bar instead of discrete swatches.

### Missing / hatch colors

```yaml
colors:
  unknown: "#9E9E9E"   # unexpected categorical levels
  hatch: "#9E9E9E"     # diagonal hatch stroke
  missing: "#FFFFFF"   # tile background for NA
```

Useful palette sites: [ColorBrewer](https://colorbrewer2.org/),
[Coolors](https://coolors.co/), or any hex color picker.

## Legend styles

| Style | Description |
|-------|-------------|
| `discrete` | Side legend listing every observed value |
| `continuous` | Compact bottom legend; numeric traits as gradient bars |
| `both` | Writes `*_discrete.png` and `*_continuous.png` |

## Adapting to a new dataset

1. Put your phenotype CSV in `input/`.
2. Point `input.phenotype_csv` at it. Set `sample_id_column` if you have IDs; otherwise leave it out and IDs are generated.
3. For multi-panel plots, set `group_column` and give each panel a `filter_value`. For one panel over all rows, omit `filter_value`.
4. Edit `traits` to the rows you want.
5. Update `colors.categorical` / `colors.continuous` for those labels.
6. Run with `--config` pointing at your YAML (or copy an example config to start).
