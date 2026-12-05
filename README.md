# Paired PBMC expression after influenza vaccination

How do selected interferon-response transcripts change from pre-vaccination baseline to day 1 within each donor? This project examines a five-gene panel in longitudinal bulk peripheral blood mononuclear cell (PBMC) RNA-seq.

## Dataset

[GEO GSE45735](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE45735) contains five participants sampled before vaccination and daily through day 10. The processed supplementary tables contain gene-level reads per million (RPM) organized by donor and study day. The primary comparison is day 1 versus day 0. Days 2–10 provide descriptive context. [Original study](https://pubmed.ncbi.nlm.nih.gov/23900141/).

## Reproduce the workflow

Use Python 3.12. Download and, if necessary, unpack the processed supplementary tables from the GEO series page. Pass the five individual donor tables in a fixed order. The script accepts plain tab-separated or gzip-compressed tables with a gene column followed by labeled study days 0–10. Record the input filenames in order alongside any reported results. Output donor IDs reflect that order.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python analyze.py --donor-files data/donor1.tsv data/donor2.tsv data/donor3.tsv data/donor4.tsv data/donor5.tsv --out results
```

The example filenames are placeholders for the downloaded files. Run the same workflow with synthetic values to check the installation before obtaining the GEO data.

```bash
python analyze.py --demo --out demo-results
```

## Analysis and interpretation

- Compute `log2(RPM + 1)` and subtract the donor’s day-0 value for each gene.
- Export donor-level changes, a day-1 median and range, and a figure displaying all donor trajectories.
- Treat the five-gene panel as a targeted descriptive analysis. The cohort is small, and the workflow makes no gene-level significance claims. Bulk PBMC changes can reflect shifts in cell composition as well as changes in expression within cells.

The workflow has been tested with synthetic data. Results from the GEO tables are pending.

## Author

Hafiz Shahryar
