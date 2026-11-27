# Loblaw Bio: Immune Cell Population Analysis

Analysis of immune cell counts from a clinical trial of the drug candidate **miraclib**: a SQLite database, a reproducible analysis pipeline (Parts 1–4), and an interactive Streamlit dashboard.

**Dashboard:** <https://immune-cell-analysis-jzewn4dudrtxunnev3ccw8.streamlit.app/>

---

## Quick start

Tested with Python 3.11. In GitHub Codespaces (or any machine with Python 3 and `make`):

```bash
make setup       # create .venv and install dependencies from requirements.txt
make pipeline    # build cell_counts.db, then write Part 2–4 results to outputs/
make dashboard   # start the dashboard on port 8501
```

- **In Codespaces:** after `make dashboard`, click **Open in Browser** on the pop-up, or open the **Ports** tab and click the globe icon next to port 8501.
- **Locally:** open <http://localhost:8501>.
- `make clean` deletes the database and `outputs/` for a fresh run.
- `make pipeline` and `make dashboard` run `make setup` first if it hasn't been run.

---

## Results at a glance

The numbers below are copied from a pipeline run. The pipeline output and the dashboard are the source of truth.

### Part 2: Relative frequencies

`outputs/frequency_table.csv`: 52,500 rows (10,500 samples × 5 populations) with columns `sample, total_count, population, count, percentage`. Each sample's percentages are checked to sum to 100.

### Part 3: Responders vs non-responders (melanoma, miraclib, PBMC)

331 responders vs 325 non-responders, one value per subject (mean of their day 0, 7 and 14 samples).

| Population | Median % (responders) | Median % (non-responders) | Rank-biserial r | p | BH-adjusted p |
|---|---|---|---|---|---|
| b_cell | 9.67 | 9.84 | −0.04 | 0.346 | 0.432 |
| cd8_t_cell | 24.90 | 25.01 | −0.02 | 0.622 | 0.622 |
| **cd4_t_cell** | **30.21** | **29.82** | **+0.11** | **0.012** | **0.062** |
| nk_cell | 14.74 | 14.96 | −0.07 | 0.127 | 0.317 |
| monocyte | 19.79 | 20.28 | −0.05 | 0.265 | 0.432 |

**Conclusion:** no population differs significantly after correcting for 5 tests. **CD4 T cells** are the only candidate: responders have slightly higher frequencies (p = 0.012), but this does not survive correction (adjusted p = 0.062). The effect is small (r = +0.11), meaning the two groups overlap heavily. CD4 T cell frequency is worth following up in more data, but it is not a reliable predictor of response on its own.

By timepoint, there is no difference at baseline (all adjusted p = 0.89). The small gaps appear only on days 7 and 14, which fits a mild treatment effect rather than a pre-treatment marker.

Boxplots: `outputs/part3_boxplots.html` and the dashboard's Part 3 tab.

### Part 4: Baseline subset (melanoma, miraclib, PBMC, day 0)

656 samples from 656 subjects.

| Breakdown | Group | n |
|---|---|---|
| Samples per project | prj1 | 384 |
| | prj3 | 272 |
| Subjects by response | Responders | 331 |
| | Non-responders | 325 |
| Subjects by sex | Male | 344 |
| | Female | 312 |

prj2 does not appear because all of its samples are whole blood (WB), not PBMC.

**Average B-cell count for melanoma male responders at day 0** (all sample types and treatments, 485 samples): **10206.15**

---

## Database schema

`load_data.py` builds `cell_counts.db` with three tables:

```
subjects                      samples                          cell_counts
--------                      -------                          -----------
subject_id  PK  <──────────── subject_id  FK                   sample_id   PK, FK ──┐
project                       sample_id   PK  <──────────────────────────────────────┘
condition                     sample_type                      population  PK
age                           time_from_treatment_start        count
sex
treatment
response      (NULL for healthy subjects)
```

**Why this design**

- **Subject details are stored once.** In the CSV, project, condition, age, sex, treatment and response repeat on every sample row. Each subject has 3 samples and these values never change between them, so they live in `subjects`. The loader checks this and stops with an error if a subject's details ever disagree.
- **Cell counts are in long format** (one row per sample per population) instead of one column per population:
  - Part 2's output already has this shape, so totals and percentages are a single `GROUP BY` / window function.
  - A new cell population is just new rows. No schema change is needed.
  - Analyses filter by population with `WHERE population = ...` instead of picking columns.
- **Foreign keys and indexes** keep the links valid and keep the common filters fast (subject lookups, condition/treatment, population).

**Scaling up**

With hundreds of projects and thousands of samples, the design holds: new projects, subjects, samples and cell populations are all new rows, not new columns or tables. Changes that would make sense at that scale:

- A `projects` table (and possibly `treatments` / `conditions`) once they carry their own details, such as sponsor, dates or protocol. Today they are short labels with nothing else attached, so a separate table would only add joins.
- A `populations` table listing valid cell types (with lineage or marker details), referenced by `cell_counts`.
- Moving to PostgreSQL if several users or services write to the database at once. The SQL used here is standard and would carry over.

---

## Part 3 methods

- **One data point per subject.** Each subject has 3 PBMC samples (days 0, 7, 14). Treating all 1,968 samples as independent would count each person three times and make p-values look stronger than they are (pseudoreplication). The main analysis averages each subject's samples. The dashboard also shows each day separately.
- **Mann-Whitney U test (two-sided).** Relative frequencies are bounded and can be skewed, and this test does not assume a normal distribution.
- **Multiple-testing correction.** Five populations are tested, so p-values are adjusted with the Benjamini-Hochberg procedure. Significant means adjusted p < 0.05.
- **Effect size.** Rank-biserial correlation, from −1 to 1. Positive values mean responders tend to have higher frequencies, and values near 0 mean the groups overlap heavily. With about 330 subjects per group, effect size matters as much as the p-value for judging whether a population could predict response.
- **Robustness check.** Treating all samples as independent gives the same conclusion: CD4 p = 0.013, adjusted p = 0.067, nothing significant.

---

## Code structure

| File | Purpose |
|---|---|
| `load_data.py` | Part 1: creates the schema and loads `cell-count.csv` into `cell_counts.db`. Rebuilds the database from scratch on each run. |
| `analysis.py` | Parts 2–4: one function per question, each returning a DataFrame or plotly figure. Run directly, it writes everything to `outputs/`. |
| `dashboard.py` | Streamlit app with Overview, Part 2, Part 3 and Part 4 tabs. Calls the same `analysis.py` functions, so the dashboard and the pipeline outputs always match. Builds the database itself if it is missing. |
| `Makefile` | `setup`, `pipeline`, `dashboard` and `clean` targets. |
| `requirements.txt` | pandas, scipy, plotly, streamlit. |

### Outputs (`outputs/`, created by `make pipeline`)

| File | Contents |
|---|---|
| `frequency_table.csv` | Part 2 table |
| `part3_stats.csv` | Part 3 main results (per-subject means) |
| `part3_stats_by_timepoint.csv` | Part 3 results for days 0, 7 and 14 separately |
| `part3_boxplots.html` | Interactive boxplots (open in a browser) |
| `part4_baseline_samples.csv` | The 656 baseline samples |
| `part4_counts.csv` | Part 4 breakdowns by project, response and sex |
| `part4_answer.txt` | Average B-cell count answer |

---

## Data notes and assumptions

- **Healthy subjects** (474) have treatment `none` and no response. Response is stored as `NULL` and they are excluded from responder comparisons.
- **prj2 contains only whole-blood (WB) samples**, so it is absent from all PBMC-only analyses.
- **The B-cell question uses a wider filter** than the rest of Part 4: all sample types and all treatments, and raw counts rather than percentages, as the question specifies.
- **Every subject has exactly one sample per timepoint**, so in Part 4, counting samples and counting subjects give the same numbers. The queries still count the right thing (samples per project, distinct subjects for response and sex).
