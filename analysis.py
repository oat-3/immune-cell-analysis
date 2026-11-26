"""Analysis queries against the database built by load_data.py.

Each function takes an open sqlite3 connection (or a DataFrame derived from one)
and returns a pandas DataFrame or plotly figure, so the pipeline and the
dashboard share the same calculations.

Usage: python analysis.py  (writes results to outputs/)
"""

import sqlite3

import numpy as np
import pandas as pd
import plotly.express as px
from scipy import stats

from load_data import DB_PATH, POPULATIONS, ROOT

OUTPUT_DIR = ROOT / "outputs"
ALPHA = 0.05


# ---------------------------------------------------------------------------
# Part 2: relative frequency of each population per sample
# ---------------------------------------------------------------------------

FREQUENCY_SQL = """
SELECT
    sample_id                                                AS sample,
    SUM(count) OVER (PARTITION BY sample_id)                 AS total_count,
    population,
    count,
    100.0 * count / SUM(count) OVER (PARTITION BY sample_id) AS percentage
FROM cell_counts
"""


def _order_populations(df, sort_cols):
    """Sort with populations in the same order as the source CSV."""
    df["population"] = pd.Categorical(df["population"], categories=POPULATIONS, ordered=True)
    df = df.sort_values(sort_cols, ignore_index=True)
    df["population"] = df["population"].astype(str)
    return df


def get_frequency_table(conn):
    """One row per (sample, population) with total_count, count and percentage."""
    df = pd.read_sql_query(FREQUENCY_SQL, conn)
    return _order_populations(df, ["sample", "population"])


def check_frequency_table(df):
    """Sanity check: each sample's percentages must sum to 100."""
    sums = df.groupby("sample")["percentage"].sum()
    bad = sums[(sums - 100).abs() > 1e-6]
    if not bad.empty:
        raise AssertionError(f"Percentages do not sum to 100 for {len(bad)} samples")


# ---------------------------------------------------------------------------
# Part 3: responders vs non-responders (melanoma, miraclib, PBMC)
# ---------------------------------------------------------------------------

PART3_SQL = f"""
WITH freq AS ({FREQUENCY_SQL})
SELECT
    su.subject_id                  AS subject,
    freq.sample,
    sa.time_from_treatment_start   AS time,
    su.response,
    freq.population,
    freq.percentage
FROM freq
JOIN samples  sa ON sa.sample_id  = freq.sample
JOIN subjects su ON su.subject_id = sa.subject_id
WHERE su.condition   = 'melanoma'
  AND su.treatment   = 'miraclib'
  AND sa.sample_type = 'PBMC'
  AND su.response IN ('yes', 'no')
"""


def get_part3_samples(conn):
    """Sample-level relative frequencies for the Part 3 cohort."""
    df = pd.read_sql_query(PART3_SQL, conn)
    return _order_populations(df, ["subject", "time", "population"])


def per_subject_means(samples_df):
    """Average each subject's samples so every subject is one independent data point."""
    return (
        samples_df.groupby(["subject", "response", "population"], as_index=False, observed=True)
        .agg(percentage=("percentage", "mean"), n_samples=("sample", "count"))
        .pipe(_order_populations, ["population", "subject"])
    )


def compare_responders(df, group_cols=()):
    """Mann-Whitney U per population (and per group_cols), with BH correction.

    Rank-biserial r > 0 means responders tend to have higher frequencies.
    BH correction is applied within each group_cols combination (5 tests each).
    """
    group_cols = list(group_cols)
    rows = []
    for keys, sub in df.groupby(group_cols + ["population"], observed=True, sort=False):
        keys = keys if isinstance(keys, tuple) else (keys,)
        resp = sub.loc[sub["response"] == "yes", "percentage"]
        non = sub.loc[sub["response"] == "no", "percentage"]
        u, p = stats.mannwhitneyu(resp, non, alternative="two-sided")
        rows.append({
            **dict(zip(group_cols + ["population"], keys)),
            "n_responders": len(resp),
            "n_non_responders": len(non),
            "median_responders": resp.median(),
            "median_non_responders": non.median(),
            "median_difference": resp.median() - non.median(),
            "u_statistic": u,
            "rank_biserial": 2 * u / (len(resp) * len(non)) - 1,
            "p_value": p,
        })

    result = pd.DataFrame(rows)
    if group_cols:
        result["p_adjusted"] = result.groupby(group_cols)["p_value"].transform(
            lambda p: stats.false_discovery_control(p, method="bh")
        )
    else:
        result["p_adjusted"] = stats.false_discovery_control(result["p_value"], method="bh")
    result["significant"] = result["p_adjusted"] < ALPHA
    return _order_populations(result, group_cols + ["population"])


def make_boxplot(subject_df):
    """Boxplot of per-subject relative frequencies, one panel per population."""
    plot_df = subject_df.assign(
        response=subject_df["response"].map({"yes": "Responder", "no": "Non-responder"})
    )
    fig = px.box(
        plot_df,
        x="response",
        y="percentage",
        color="response",
        facet_col="population",
        facet_col_wrap=5,
        category_orders={"population": POPULATIONS, "response": ["Responder", "Non-responder"]},
        points="outliers",
        labels={"percentage": "Relative frequency (%)", "response": ""},
        title="Melanoma, miraclib, PBMC: per-subject mean relative frequency",
    )
    fig.for_each_annotation(lambda a: a.update(text=a.text.split("=")[-1]))
    fig.update_yaxes(matches=None, showticklabels=True)
    fig.update_layout(showlegend=False, height=450)
    return fig


# ---------------------------------------------------------------------------
# Part 4: baseline subset (melanoma, miraclib, PBMC, day 0)
# ---------------------------------------------------------------------------

BASELINE_CTE = """
WITH baseline AS (
    SELECT
        sa.sample_id,
        su.subject_id,
        su.project,
        su.response,
        su.sex
    FROM samples sa
    JOIN subjects su ON su.subject_id = sa.subject_id
    WHERE su.condition                 = 'melanoma'
      AND su.treatment                 = 'miraclib'
      AND sa.sample_type               = 'PBMC'
      AND sa.time_from_treatment_start = 0
)
"""

BASELINE_COUNTS_SQL = BASELINE_CTE + """
SELECT 'samples_per_project' AS breakdown, project  AS "group", COUNT(*)                   AS n
FROM baseline GROUP BY project
UNION ALL
SELECT 'subjects_by_response',             response,           COUNT(DISTINCT subject_id)
FROM baseline GROUP BY response
UNION ALL
SELECT 'subjects_by_sex',                  sex,                COUNT(DISTINCT subject_id)
FROM baseline GROUP BY sex
ORDER BY breakdown, "group"
"""

# Wider filter: all sample types and all treatments, raw counts (not percentages).
MELANOMA_MALE_RESPONDER_B_CELL_SQL = """
SELECT AVG(cc.count) AS avg_b_cell, COUNT(*) AS n_samples
FROM cell_counts cc
JOIN samples  sa ON sa.sample_id  = cc.sample_id
JOIN subjects su ON su.subject_id = sa.subject_id
WHERE cc.population                = 'b_cell'
  AND su.condition                 = 'melanoma'
  AND su.sex                       = 'M'
  AND su.response                  = 'yes'
  AND sa.time_from_treatment_start = 0
"""


def get_baseline_samples(conn):
    """All melanoma PBMC samples at day 0 from miraclib-treated subjects."""
    return pd.read_sql_query(BASELINE_CTE + "SELECT * FROM baseline ORDER BY sample_id", conn)


def get_baseline_counts(conn):
    """Samples per project, subjects per response and subjects per sex for the baseline subset."""
    return pd.read_sql_query(BASELINE_COUNTS_SQL, conn)


def get_melanoma_male_responder_b_cell_avg(conn):
    """Average raw B-cell count for melanoma male responders at day 0 (all sample types/treatments)."""
    avg, n = conn.execute(MELANOMA_MALE_RESPONDER_B_CELL_SQL).fetchone()
    return round(avg, 2), n


# ---------------------------------------------------------------------------
# Pipeline entry point
# ---------------------------------------------------------------------------

def main():
    if not DB_PATH.exists():
        raise SystemExit(f"{DB_PATH.name} not found - run `python load_data.py` first")

    OUTPUT_DIR.mkdir(exist_ok=True)
    conn = sqlite3.connect(DB_PATH)
    try:
        # Part 2
        freq = get_frequency_table(conn)
        check_frequency_table(freq)
        out = OUTPUT_DIR / "frequency_table.csv"
        freq.to_csv(out, index=False, float_format="%.4f")
        print(f"Part 2: {len(freq)} rows -> {out.relative_to(ROOT)}")

        # Part 3
        samples = get_part3_samples(conn)
        subjects = per_subject_means(samples)
        if not (subjects["n_samples"] == 3).all():
            print("Warning: not every subject has 3 PBMC samples")

        main_stats = compare_responders(subjects)
        by_time = compare_responders(samples, group_cols=["time"])

        main_stats.to_csv(OUTPUT_DIR / "part3_stats.csv", index=False)
        by_time.to_csv(OUTPUT_DIR / "part3_stats_by_timepoint.csv", index=False)
        make_boxplot(subjects).write_html(OUTPUT_DIR / "part3_boxplots.html", include_plotlyjs="cdn")

        n_resp = subjects.loc[subjects["response"] == "yes", "subject"].nunique()
        n_non = subjects.loc[subjects["response"] == "no", "subject"].nunique()
        print(f"\nPart 3: {n_resp} responders vs {n_non} non-responders (per-subject means)")
        cols = ["population", "median_responders", "median_non_responders",
                "rank_biserial", "p_value", "p_adjusted", "significant"]
        print(main_stats[cols].to_string(index=False, float_format="%.4f"))
        sig = main_stats.loc[main_stats["significant"], "population"].tolist()
        print(f"Significant (BH-adjusted p < {ALPHA}): {', '.join(sig) if sig else 'none'}")

        print("\nPart 3 by timepoint (supporting view):")
        print(by_time[["time", "population", "rank_biserial", "p_adjusted", "significant"]]
              .to_string(index=False, float_format="%.4f"))

        # Part 4
        baseline = get_baseline_samples(conn)
        counts = get_baseline_counts(conn)
        avg_b, n_b = get_melanoma_male_responder_b_cell_avg(conn)

        baseline.to_csv(OUTPUT_DIR / "part4_baseline_samples.csv", index=False)
        counts.to_csv(OUTPUT_DIR / "part4_counts.csv", index=False)
        answer = (
            "Average B-cell count, melanoma male responders at time 0 "
            f"(all sample types and treatments, n={n_b} samples): {avg_b:.2f}\n"
        )
        (OUTPUT_DIR / "part4_answer.txt").write_text(answer)

        print(f"\nPart 4: {len(baseline)} baseline melanoma/miraclib/PBMC samples "
              f"from {baseline['subject_id'].nunique()} subjects")
        print(counts.to_string(index=False))
        print(f"\n{answer}", end="")
    finally:
        conn.close()


if __name__ == "__main__":
    main()
