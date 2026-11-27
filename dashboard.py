"""Interactive dashboard for the Loblaw Bio cell-count analysis (Parts 2-4).

Usage: streamlit run dashboard.py
Reads from the SQLite database created by load_data.py; builds it first if missing
(so the app also works when deployed without running the pipeline).
"""

import sqlite3

import pandas as pd
import plotly.express as px
import streamlit as st

import analysis
import load_data
from load_data import DB_PATH, POPULATIONS

st.set_page_config(page_title="Loblaw Bio: Immune Cell Analysis", layout="wide")


# ---------------------------------------------------------------------------
# Data loading (cached: each query runs once per session)
# ---------------------------------------------------------------------------

def ensure_database():
    if not DB_PATH.exists():
        with st.spinner("Database not found, building it from cell-count.csv..."):
            load_data.main()


def connect():
    return sqlite3.connect(DB_PATH)


@st.cache_data
def frequency_table():
    with connect() as conn:
        return analysis.get_frequency_table(conn)


@st.cache_data
def part3_data():
    with connect() as conn:
        samples = analysis.get_part3_samples(conn)
    subjects = analysis.per_subject_means(samples)
    return samples, subjects


@st.cache_data
def part3_stats():
    samples, subjects = part3_data()
    return (
        analysis.compare_responders(subjects),
        analysis.compare_responders(samples, group_cols=["time"]),
    )


@st.cache_data
def part4_data():
    with connect() as conn:
        return (
            analysis.get_baseline_samples(conn),
            analysis.get_baseline_counts(conn),
            analysis.get_melanoma_male_responder_b_cell_avg(conn),
        )


@st.cache_data
def overview_counts():
    with connect() as conn:
        return {
            table: conn.execute(f"SELECT COUNT(*) FROM {table}").fetchone()[0]
            for table in ("subjects", "samples", "cell_counts")
        }


STATS_COLUMNS = {
    "population": st.column_config.TextColumn("Population"),
    "n_responders": st.column_config.NumberColumn("n (resp.)"),
    "n_non_responders": st.column_config.NumberColumn("n (non-resp.)"),
    "median_responders": st.column_config.NumberColumn("Median % (resp.)", format="%.2f"),
    "median_non_responders": st.column_config.NumberColumn("Median % (non-resp.)", format="%.2f"),
    "median_difference": st.column_config.NumberColumn("Median diff.", format="%+.2f"),
    "rank_biserial": st.column_config.NumberColumn("Rank-biserial r", format="%+.3f"),
    "p_value": st.column_config.NumberColumn("p", format="%.4f"),
    "p_adjusted": st.column_config.NumberColumn("p (BH-adjusted)", format="%.4f"),
    "significant": st.column_config.CheckboxColumn("Significant"),
}


def describe_results(stats_df):
    """Plain-English summary of a stats table."""
    sig = stats_df.loc[stats_df["significant"], "population"].tolist()
    nominal = stats_df.loc[(stats_df["p_value"] < analysis.ALPHA) & ~stats_df["significant"]]
    if sig:
        text = f"**Significant after BH correction:** {', '.join(sig)}."
    else:
        text = "**No population differs significantly after correcting for 5 tests** (BH-adjusted p < 0.05)."
    for _, row in nominal.iterrows():
        direction = "higher" if row["rank_biserial"] > 0 else "lower"
        text += (
            f"\n\n**{row['population']}** is nominally significant (p = {row['p_value']:.3f}, "
            f"responders {direction}) but does not survive correction "
            f"(adjusted p = {row['p_adjusted']:.3f}). The effect is small "
            f"(rank-biserial r = {row['rank_biserial']:+.2f}), so the groups overlap heavily and it "
            "is not a reliable predictor of response on its own."
        )
    return text


# ---------------------------------------------------------------------------
# Tabs
# ---------------------------------------------------------------------------

def overview_tab():
    counts = overview_counts()
    main_stats, _ = part3_stats()
    _, _, (avg_b, _) = part4_data()

    st.markdown(
        "Immune cell counts from Bob Loblaw's clinical trial: five populations "
        f"({', '.join(POPULATIONS)}) measured in blood samples at days 0, 7 and 14."
    )
    c1, c2, c3, c4 = st.columns(4)
    c1.metric("Subjects", f"{counts['subjects']:,}")
    c2.metric("Samples", f"{counts['samples']:,}")
    c3.metric("Significant populations (Part 3)", int(main_stats["significant"].sum()))
    c4.metric("Avg B cells, melanoma male responders, day 0", f"{avg_b:.2f}")

    st.markdown(
        """
| Tab | Question |
|---|---|
| **Part 2: Frequencies** | What share of each sample is each cell population? |
| **Part 3: Responders vs non-responders** | Do cell frequencies differ between melanoma patients who respond to miraclib and those who don't? |
| **Part 4: Baseline subset** | What does the day-0 melanoma/miraclib/PBMC cohort look like? |
"""
    )


def part2_tab():
    freq = frequency_table()

    st.subheader("Average relative frequency by population (all samples)")
    means = freq.groupby("population", sort=False)["percentage"].mean().reset_index()
    fig = px.bar(means, x="population", y="percentage",
                 labels={"percentage": "Mean relative frequency (%)", "population": ""})
    fig.update_layout(height=300)
    st.plotly_chart(fig, width="stretch")

    st.subheader("Frequency table")
    c1, c2 = st.columns([2, 1])
    sample_query = c1.text_input("Filter by sample ID (contains)", placeholder="e.g. sample00012")
    pops = c2.multiselect("Populations", POPULATIONS, default=POPULATIONS)

    view = freq[freq["population"].isin(pops)]
    if sample_query:
        view = view[view["sample"].str.contains(sample_query.strip(), case=False, regex=False)]

    st.caption(f"{len(view):,} of {len(freq):,} rows")
    st.dataframe(
        view,
        hide_index=True,
        width="stretch",
        column_config={"percentage": st.column_config.NumberColumn("percentage", format="%.2f")},
    )
    st.download_button("Download CSV", view.to_csv(index=False), "frequency_table.csv", "text/csv")


def part3_tab():
    samples, subjects = part3_data()
    main_stats, by_time = part3_stats()

    st.markdown(
        "Melanoma patients treated with **miraclib**, **PBMC** samples only: "
        f"**{subjects.loc[subjects.response == 'yes', 'subject'].nunique()} responders** vs "
        f"**{subjects.loc[subjects.response == 'no', 'subject'].nunique()} non-responders**."
    )

    view = st.radio(
        "View",
        ["Per-subject average (main analysis)", "Day 0", "Day 7", "Day 14"],
        horizontal=True,
    )
    if view.startswith("Per-subject"):
        plot_df, stats_df = subjects, main_stats
    else:
        day = int(view.split()[-1])
        plot_df = samples[samples["time"] == day]
        stats_df = by_time[by_time["time"] == day].drop(columns="time")

    fig = analysis.make_boxplot(plot_df)
    if not view.startswith("Per-subject"):
        fig.update_layout(title=f"Melanoma, miraclib, PBMC: relative frequency at {view.lower()}")
    st.plotly_chart(fig, width="stretch")

    st.subheader("Statistical comparison")
    st.markdown(describe_results(stats_df))
    st.dataframe(stats_df.drop(columns="u_statistic"), hide_index=True,
                 width="stretch", column_config=STATS_COLUMNS)

    with st.expander("Methods"):
        st.markdown(
            """
- **Unit of analysis:** each subject contributes 3 PBMC samples (days 0, 7, 14). Treating all
  samples as independent would count each person three times and make p-values too small
  (pseudoreplication). The main analysis therefore averages each subject's samples, giving one
  independent value per subject. The day views test each timepoint separately.
- **Test:** two-sided Mann-Whitney U, which does not assume normally distributed frequencies.
- **Multiple testing:** 5 populations are tested, so p-values are adjusted with the
  Benjamini-Hochberg procedure; significance means adjusted p < 0.05.
- **Effect size:** rank-biserial correlation (−1 to 1). Positive values mean responders tend to
  have higher frequencies. Values near 0 mean the groups overlap heavily.
- **Robustness:** using all samples as independent points gives the same conclusion.
"""
        )


def part4_tab():
    baseline, counts, (avg_b, n_b) = part4_data()

    st.markdown(
        "Melanoma **PBMC** samples at **baseline (day 0)** from patients treated with **miraclib**: "
        f"**{len(baseline)} samples** from **{baseline['subject_id'].nunique()} subjects**."
    )

    st.subheader(f"Baseline samples ({len(baseline)})")
    st.dataframe(baseline, hide_index=True, width="stretch", height=300)

    st.subheader("Breakdown of baseline samples")
    titles = {
        "samples_per_project": "Samples per project",
        "subjects_by_response": "Subjects by response",
        "subjects_by_sex": "Subjects by sex",
    }
    labels = {"yes": "Responder", "no": "Non-responder", "M": "Male", "F": "Female"}
    cols = st.columns(3)
    for col, (key, title) in zip(cols, titles.items()):
        part = counts[counts["breakdown"] == key].assign(
            group=lambda d: d["group"].map(lambda g: labels.get(g, g))
        )
        fig = px.bar(part, x="group", y="n", text="n", title=title, labels={"group": "", "n": "Count"})
        fig.update_layout(height=320)
        col.plotly_chart(fig, width="stretch")
        col.dataframe(part[["group", "n"]], hide_index=True, width="stretch")

    st.caption("prj2 contains only whole-blood (WB) samples, so it has no PBMC samples in this subset.")

    st.subheader("Average B cells: melanoma male responders at day 0")
    st.metric("Average B-cell count", f"{avg_b:.2f}")
    st.caption(
        f"Raw b_cell counts across all sample types and treatments (n = {n_b} samples). "
        "Note: this uses a wider filter than the subset above."
    )


# ---------------------------------------------------------------------------
# App
# ---------------------------------------------------------------------------

def main():
    ensure_database()
    st.title("Loblaw Bio: Immune Cell Population Analysis")

    tabs = st.tabs([
        "Overview",
        "Part 2: Frequencies",
        "Part 3: Responders vs non-responders",
        "Part 4: Baseline subset",
    ])
    with tabs[0]:
        overview_tab()
    with tabs[1]:
        part2_tab()
    with tabs[2]:
        part3_tab()
    with tabs[3]:
        part4_tab()


main()
