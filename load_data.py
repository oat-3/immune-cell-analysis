"""Build the SQLite database from cell-count.csv.

Usage: python load_data.py
Creates cell_counts.db in the repository root (replacing any existing copy).
"""

import csv
import sqlite3
from pathlib import Path

ROOT = Path(__file__).resolve().parent
CSV_PATH = ROOT / "cell-count.csv"
DB_PATH = ROOT / "cell_counts.db"

POPULATIONS = ["b_cell", "cd8_t_cell", "cd4_t_cell", "nk_cell", "monocyte"]

SCHEMA = """
CREATE TABLE subjects (
    subject_id  TEXT PRIMARY KEY,
    project     TEXT NOT NULL,
    condition   TEXT NOT NULL,
    age         INTEGER,
    sex         TEXT,
    treatment   TEXT,
    response    TEXT            -- 'yes' / 'no' / NULL (e.g. healthy subjects)
);

CREATE TABLE samples (
    sample_id                  TEXT PRIMARY KEY,
    subject_id                 TEXT NOT NULL REFERENCES subjects(subject_id),
    sample_type                TEXT NOT NULL,
    time_from_treatment_start  INTEGER
);

CREATE TABLE cell_counts (
    sample_id   TEXT NOT NULL REFERENCES samples(sample_id),
    population  TEXT NOT NULL,
    count       INTEGER NOT NULL,
    PRIMARY KEY (sample_id, population)
);

CREATE INDEX idx_samples_subject ON samples(subject_id);
CREATE INDEX idx_subjects_filter ON subjects(condition, treatment);
CREATE INDEX idx_cell_counts_population ON cell_counts(population);
"""


def blank_to_none(value):
    value = value.strip()
    return value if value else None


def to_int(value):
    value = blank_to_none(value)
    return int(value) if value is not None else None


def read_csv(path):
    subjects = {}
    samples = []
    counts = []

    with open(path, newline="") as f:
        for row in csv.DictReader(f):
            subject = (
                row["subject"],
                row["project"],
                row["condition"],
                to_int(row["age"]),
                blank_to_none(row["sex"]),
                blank_to_none(row["treatment"]),
                blank_to_none(row["response"]),
            )
            existing = subjects.setdefault(row["subject"], subject)
            if existing != subject:
                raise ValueError(f"Inconsistent metadata for subject {row['subject']}")

            samples.append((
                row["sample"],
                row["subject"],
                row["sample_type"],
                to_int(row["time_from_treatment_start"]),
            ))

            for population in POPULATIONS:
                counts.append((row["sample"], population, int(row[population])))

    return list(subjects.values()), samples, counts


def build_database(db_path, subjects, samples, counts):
    if db_path.exists():
        db_path.unlink()

    conn = sqlite3.connect(db_path)
    try:
        conn.execute("PRAGMA foreign_keys = ON")
        conn.executescript(SCHEMA)
        with conn:  # single transaction
            conn.executemany("INSERT INTO subjects VALUES (?, ?, ?, ?, ?, ?, ?)", subjects)
            conn.executemany("INSERT INTO samples VALUES (?, ?, ?, ?)", samples)
            conn.executemany("INSERT INTO cell_counts VALUES (?, ?, ?)", counts)

        for table in ("subjects", "samples", "cell_counts"):
            n = conn.execute(f"SELECT COUNT(*) FROM {table}").fetchone()[0]
            print(f"{table}: {n} rows")
    finally:
        conn.close()


def main():
    subjects, samples, counts = read_csv(CSV_PATH)
    build_database(DB_PATH, subjects, samples, counts)
    print(f"Database written to {DB_PATH.name}")


if __name__ == "__main__":
    main()
