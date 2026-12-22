# FASTA Sequence Quality and Statistics Toolkit

A classroom mini project for exploring DNA FASTA files. The Streamlit dashboard reads uploaded files with Biopython, displays statistics and quality flags, compares two records and exports a CSV.

## Run locally

Install Python 3, open a terminal in this folder and run

```sh
python -m pip install -r requirements.txt
python -m streamlit run app.py
```

Open the address printed by Streamlit. The included example loads automatically. Upload a .fasta, .fa or .fna file to replace it.

## Notebook

Install Jupyter with `python -m pip install jupyter`, then run `jupyter notebook` in this folder and open `FASTA_Analysis.ipynb`. The notebook uses the same analysis functions as the dashboard. Run cells in order.

## What the numbers mean

- Length counts all sequence symbols after whitespace removal.
- GC % is 100 × (G + C) / length. AT % is 100 × (A + T) / length. Ambiguous or invalid symbols remain in the denominator, so the two percentages may sum to less than 100.
- Average GC is the mean of the per-record GC percentages for nonempty records.
- DNA IUPAC symbols are accepted. Other symbols are flagged. High N means N occurs in at least 10% of the record.
- A duplicate is a nonempty sequence identical to an earlier sequence after uppercasing and whitespace removal.
- Similarity is 100 × identical symbols at corresponding positions / length of the longer sequence. Positional differences count unequal symbols in the shared prefix. Length difference is reported separately. Two empty sequences have no defined similarity. This comparison does not align sequences or infer biological relatedness.
- Symbols such as N are compared literally. A match involving ambiguous symbols does not establish a known base match.

## Files

- `app.py` — Streamlit interface and charts
- `analyzer.py` — FASTA parsing, statistics, flags and comparison
- `example.fasta` — synthetic demonstration data with intentional issues
- `test_analyzer.py` — automated tests
- `FASTA_Analysis.ipynb` — notebook walkthrough
- `discussion_ar.md` — presentation questions and answers

## Tests

```sh
python -m unittest -v
```
