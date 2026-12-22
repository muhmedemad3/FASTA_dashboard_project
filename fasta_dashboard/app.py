from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
import streamlit as st

from analyzer import analyze, compare, parse_fasta

st.set_page_config(page_title="FASTA Analyzer", layout="wide")
st.title("FASTA Analyzer")
st.caption("Sequence Quality and Statistics Toolkit · Mini Project")
uploaded = st.file_uploader("Upload a DNA FASTA file", type=["fasta", "fa", "fna"])
if uploaded is None:
    if not st.checkbox("Use the included example", value=True):
        st.stop()
    raw = Path(__file__).with_name("example.fasta").read_bytes()
else:
    raw = uploaded.getvalue()

try:
    records = parse_fasta(raw.decode("utf-8-sig"))
    rows = analyze(records)
except (UnicodeDecodeError, ValueError) as exc:
    st.error(f"Cannot read this FASTA file. {exc}")
    st.stop()
if not rows:
    st.warning("No records found.")
    st.stop()

df = pd.DataFrame(rows)
st.subheader("Analysis overview")
nonempty = df["Length"] > 0
average_gc = df.loc[nonempty, "GC %"].mean()
metrics = st.columns(4)
metrics[0].metric("Total sequences", len(df))
metrics[1].metric("Average length", f"{df['Length'].mean():.1f} bp")
metrics[2].metric("Average GC", f"{average_gc:.1f}%" if pd.notna(average_gc) else "N/A")
metrics[3].metric("Duplicates", int(df["Duplicate"].sum()))

st.subheader("Sequence details")
st.dataframe(df, hide_index=True)
st.caption("High N means at least 10% N. Duplicate flags mark repeat occurrences. IUPAC ambiguity symbols are accepted.")

st.subheader("Visualizations")
left, right = st.columns(2)
with left:
    fig, ax = plt.subplots()
    ax.bar(list("ATGC"), [int(df[b].sum()) for b in "ATGC"], color=["#247ba0", "#70c1b3", "#f3a712", "#d1495b"])
    ax.set(title="Base distribution", xlabel="Base", ylabel="Count")
    fig.tight_layout()
    st.pyplot(fig)
    plt.close(fig)
with right:
    fig, ax = plt.subplots()
    ax.hist(df["Length"], bins=min(12, max(1, df["Length"].nunique())), color="#247ba0", edgecolor="white")
    ax.set(title="Sequence length distribution", xlabel="Length (bp)", ylabel="Records")
    fig.tight_layout()
    st.pyplot(fig)
    plt.close(fig)
fig, ax = plt.subplots(figsize=(9, 3))
ax.bar(range(len(df)), df["GC %"].fillna(0), color="#70c1b3")
ax.set(title="GC content by sequence", xlabel="Record", ylabel="GC (%)", ylim=(0, 100))
if len(df) <= 20:
    ax.set_xticks(range(len(df)), df["ID"], rotation=35, ha="right")
fig.tight_layout()
st.pyplot(fig)
plt.close(fig)

st.subheader("Sequence comparison")
if len(records) >= 2:
    choices = list(range(len(records)))
    label = lambda i: f"{i + 1}. {records[i][0]}"
    a, b = st.columns(2)
    first = a.selectbox("Sequence 1", choices, format_func=label)
    second = b.selectbox("Sequence 2", choices, index=1, format_func=label)
    result = compare(records[first][1], records[second][1])
    st.json(result)
else:
    st.info("Upload at least two records to compare sequences.")
st.caption("Similarity is the number of identical symbols at corresponding positions divided by the longer length. Unpaired tails reduce similarity. This is a direct comparison without alignment.")

st.download_button("Export CSV report", df.to_csv(index=False).encode("utf-8-sig"),
                   file_name="fasta_report.csv", mime="text/csv")
