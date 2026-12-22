"""Descriptive FASTA statistics for a classroom dashboard."""
from collections import Counter
from io import StringIO

from Bio import SeqIO

DNA_SYMBOLS = set("ACGTRYSWKMBDHVN")
N_THRESHOLD = 0.10


def parse_fasta(text):
    """Read FASTA, preserving empty records so they can be flagged."""
    text = text.lstrip("\ufeff")
    lines = []
    have_header = False
    for raw in text.splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if not line[1:].strip():
                raise ValueError("A FASTA header is empty.")
            have_header = True
            lines.append(line)
        else:
            if not have_header:
                raise ValueError("Sequence data must follow a > header.")
            lines.append("".join(line.split()))
    if not have_header:
        raise ValueError("The file contains no FASTA records.")
    return [(record.id, str(record.seq).upper())
            for record in SeqIO.parse(StringIO("\n".join(lines)), "fasta")]


def analyze(records):
    rows = []
    seen = set()
    for name, sequence in records:
        counts = Counter(sequence)
        length = len(sequence)
        invalid = "".join(sorted(set(sequence) - DNA_SYMBOLS))
        duplicate = bool(sequence) and sequence in seen
        high_n = bool(length) and counts["N"] / length >= N_THRESHOLD
        flags = []
        if not length:
            flags.append("Empty")
        if invalid:
            flags.append("Invalid symbols: " + invalid)
        if duplicate:
            flags.append("Duplicate")
        if high_n:
            flags.append("High N")
        rows.append({
            "ID": name, "Length": length,
            "GC %": round(100 * (counts["G"] + counts["C"]) / length, 2) if length else None,
            "AT %": round(100 * (counts["A"] + counts["T"]) / length, 2) if length else None,
            "N %": round(100 * counts["N"] / length, 2) if length else None,
            **{base: counts[base] for base in "ATGC"},
            "Invalid": invalid, "Duplicate": duplicate,
            "Status": "; ".join(flags) if flags else "Valid",
        })
        seen.add(sequence)
    return rows


def compare(first, second):
    """Literal positional comparison, with unpaired tails in the denominator."""
    overlap = min(len(first), len(second))
    matches = sum(a == b for a, b in zip(first, second))
    longest = max(len(first), len(second))
    return {
        "Similarity %": round(100 * matches / longest, 2) if longest else None,
        "Length difference": abs(len(first) - len(second)),
        "Positional differences": overlap - matches,
        "Matching positions": matches,
    }
