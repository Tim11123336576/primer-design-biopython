"""
Primer design tool using Biopython.

Trims each input sequence from the 3' end until the melting temperature
(Wallace rule) falls within the target range AND the 3' base is G or C
(GC clamp). Adds fixed adapter prefixes and exports forward/reverse
primers to Excel.
"""

import pandas as pd
from Bio.Seq import Seq
from Bio.SeqUtils import MeltingTemp as mt

PREFIX_FORWARD = "CCTCACTAAAGGGGTACC"
PREFIX_REVERSE = "AAGCTTATCGATACCGTC"

MAX_LEN = 30          # only consider the first 30 nt of the input sequence
TM_MIN, TM_MAX = 62, 74


def trim_to_target_tm(sequence: str, tm_min: int = TM_MIN, tm_max: int = TM_MAX) -> tuple[str, float]:
    """
    Trim `sequence` (first MAX_LEN nt only) from the 3' end until its
    Wallace-rule Tm falls within [tm_min, tm_max] and it ends in G/C.
    Returns (trimmed_sequence, tm) or ("", 0.0) if nothing fits.
    """
    seq = sequence[:MAX_LEN]
    while seq:
        tm = mt.Tm_Wallace(Seq(seq))
        if tm_min <= tm <= tm_max and seq[-1] in "GC":
            return seq, tm
        seq = seq[:-1]
    return "", 0.0


def build_primer_pair(raw_sequence: str) -> tuple[str, float, str, float]:
    """Build forward and reverse primers (with adapter prefixes) for one input sequence."""
    seq = Seq(raw_sequence.strip().upper())

    fwd_trimmed, fwd_tm = trim_to_target_tm(str(seq))
    forward_primer = PREFIX_FORWARD + fwd_trimmed

    rev_comp = str(seq.reverse_complement())
    rev_trimmed, rev_tm = trim_to_target_tm(rev_comp)
    reverse_primer = PREFIX_REVERSE + rev_trimmed

    return forward_primer, fwd_tm, reverse_primer, rev_tm


def process_sequences(output_path: str = "primers.xlsx") -> None:
    print("Paste DNA sequences (one per line). Press Enter on an empty line to finish:")
    sequences = []
    while True:
        line = input().strip().upper()
        if not line:
            break
        sequences.append(line)

    results = [build_primer_pair(seq) for seq in sequences]

    df = pd.DataFrame(
        results,
        columns=["Forward Primer", "Forward Tm", "Reverse Primer", "Reverse Tm"],
    )
    df.to_excel(output_path, index=False)
    print(f"Results saved to {output_path}")


if __name__ == "__main__":
    process_sequences()
