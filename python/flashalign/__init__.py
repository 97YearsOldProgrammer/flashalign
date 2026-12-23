"""FlashAlign: aligns long DNA and RNA reads to a reference.

    import flashalign as fa

    a = fa.Aligner("ref.fa", "lr:hq", threads=8)       # a FASTA file, a .faix index, or sequences
    for name, seq, qual in fa.fastx_read("reads.fq.gz"):
        for h in a.map(seq):
            print(name, h.ctg, h.r_st, h.r_en, "+-"[h.strand < 0], h.mapq, h.cigar_str)

The classes and fields follow mappy, minimap2's Python package. A setting has the name of the
command line's long option, so --min-dp-score 100 is min_dp_score=100, or a word where the option
is a letter, so -N 5 is best_n=5: help(fa.Config) lists every one with its option. Aligner.paf()
gives the lines `flashalign align` writes.

A wrong name or value raises an error that says what is accepted. So does a setting that could
not act, and a file that cannot be read.
"""

from ._flashalign import (
    Aligner,
    Config,
    FastxReader,
    Hit,
    Index,
    __version__,
    fastx_read,
    preset_seeding,
    revcomp,
)

__all__ = [
    "Aligner",
    "Config",
    "FastxReader",
    "Hit",
    "Index",
    "__version__",
    "fastx_read",
    "preset_seeding",
    "revcomp",
]
