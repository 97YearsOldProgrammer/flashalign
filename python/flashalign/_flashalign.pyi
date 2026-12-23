"""
FlashAlign: aligns long DNA and RNA reads to a reference.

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

from collections.abc import Iterable, Mapping
import os


__version__: str

class Aligner:
    """
    Maps reads against one reference.

        a = fa.Aligner('ref.fa', 'lr:hq', threads=8, best_n=10)
        for h in a.map(read):
            print(h.ctg, h.r_st, h.r_en, h.strand, h.mapq, h.cigar_str)

    The reference is a FASTA file, an index (.faix), an Index, or sequences as
    {name: sequence} or (name, sequence) pairs. A file is told apart by its content.

    The preset names the read type: 'lr' (Nanopore), 'lr:hq' (PacBio HiFi), 'splice' and
    'splice:hq' (RNA, noisy and accurate), 'asm5', 'asm10', 'asm20' (assemblies). Left out,
    it is the one the index was built for, else 'lr'.

    Every other setting is a keyword, and help(fa.Config) lists them. One that cannot act is
    refused with the reason. `config` takes a whole Config; keywords go over it. A warning
    says when an index built for another preset keeps its own k and s.

    map(), map_batch() and paf() may run in several threads at once and release the GIL.
    """

    def __init__(self, target: str | os.PathLike | Index | Mapping[str, str] | Iterable[tuple[str, str]], preset: str | None = None, *, config: Config | None = None, k: int | None = None, s: int | None = None, threads: int | None = None, cigar: bool | None = None, max_gap: int | None = None, bw: int | None = None, bw_long: int | None = None, min_chain_score: int | None = None, pri_ratio: float | None = None, best_n: int | None = None, max_vote_occ: int | None = None, match: int | None = None, mismatch: int | None = None, gap_open: int | tuple[int, int] | None = None, gap_extend: int | tuple[int, int] | None = None, score_N: int | None = None, zdrop: int | None = None, zdrop_inv: int | None = None, end_bonus: int | None = None, min_dp_score: int | None = None, max_intron_len: int | None = None, splice_strand: str | None = None, junc_bed: str | os.PathLike | None = None, junc_bonus: int | None = None, cs: bool | str | None = None, MD: bool | None = None, eqx: bool | None = None) -> None: ...

    def map(self, seq: str, *, name: str | None = None, cs: bool | str | None = None, MD: bool | None = None) -> list[Hit]:
        """
        Maps one read: [primary, *supplementary], or [] when it does not map.

        Secondary alignments are on the primary, as Hit.secondary. cs and MD go over the
        aligner's for this call. The read's name only breaks ties between equal scores, as
        it does on the command line.
        """

    def map_batch(self, seqs: Iterable[str], *, names: Iterable[str] | None = None, cs: bool | str | None = None, MD: bool | None = None) -> list[list[Hit]]:
        """
        Maps many reads on the aligner's threads: what map() gives, for each in turn.
        """

    def paf(self, name: str, seq: str, *, cigar: bool | None = None, secondary: bool = False) -> str:
        """
        The PAF lines `flashalign align` writes for one read, or '' when it does not map.

        They are those of `align -c`, or of plain `align` under cigar=False on the aligner.
        cigar=False here only leaves the cg:Z tag out. secondary=True adds the secondary
        alignments, as --secondary=yes.
        """

    def seq(self, name: str, start: int = 0, end: int = -1) -> str | None:
        """A slice of the reference, or None when no sequence has that name."""

    def reconfigure(self, config: Config | None = None, *, preset: str | None = None, k: int | None = None, s: int | None = None, threads: int | None = None, cigar: bool | None = None, max_gap: int | None = None, bw: int | None = None, bw_long: int | None = None, min_chain_score: int | None = None, pri_ratio: float | None = None, best_n: int | None = None, max_vote_occ: int | None = None, match: int | None = None, mismatch: int | None = None, gap_open: int | tuple[int, int] | None = None, gap_extend: int | tuple[int, int] | None = None, score_N: int | None = None, zdrop: int | None = None, zdrop_inv: int | None = None, end_bonus: int | None = None, min_dp_score: int | None = None, max_intron_len: int | None = None, splice_strand: str | None = None, junc_bed: str | os.PathLike | None = None, junc_bonus: int | None = None, cs: bool | str | None = None, MD: bool | None = None, eqx: bool | None = None) -> None:
        """
        Changes settings, keeping the others: reconfigure(best_n=10).

        None puts a setting back to the preset's value. A Config replaces them all. When a
        setting is refused the aligner stays as it was. k and s are the index's.
        """

    @property
    def seq_names(self) -> list[str]:
        """Names of the reference sequences, in the order of the index."""

    @property
    def seq_lengths(self) -> list[int]:
        """Their lengths, in the same order."""

    @property
    def n_seq(self) -> int:
        """Number of reference sequences."""

    @property
    def k(self) -> int:
        """Seed length of the index."""

    @property
    def s(self) -> int:
        """Syncmer size of the index."""

    @property
    def preset(self) -> str:
        """The preset in force."""

    @property
    def config(self) -> Config:
        """
        The settings in force. repr() shows those that were given, print() all of them.
        """

    @property
    def index(self) -> Index:
        """The Index, which another Aligner can share."""

    def __bool__(self) -> bool:
        """Always True: an aligner that cannot be made raises."""

    def __repr__(self) -> str:
        """The preset, k and s, the number of sequences and of threads."""

class Config:
    """
    The settings of an Aligner.

        fa.Config('lr:hq', threads=8, best_n=10)

    Aligner() takes each of them directly, as Aligner('ref.fa', 'lr:hq', best_n=10);
    a Config carries one set to several aligners. A setting that is None or left out
    takes the preset's value. A Config does not change once made. Aligner.config is one
    that also holds the value of every setting in force, and print() lists them.

        name             option          what it sets
        preset           -x              Read type: 'lr', 'lr:hq', 'splice', 'splice:hq',
                                         'asm5', 'asm10' or 'asm20'. Unset, it is the one
                                         the index was built for, else 'lr'.
        k                -k              Length of the seed words. An index keeps the k it was
                                         built with.
        s                -s              Syncmer size, 1 to k: a larger s samples more words.
                                         An index keeps its own.
        threads          -t              Threads of map_batch() and of building an index; 0 is
                                         one per CPU.
        cigar            -c              Align base by base. False only maps: no CIGAR,
                                         approximate ends, faster.
        max_gap          -g              Longest gap a chain or an extension crosses, in
                                         bases.
        bw               -r              Bandwidth at the ends of a read; on the splice
                                         presets, of the chain.
        bw_long          -r              Bandwidth of the chain and between its seeds; at
                                         least bw, which on the splice presets is all it does.
        min_chain_score  -m              DNA presets: lowest score of a chain that is kept.
        pri_ratio        -p              Lowest score of a secondary alignment, as a share of
                                         its primary's.
        best_n           -N              Most secondary alignments kept per read; 0 reports
                                         none.
        max_vote_occ     --max-vote-occ  Skip a seed found more often than this in the
                                         reference; 0 skips none. Unset, it follows the index.
        match            -A              Score of a matching base.
        mismatch         -B              Penalty of a mismatch.
        gap_open         -O              Penalty of opening a gap, (O1, O2); one number sets
                                         both.
        gap_extend       -E              Penalty of a gap base, (E1, E2): n bases cost min(O1
                                         + n*E1, O2 + n*E2).
        score_N          --score-N       Penalty of a base against an N; below mismatch.
        zdrop            -z              How far the score may fall before the alignment is
                                         cut.
        zdrop_inv        -z              DNA presets: the same where the cut may be an
                                         inversion; at most zdrop.
        end_bonus        --end-bonus     Score for reaching the end of the read; -1 is off.
        min_dp_score     -S              Lowest alignment score of a record that is kept.
        max_intron_len   -G              Splice presets: longest intron, in bases. It also
                                         sets bw and bw_long when they are unset.
        splice_strand    -u              Splice presets: how to find GT-AG. 'f' the reads are
                                         on the transcript strand, 'r' on the other, 'b' on
                                         either, 'n' leave it out.
        junc_bed         --junc-bed      Splice presets: BED file of known junctions, which
                                         the alignment prefers.
        junc_bonus       --junc-bonus    Splice presets: score for a junction end found in
                                         junc_bed.
        cs               --cs            Write the cs difference string: True or 'short', or
                                         'long'.
        MD               --MD            Write the MD difference string.
        eqx              --eqx           Write = and X in the CIGAR instead of M.
    """

    def __init__(self, preset: str | None = None, *, k: int | None = None, s: int | None = None, threads: int | None = None, cigar: bool | None = None, max_gap: int | None = None, bw: int | None = None, bw_long: int | None = None, min_chain_score: int | None = None, pri_ratio: float | None = None, best_n: int | None = None, max_vote_occ: int | None = None, match: int | None = None, mismatch: int | None = None, gap_open: int | tuple[int, int] | None = None, gap_extend: int | tuple[int, int] | None = None, score_N: int | None = None, zdrop: int | None = None, zdrop_inv: int | None = None, end_bonus: int | None = None, min_dp_score: int | None = None, max_intron_len: int | None = None, splice_strand: str | None = None, junc_bed: str | os.PathLike | None = None, junc_bonus: int | None = None, cs: bool | str | None = None, MD: bool | None = None, eqx: bool | None = None) -> None:
        """A wrong value is refused here, with the reason."""

    @property
    def preset(self) -> str | None:
        """The read type (-x)."""

    @property
    def k(self) -> int | None:
        """Length of the seed words. An index keeps the k it was built with. (-k)"""

    @property
    def s(self) -> int | None:
        """
        Syncmer size, 1 to k: a larger s samples more words. An index keeps its own. (-s)
        """

    @property
    def threads(self) -> int | None:
        """
        Threads of map_batch() and of building an index; 0 is one per CPU. (-t)
        """

    @property
    def cigar(self) -> bool | None:
        """
        Align base by base. False only maps: no CIGAR, approximate ends, faster. (-c)
        """

    @property
    def max_gap(self) -> int | None:
        """Longest gap a chain or an extension crosses, in bases. (-g)"""

    @property
    def bw(self) -> int | None:
        """
        Bandwidth at the ends of a read; on the splice presets, of the chain. (-r)
        """

    @property
    def bw_long(self) -> int | None:
        """
        Bandwidth of the chain and between its seeds; at least bw, which on the splice presets is all it does. (-r)
        """

    @property
    def min_chain_score(self) -> int | None:
        """DNA presets: lowest score of a chain that is kept. (-m)"""

    @property
    def pri_ratio(self) -> float | None:
        """
        Lowest score of a secondary alignment, as a share of its primary's. (-p)
        """

    @property
    def best_n(self) -> int | None:
        """Most secondary alignments kept per read; 0 reports none. (-N)"""

    @property
    def max_vote_occ(self) -> int | None:
        """
        Skip a seed found more often than this in the reference; 0 skips none. Unset, it follows the index. (--max-vote-occ)
        """

    @property
    def match(self) -> int | None:
        """Score of a matching base. (-A)"""

    @property
    def mismatch(self) -> int | None:
        """Penalty of a mismatch. (-B)"""

    @property
    def gap_open(self) -> tuple[int, int] | None:
        """Penalty of opening a gap, (O1, O2); one number sets both. (-O)"""

    @property
    def gap_extend(self) -> tuple[int, int] | None:
        """
        Penalty of a gap base, (E1, E2): n bases cost min(O1 + n*E1, O2 + n*E2). (-E)
        """

    @property
    def score_N(self) -> int | None:
        """Penalty of a base against an N; below mismatch. (--score-N)"""

    @property
    def zdrop(self) -> int | None:
        """How far the score may fall before the alignment is cut. (-z)"""

    @property
    def zdrop_inv(self) -> int | None:
        """
        DNA presets: the same where the cut may be an inversion; at most zdrop. (-z)
        """

    @property
    def end_bonus(self) -> int | None:
        """Score for reaching the end of the read; -1 is off. (--end-bonus)"""

    @property
    def min_dp_score(self) -> int | None:
        """Lowest alignment score of a record that is kept. (-S)"""

    @property
    def max_intron_len(self) -> int | None:
        """
        Splice presets: longest intron, in bases. It also sets bw and bw_long when they are unset. (-G)
        """

    @property
    def splice_strand(self) -> str | None:
        """
        Splice presets: how to find GT-AG. 'f' the reads are on the transcript strand, 'r' on the other, 'b' on either, 'n' leave it out. (-u)
        """

    @property
    def junc_bed(self) -> str | None:
        """
        Splice presets: BED file of known junctions, which the alignment prefers. (--junc-bed)
        """

    @property
    def junc_bonus(self) -> int | None:
        """
        Splice presets: score for a junction end found in junc_bed. (--junc-bonus)
        """

    @property
    def cs(self) -> bool | str | None:
        """Write the cs difference string: True or 'short', or 'long'. (--cs)"""

    @property
    def MD(self) -> bool | None:
        """Write the MD difference string. (--MD)"""

    @property
    def eqx(self) -> bool | None:
        """Write = and X in the CIGAR instead of M. (--eqx)"""

    def __eq__(self, other: object, /) -> bool: ...

    def __hash__(self) -> int: ...

    def __repr__(self) -> str:
        """The preset and the settings that were given."""

    def __str__(self) -> str:
        """Every setting in force, one a line; as repr() off an aligner."""

class FastxReader:
    """
    The records of one FASTA or FASTQ file, from fastx_read().

    An iterator that several threads may share, and a context manager that closes the file.
    """

    def __iter__(self) -> FastxReader:
        """Itself."""

    def __enter__(self) -> FastxReader:
        """Itself."""

    def __exit__(self, exc_type: object | None = None, exc_val: object | None = None, exc_tb: object | None = None) -> None:
        """Closes the file."""

    def close(self) -> None:
        """Closes the file. Reading on is then a ValueError."""

    @property
    def closed(self) -> bool:
        """Whether it was closed."""

    def __next__(self) -> tuple[str, str, str | None] | tuple[str, str, str | None, str | None]:
        """The next record."""

class Hit:
    """
    One alignment record, with mappy's field names.

    Hits are read-only and come only from Aligner.map() and map_batch(),
    in the CLI's record order: the primary, then its supplementary
    segments. Coordinates are 0-based, half-open and on the forward
    strand of both sequences, as in PAF and mappy.
    """

    @property
    def ctg(self) -> str:
        """Target (reference) contig name. PAF column 6."""

    @property
    def ctg_len(self) -> int:
        """Length of `ctg`, in bases. PAF column 7."""

    @property
    def r_st(self) -> int:
        """Target start, 0-based. PAF column 8."""

    @property
    def r_en(self) -> int:
        """Target end, exclusive. PAF column 9."""

    @property
    def q_st(self) -> int:
        """Query start on the forward strand, 0-based. PAF column 3."""

    @property
    def q_en(self) -> int:
        """Query end on the forward strand, exclusive. PAF column 4."""

    @property
    def strand(self) -> int:
        """+1 if the read maps forward, -1 if reverse. PAF column 5."""

    @property
    def mapq(self) -> int:
        """Mapping quality, 0-60. PAF column 12."""

    @property
    def NM(self) -> int:
        """Edit distance over the aligned block (NM:i); -1 without a CIGAR."""

    @property
    def blen(self) -> int:
        """Aligned block length including gaps. PAF column 11."""

    @property
    def mlen(self) -> int:
        """Residue matches in the aligned block. PAF column 10."""

    @property
    def is_primary(self) -> bool:
        """True unless this record is a rival hypothesis (tp:A:S)."""

    @property
    def trans_strand(self) -> int:
        """Transcript strand: +1 / -1 / 0 for unknown (ts:A, RNA only)."""

    @property
    def cigar(self) -> list[tuple[int, int]]:
        """Aligned block as [(length, op), ...]; op indexes "MIDNSHP=XB"."""

    @property
    def cigar_str(self) -> str:
        """The same CIGAR as a string; the PAF cg:Z value (clips dropped)."""

    @property
    def cs(self) -> str:
        """
        cs:Z difference string; "" unless the setting cs or map(cs=...) asks
        for it.
        """

    @property
    def MD(self) -> str:
        """
        MD:Z difference string; "" unless the setting MD or map(MD=True)
        asks for it.
        """

    @property
    def score(self) -> int:
        """Alignment score (the AS:i tag), or the chain score without a CIGAR."""

    @property
    def read_len(self) -> int:
        """Length of the query this record was produced from."""

    @property
    def is_supplementary(self) -> bool:
        """True for a supplementary segment of the record before it."""

    @property
    def is_inversion(self) -> bool:
        """True for a DNA local-inversion record (PAF tp:A:I / tp:A:i)."""

    @property
    def chain_anchors(self) -> int:
        """Anchors on the record's chain (cm:i), or -1 when unavailable."""

    @property
    def chain_score(self) -> int:
        """Score of the record's chain (s1:i), or -1 when unavailable."""

    @property
    def secondary_chain_score(self) -> int:
        """Best competing chain score (s2:i), or -1 when unavailable."""

    @property
    def identity(self) -> float:
        """mlen / blen, or 0.0 without a base-level alignment."""

    @property
    def mismatches(self) -> int:
        """Substituted bases in the aligned block."""

    @property
    def insertions(self) -> int:
        """Inserted query bases in the aligned block."""

    @property
    def deletions(self) -> int:
        """Deleted reference bases in the aligned block."""

    @property
    def ambiguities(self) -> int:
        """Ambiguous (N) bases excluded from mlen and blen (the nn:i tag)."""

    @property
    def is_mapped(self) -> bool:
        """True for every Hit map() returns; unmapped reads yield no Hit."""

    @property
    def secondary(self) -> list[Hit]:
        """
        Rival placement hypotheses, on the primary only.

        Empty when best_n=0, on a supplementary Hit, and on a rival.
        """

    def __str__(self) -> str:
        """
        mappy's line: the PAF row without its first two columns.

        q_st q_en strand ctg ctg_len r_st r_en mlen blen mapq tp:A
        [ts:A] [cg:Z] [cs:Z] [MD:Z], tab-separated. Aligner.paf() gives
        the full CLI PAF row.
        """

    def __repr__(self) -> str:
        """A short one-line summary; str(hit) gives the PAF-style line."""

class Index:
    """
    A seed index, with its reference in it.

        idx = fa.Index.load('ref.faix')             # from flashalign index, or save()
        idx = fa.Index.build('ref.fa', 'lr:hq')

    Aligner('ref.fa') builds one by itself. Building it apart is for saving it, or for
    sharing it between aligners, which costs no memory.
    """

    @staticmethod
    def load(path: str | os.PathLike) -> Index:
        """Loads a .faix file."""

    @staticmethod
    def build(target: str | os.PathLike | Mapping[str, str] | Iterable[tuple[str, str]], preset: str | None = None, *, k: int | None = None, s: int | None = None, threads: int | None = None) -> Index:
        """
        Builds an index of a FASTA file, plain or gzip'd ('-' for stdin), or of sequences
        as {name: sequence} or (name, sequence) pairs.

        The preset, 'lr' when left out, gives k and s, and the index records it. Sequences
        are kept in the order of their names, and empty ones are skipped.
        """

    @staticmethod
    def is_index_file(path: str | os.PathLike) -> bool:
        """
        Whether a file is a .faix index, by its content. False for one that cannot be opened.
        """

    def save(self, path: str | os.PathLike) -> None:
        """Writes the index to a .faix file, which flashalign align reads too."""

    def seq(self, name: str, start: int = 0, end: int = -1) -> str | None:
        """
        A slice of a reference sequence, or None when none has that name.

        In upper case, with N for every base but A, C, G and T. end=-1 is the end of the
        sequence, and a range past it is cut, as mappy's Aligner.seq() does.
        """

    @property
    def k(self) -> int:
        """Seed length."""

    @property
    def s(self) -> int:
        """Syncmer size."""

    @property
    def has_reference(self) -> bool:
        """
        Whether it holds the reference, which a CIGAR and the splice presets need.
        """

    @property
    def memory_mb(self) -> float:
        """Memory it takes, in megabytes."""

    @property
    def total_bp(self) -> int:
        """Bases of the reference."""

    @property
    def preset(self) -> str:
        """The preset it was built for, or '' when it records none."""

    @property
    def seq_names(self) -> list[str]:
        """Names of the reference sequences, sorted."""

    @property
    def seq_lengths(self) -> list[int]:
        """Their lengths, in the same order."""

    @property
    def n_seq(self) -> int:
        """Number of reference sequences."""

    def __repr__(self) -> str:
        """k and s, the number of sequences, their bases and the preset."""

def fastx_read(path: str | os.PathLike, read_comment: bool = False) -> FastxReader:
    """
    Reads a FASTA or FASTQ file, plain or gzip'd, or '-' for stdin.

        with fa.fastx_read('reads.fq.gz') as reader:
            for name, seq, qual in reader:
                ...

    qual is None for FASTA. read_comment=True adds the rest of the header line, or None, as
    a fourth value. Sequences are in upper case. A file that holds something else is refused.
    """

def preset_seeding(preset: str) -> tuple[int, int]:
    """The k and s a preset builds its index with, as (k, s)."""

def revcomp(seq: str) -> str:
    """
    The reverse complement of a sequence.

    IUPAC codes are complemented, case is kept, U becomes A, and any other character stays
    as it is, as in mappy's revcomp().
    """
