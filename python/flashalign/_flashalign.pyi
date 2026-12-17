"""
FlashAlign's compiled extension. Import `flashalign` instead: the package re-exports every name defined here.
"""

from collections.abc import Mapping, Sequence
import os

# Added by hand: stubgen skips module dunders.
__version__: str


class Config:
    """
    Mapping options matching `flashalign align --help` and `flashalign.1`.

    None means "inherit the preset's value"; any explicit setting is
    validated when an Aligner is built or reconfigured (ValueError on
    refusal).

        fa.Config(preset='lr:hq', threads=8, best_n=5, dp_min_score=50)

    Aligner.config returns the resolved configuration in force, with every
    applicable field populated.
    """

    def __init__(self, preset: str = 'lr', *, k: int | None = None, syncmer_s: int | None = None, threads: int = 0, full_read_cigar: bool = True, dp_max_gap: int | None = None, dp_bw: int | None = None, dp_bw_long: int | None = None, min_chain_score: int | None = None, pri_ratio: float | None = None, best_n: int | None = None, min_support: int | None = None, max_vote_occ: int | None = None, vote_ratio: float | None = None, max_chain_occ: int | None = None, q_occ_frac: float | None = None, occ_dist: int | None = None, max_query_seeds: int | None = None, query_tiles: int | None = None, vote_diag_bin_width: int | None = None, vote_diag_slope_den: int | None = None, vote_diag_width_max: int | None = None, max_cands: int | None = None, dp_match: int | None = None, dp_mismatch: int | None = None, dp_score_n: int | None = None, dp_gap_open1: int | None = None, dp_gap_extend1: int | None = None, dp_gap_open2: int | None = None, dp_gap_extend2: int | None = None, dp_zdrop: int | None = None, dp_zdrop_inv: int | None = None, dp_end_bonus: int | None = None, dp_min_score: int | None = None, rna_max_intron: int | None = None, rna_strand_mode: str | None = None, rna_junction_bed: str | os.PathLike | None = None, rna_junction_bonus: int | None = None, vote_seed_spacing: int | None = None, cs: bool | str | None = 'none', emit_md: bool = False, emit_eqx: bool = False) -> None:
        """
        Build a Config with preset defaults overridden by any non-None keyword.
        """

    @property
    def preset(self) -> str:
        """
        Preset name [-x]: 'lr', 'lr:hq', 'splice', 'splice:hq', 'asm5',
        'asm10', or 'asm20'. Overlap presets ('ava-ont', 'ava-hifi') are refused.
        """

    @preset.setter
    def preset(self, arg: str, /) -> None: ...

    @property
    def k(self) -> int | None:
        """Seed k-mer length [-k]; None inherits preset/index."""

    @k.setter
    def k(self, arg: int | None, /) -> None: ...

    @property
    def syncmer_s(self) -> int | None:
        """Closed-syncmer s [-s]; None inherits preset/index."""

    @syncmer_s.setter
    def syncmer_s(self, arg: int | None, /) -> None: ...

    @property
    def threads(self) -> int:
        """Worker threads [-t]; 0 = available CPUs."""

    @threads.setter
    def threads(self, arg: int, /) -> None: ...

    @property
    def full_read_cigar(self) -> bool:
        """Realize base-level CIGARs [-c]; False maps only (plain PAF)."""

    @full_read_cigar.setter
    def full_read_cigar(self, arg: bool, /) -> None: ...

    @property
    def dp_max_gap(self) -> int | None:
        """Maximum elongation/chain gap [-g]; None = preset."""

    @dp_max_gap.setter
    def dp_max_gap(self, arg: int | None, /) -> None: ...

    @property
    def dp_bw(self) -> int | None:
        """
        First -r bandwidth: read-end extension band (DNA) or fine-chain band
        (splice); None = preset (or rna_max_intron on splice).
        """

    @dp_bw.setter
    def dp_bw(self, arg: int | None, /) -> None: ...

    @property
    def dp_bw_long(self) -> int | None:
        """
        Second -r bandwidth: gap-fill and chain band (DNA) or bound on dp_bw
        (splice); None = preset (or rna_max_intron on splice).
        """

    @dp_bw_long.setter
    def dp_bw_long(self, arg: int | None, /) -> None: ...

    @property
    def min_chain_score(self) -> int | None:
        """Minimal chaining score [-m]; DNA only; None = preset."""

    @min_chain_score.setter
    def min_chain_score(self, arg: int | None, /) -> None: ...

    @property
    def pri_ratio(self) -> float | None:
        """Min secondary-to-primary score ratio [-p], in [0, 1]; None = preset."""

    @pri_ratio.setter
    def pri_ratio(self, arg: float | None, /) -> None: ...

    @property
    def best_n(self) -> int | None:
        """
        Secondary alignments retained per read [-N]; 0 suppresses secondaries;
        None = preset.
        """

    @best_n.setter
    def best_n(self, arg: int | None, /) -> None: ...

    @property
    def min_support(self) -> int | None:
        """Minimal seeds on a vote peak [--min-support]; None = preset."""

    @min_support.setter
    def min_support(self, arg: int | None, /) -> None: ...

    @property
    def max_vote_occ(self) -> int | None:
        """
        Vote seed occurrence cap [--max-vote-occ]; 0 = off, >0 = fixed cap,
        None = preset/index quantile rule.
        """

    @max_vote_occ.setter
    def max_vote_occ(self, arg: int | None, /) -> None: ...

    @property
    def vote_ratio(self) -> float | None:
        """
        Min vote-to-best-vote ratio to keep a peak [--vote-ratio], [0, 1];
        0 = admit by count; DNA only; None = preset.
        """

    @vote_ratio.setter
    def vote_ratio(self, arg: float | None, /) -> None: ...

    @property
    def max_chain_occ(self) -> int | None:
        """
        Dense-chain pool occurrence gate [--max-chain-occ]; 0 = off, None =
        follow max_vote_occ; DNA only.
        """

    @max_chain_occ.setter
    def max_chain_occ(self, arg: int | None, /) -> None: ...

    @property
    def q_occ_frac(self) -> float | None:
        """
        Within-read repeat filter fraction [--q-occ-frac], [0, 1]; 0 = off;
        None = preset.
        """

    @q_occ_frac.setter
    def q_occ_frac(self, arg: float | None, /) -> None: ...

    @property
    def occ_dist(self) -> int | None:
        """
        Sample a seed over the occurrence cap every INT bp [-e]; 0 = off;
        None = preset (500 on lr/lr:hq/splice/splice:hq, 0 on asm*).
        """

    @occ_dist.setter
    def occ_dist(self, arg: int | None, /) -> None: ...

    @property
    def max_query_seeds(self) -> int | None:
        """Vote seeds per strand [-v NUM1]; 0 = all; DNA only; None = preset."""

    @max_query_seeds.setter
    def max_query_seeds(self, arg: int | None, /) -> None: ...

    @property
    def query_tiles(self) -> int | None:
        """Query tiles per read [-v NUM2], 1..4096; DNA only; None = preset."""

    @query_tiles.setter
    def query_tiles(self, arg: int | None, /) -> None: ...

    @property
    def vote_diag_bin_width(self) -> int | None:
        """Base vote diagonal bin width [-W NUM1]; None = preset."""

    @vote_diag_bin_width.setter
    def vote_diag_bin_width(self, arg: int | None, /) -> None: ...

    @property
    def vote_diag_slope_den(self) -> int | None:
        """
        Read-length divisor widening -W [-W NUM2]; 0 = fixed width; DNA only;
        None = preset.
        """

    @vote_diag_slope_den.setter
    def vote_diag_slope_den(self, arg: int | None, /) -> None: ...

    @property
    def vote_diag_width_max(self) -> int | None:
        """Cap on adaptive vote bin width [--dw-max]; DNA only; None = preset."""

    @vote_diag_width_max.setter
    def vote_diag_width_max(self, arg: int | None, /) -> None: ...

    @property
    def max_cands(self) -> int | None:
        """
        Max placement candidates per strand [--max-cands], 1..64; DNA only;
        None = preset.
        """

    @max_cands.setter
    def max_cands(self, arg: int | None, /) -> None: ...

    @property
    def dp_match(self) -> int | None:
        """DP matching score [-A]; None = preset."""

    @dp_match.setter
    def dp_match(self, arg: int | None, /) -> None: ...

    @property
    def dp_mismatch(self) -> int | None:
        """DP mismatch penalty [-B]; None = preset."""

    @dp_mismatch.setter
    def dp_mismatch(self, arg: int | None, /) -> None: ...

    @property
    def dp_score_n(self) -> int | None:
        """DP ambiguous-base penalty [--score-N]; None = preset."""

    @dp_score_n.setter
    def dp_score_n(self, arg: int | None, /) -> None: ...

    @property
    def dp_gap_open1(self) -> int | None:
        """First gap-open penalty [-O NUM1]; None = preset."""

    @dp_gap_open1.setter
    def dp_gap_open1(self, arg: int | None, /) -> None: ...

    @property
    def dp_gap_extend1(self) -> int | None:
        """First gap-extension penalty [-E NUM1]; None = preset."""

    @dp_gap_extend1.setter
    def dp_gap_extend1(self, arg: int | None, /) -> None: ...

    @property
    def dp_gap_open2(self) -> int | None:
        """Second gap-open penalty [-O NUM2]; None = preset."""

    @dp_gap_open2.setter
    def dp_gap_open2(self, arg: int | None, /) -> None: ...

    @property
    def dp_gap_extend2(self) -> int | None:
        """Second gap-extension penalty [-E NUM2]; None = preset."""

    @dp_gap_extend2.setter
    def dp_gap_extend2(self, arg: int | None, /) -> None: ...

    @property
    def dp_zdrop(self) -> int | None:
        """Z-drop score [-z NUM1]; None = preset."""

    @dp_zdrop.setter
    def dp_zdrop(self, arg: int | None, /) -> None: ...

    @property
    def dp_zdrop_inv(self) -> int | None:
        """Inversion Z-drop score [-z NUM2]; None follows dp_zdrop."""

    @dp_zdrop_inv.setter
    def dp_zdrop_inv(self, arg: int | None, /) -> None: ...

    @property
    def dp_end_bonus(self) -> int | None:
        """Alignment end bonus [--end-bonus], >= -1; None = preset."""

    @dp_end_bonus.setter
    def dp_end_bonus(self, arg: int | None, /) -> None: ...

    @property
    def dp_min_score(self) -> int | None:
        """Minimal peak DP alignment score [-S / --min-dp-score]; None = preset."""

    @dp_min_score.setter
    def dp_min_score(self, arg: int | None, /) -> None: ...

    @property
    def rna_max_intron(self) -> int | None:
        """
        Maximum intron length [-G]; also sets dp_bw/dp_bw_long; splice only;
        None = preset.
        """

    @rna_max_intron.setter
    def rna_max_intron(self, arg: int | None, /) -> None: ...

    @property
    def rna_strand_mode(self) -> str | None:
        """
        Transcript strand [-u]: 'auto'/'b', 'forward'/'f', 'reverse'/'r', or
        'none'/'n'; splice only; None = preset.
        """

    @rna_strand_mode.setter
    def rna_strand_mode(self, arg: str | None, /) -> None: ...

    @property
    def rna_junction_bed(self) -> str | None:
        """Known-junction BED6/BED12 path [--junc-bed]; splice only; None = off."""

    @rna_junction_bed.setter
    def rna_junction_bed(self, arg: str | os.PathLike | None, /) -> None: ...

    @property
    def rna_junction_bonus(self) -> int | None:
        """
        Known-junction endpoint bonus [--junc-bonus], [0, 127]; splice only;
        None = preset.
        """

    @rna_junction_bonus.setter
    def rna_junction_bonus(self, arg: int | None, /) -> None: ...

    @property
    def vote_seed_spacing(self) -> int | None:
        """
        One vote seed per INT query bases, >= 128 per strand [--vote-spacing];
        0 = fixed 128; splice only; None = preset.
        """

    @vote_seed_spacing.setter
    def vote_seed_spacing(self, arg: int | None, /) -> None: ...

    @property
    def cs(self) -> str:
        """
        cs:Z difference string form [--cs]: 'none', 'short' or 'long'.
        Accepts None/False/True for 'none'/'none'/'short'.
        """

    @cs.setter
    def cs(self, value: bool | str | None) -> None: ...

    @property
    def emit_md(self) -> bool:
        """Emit the MD:Z difference string [--MD]."""

    @emit_md.setter
    def emit_md(self, arg: bool, /) -> None: ...

    @property
    def emit_eqx(self) -> bool:
        """Write =/X CIGAR operators instead of M [--eqx]."""

    @emit_eqx.setter
    def emit_eqx(self, arg: bool, /) -> None: ...

    def __eq__(self, arg: object, /) -> bool: ...

    def __repr__(self) -> str:
        """The preset, plus every field that differs from the struct default."""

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
        cs:Z difference string; "" unless Config.cs or map(cs=...) asks
        for it.
        """

    @property
    def MD(self) -> str:
        """
        MD:Z difference string; "" unless Config.emit_md or map(MD=True)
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
    A closed-syncmer seed index, with its reference embedded.

    An Index is reference-counted, so several Aligners can share one
    copy; Aligner.index returns the one an aligner uses.

        idx = fa.Index.load('ref.faix')       # a .faix written by the CLI
        idx = fa.Index.build_from_fasta('ref.fa', *fa.preset_seeding('lr:hq'), preset='lr:hq')

    k and syncmer_s are fixed when the index is built, and mapping always
    uses the index's pair.
    """

    @staticmethod
    def load(path: str | os.PathLike) -> Index:
        """Load a .faix seed index written by `flashalign index` or save()."""

    @staticmethod
    def build(sequences: Mapping[str, str] | Sequence[tuple[str, str]], k: int = 21, syncmer_s: int = 9, threads: int = 0, *, preset: str = '') -> Index:
        """
        Build an index from a {name: seq} mapping or [(name, seq), ...].

        Contigs are sorted by name as the CLI sorts them; empty sequences
        are skipped, and duplicate or empty contig names raise ValueError.
        """

    @staticmethod
    def build_from_fasta(path: str | os.PathLike, k: int = 21, syncmer_s: int = 9, threads: int = 0, *, preset: str = '') -> Index:
        """
        Build an index from a reference FASTA on disk.

        Plain, gzip or bgzf, or '-' for stdin, read with the CLI's reader.
        Pass *preset_seeding(name), preset=name for presets other than 'lr'.
        """

    @staticmethod
    def is_index_file(path: str | os.PathLike) -> bool:
        """
        Is this path a .faix seed index?

        Decided from the file header, not the name. False, never an
        exception, for '-', an unopenable path, or a non-.faix file.
        """

    def save(self, path: str | os.PathLike) -> None:
        """Write this index to `path` as a .faix."""

    def seq(self, name: str, start: int = 0, end: int = -1) -> str | None:
        """
        One slice of the embedded reference, or None for an unknown contig.

        Uppercase, with every non-ACGT base as 'N'. end=-1 means the
        contig end, clamped like mappy's Aligner.seq().
        """

    @property
    def k(self) -> int:
        """Seed k-mer length this index was built with."""

    @property
    def syncmer_s(self) -> int:
        """Closed-syncmer s this index was built with."""

    @property
    def has_reference(self) -> bool:
        """True when the index embeds its reference."""

    @property
    def memory_mb(self) -> float:
        """Memory held by the index, in megabytes."""

    @property
    def total_bp(self) -> int:
        """Total reference bases indexed."""

    @property
    def preset(self) -> str:
        """The preset name the .faix header records, or ''."""

    @property
    def seq_names(self) -> list[str]:
        """Contig names, in index order (sorted by name)."""

    @property
    def seq_lengths(self) -> list[int]:
        """Contig lengths in bases, in seq_names order."""

    @property
    def n_seq(self) -> int:
        """Number of contigs in the index."""

    def __repr__(self) -> str:
        """The seeding, the contig count, the size and any recorded preset."""

class Aligner:
    """
    An aligner over one reference, in the mappy manner.

        a = fa.Aligner('ref.fa', preset='lr:hq')   # or 'ref.faix', Index, or {name: seq}
        for h in a.map(read_seq):
            print(h.ctg, h.r_st, h.r_en, h.strand, h.mapq, h.cigar_str)

    `target` is a path (str or os.PathLike), an Index, a {name: seq}
    mapping, or a [(name, seq), ...] sequence. A path is judged by its
    content: a .faix is loaded, anything else is indexed as FASTA using
    Config.k / Config.syncmer_s when set, else the preset's seeding.

    `preset` defaults to the preset the .faix records, or 'lr' when it
    records none. An explicit preset wins over the index's.

    `config` replaces the preset-derived configuration; a `config` and a
    `preset` that disagree raise ValueError. If `threads` is 0, FASTA or
    in-memory index building uses `config.threads`.

    map(), map_batch(), and paf() are thread-safe and release the GIL.
    """

    def __init__(self, target: str | os.PathLike | Index | Mapping[str, str] | Sequence[tuple[str, str]], preset: str | None = None, *, threads: int = 0, config: Config | None = None) -> None:
        """Aligner(target, preset=None, *, threads=0, config=None)"""

    def map(self, seq: str, *, name: str | None = None, cs: bool | str | None = None, MD: bool | None = None) -> list[Hit]:
        """
        Align one read; returns [primary, *supplementary] or [] if unmapped.

        Pass `name` to seed equal-score tie-breaking identically to the CLI.
        Rival hypotheses stay on the primary's `.secondary` (unless best_n=0).
        cs and MD override Config.cs / Config.emit_md for this call.
        """

    def map_batch(self, seqs: Sequence[str], *, names: Sequence[str] | None = None, cs: bool | str | None = None, MD: bool | None = None) -> list[list[Hit]]:
        """
        Align many reads on `threads` workers; one inner list per read.

        Pass `names` (same length as `seqs`) for CLI-identical tie-breaking.
        """

    def paf(self, name: str, seq: str, *, cigar: bool | None = None, secondary: bool = False) -> str:
        """
        The CLI's PAF record(s) for one read, newline-terminated ('' if unmapped).

        cigar=None follows Config.full_read_cigar (giving `flashalign align -c`
        output when True and plain map-only PAF when False); an explicit cigar
        that contradicts Config.full_read_cigar raises ValueError.
        secondary=True also emits secondary rows (as --secondary=yes).
        """

    def seq(self, name: str, start: int = 0, end: int = -1) -> str | None:
        """A slice of the reference, or None for an unknown contig."""

    def reconfigure(self, config: Config) -> None:
        """
        Install a new configuration on this aligner.

        Explicit k or syncmer_s must match the index's; None inherits them.
        Thread-safe against concurrent map() calls.
        """

    @property
    def seq_names(self) -> list[str]:
        """Reference contig names, in index order."""

    @property
    def seq_lengths(self) -> list[int]:
        """Reference contig lengths, in seq_names order."""

    @property
    def n_seq(self) -> int:
        """Number of reference contigs."""

    @property
    def k(self) -> int:
        """Seed k-mer length, which is always the index's."""

    @property
    def s(self) -> int:
        """Closed-syncmer s, which is always the index's."""

    @property
    def preset(self) -> str:
        """The preset this aligner resolved its configuration from."""

    @property
    def config(self) -> Config:
        """A copy of the resolved configuration in force."""

    @property
    def index(self) -> Index:
        """The reference-counted Index this aligner maps against."""

    def __bool__(self) -> bool:
        """
        Always True: a failed construction raises instead of returning a falsy object.
        """

    def __repr__(self) -> str:
        """The preset, seeding, contig count and thread count."""

class FastxReader:
    """
    A thread-safe context-managed iterator over one FASTA/FASTQ file.

    Made by fastx_read(); yields (name, seq, qual) tuples, or
    (name, seq, qual, comment) with read_comment=True. Reads plain, gzip
    and bgzf files (multi-member gzip included) and '-' for stdin;
    refuses BAM, CRAM and SAM text. Sequences are uppercased.
    """

    def __iter__(self) -> FastxReader:
        """The reader is its own iterator."""

    def __enter__(self) -> FastxReader:
        """Enter a `with` block; closes the file on exit."""

    def __exit__(self, exc_type: object | None = None, exc_val: object | None = None, exc_tb: object | None = None) -> None:
        """Close the underlying file on exiting a `with` block."""

    def close(self) -> None:
        """Close the underlying file handle immediately (idempotent)."""

    @property
    def closed(self) -> bool:
        """True once close() has been called."""

    def __next__(self) -> tuple[str, str, str | None] | tuple[str, str, str | None, str | None]:
        """
        The next record, or StopIteration at end of file.

        The GIL is released around each read. `qual` is None for FASTA,
        and `comment` is None when the header carries none.
        """

def fastx_read(path: str | os.PathLike, read_comment: bool = False) -> FastxReader:
    """
    Iterate one FASTA/FASTQ file: (name, seq, qual) per record.

        with fa.fastx_read('reads.fq.gz') as reader:
            for name, seq, qual in reader:
                ...

    `qual` is None for FASTA. read_comment=True yields four-tuples
    (name, seq, qual, comment). Plain, gzip and bgzf are read, and
    path='-' reads stdin; BAM, CRAM and SAM text raise RuntimeError.
    Unopenable paths raise FileNotFoundError / OSError.
    """

def revcomp(seq: str) -> str:
    """
    Reverse complement, as mappy's revcomp().

    IUPAC codes are complemented (R<->Y, K<->M, B<->V, D<->H; S, W
    and N map to themselves), case is kept, U becomes A, and any
    other character is kept as is, in reversed position.
    """

def preset_seeding(preset: str) -> tuple[int, int]:
    """
    The (k, syncmer_s) a preset builds its index with.

        fa.Index.build_from_fasta('ref.fa', *fa.preset_seeding('lr:hq'))

    Mapping always uses the index's own seeding, so an index built with
    Index.build_from_fasta for a preset other than 'lr' needs this pair.
    Raises ValueError for an unknown or unsupported preset.
    """
