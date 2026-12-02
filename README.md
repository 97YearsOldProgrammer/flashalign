# FlashAlign

FlashAlign is a fast long-read DNA and spliced RNA aligner for PacBio and Oxford Nanopore sequencing.

[![GitHub Downloads](https://img.shields.io/github/downloads/97YearsOldProgrammer/flashalign/total.svg?style=social&logo=github&label=Download)](https://github.com/97YearsOldProgrammer/flashalign/releases)
[![Bioconda](https://img.shields.io/conda/vn/bioconda/flashalign.svg?label=bioconda)](https://anaconda.org/bioconda/flashalign)
[![Bioconda downloads](https://img.shields.io/conda/dn/bioconda/flashalign.svg?label=bioconda%20downloads)](https://anaconda.org/bioconda/flashalign)
[![PyPI](https://img.shields.io/pypi/v/flashalign.svg?style=flat)](https://pypi.org/project/flashalign/)
[![bioRxiv](https://img.shields.io/badge/bioRxiv-10.64898%2F2026.11.28.769908-b31b1b.svg)](https://doi.org/10.64898/2026.11.28.769908)
[![License](https://img.shields.io/github/license/97YearsOldProgrammer/flashalign.svg)](https://github.com/97YearsOldProgrammer/flashalign/blob/main/LICENSE)

## Introduction

FlashAlign aligns long genomic DNA reads, spliced RNA transcripts and assembled contigs against a reference genome, and finds overlaps between long reads. It supports PacBio HiFi, Oxford Nanopore and ultra-long Nanopore genomic reads, as well as PacBio Iso-Seq, Kinnex, Nanopore cDNA and Nanopore direct RNA data.

For long genomic reads, FlashAlign runs around twice as fast as minimap2 in lower peak memory. It is more accurate on simulated long reads and produces alignments ready for downstream structural variant calling and genome analysis. For spliced long RNA reads, FlashAlign runs at the same or higher speed than minimap2 while improving mapping and junction accuracy. Full methods and evaluations appear in the [bioRxiv preprint](https://doi.org/10.64898/2026.11.28.769908).

FlashAlign works directly on raw long-read runs without length filtering or read trimming. Short fragments present in a long-read DNA or RNA dataset are still aligned rather than refused. For dedicated short-read or paired-end libraries, use [minibwa](https://github.com/lh3/minibwa), [bwa-mem2](https://github.com/bwa-mem2/bwa-mem2) or [minimap2](https://github.com/lh3/minimap2).

## Installation

FlashAlign requires an x86-64 CPU with SSE4.1 or an ARM64 CPU with NEON.

For Linux x86-64 with glibc 2.17 or newer, download the standalone binary from the [releases page](https://github.com/97YearsOldProgrammer/flashalign/releases). The archive contains `flashalign` and `flashalign.1`, which you can copy onto your `PATH` and `MANPATH`:

```sh
curl -L https://github.com/97YearsOldProgrammer/flashalign/releases/download/v0.5.1/flashalign-0.5.1_x64-linux.tar.bz2 | tar -jxvf -
./flashalign-0.5.1_x64-linux/flashalign version
```

On Linux and macOS, install the command-line tool from [Bioconda](https://anaconda.org/bioconda/flashalign):

```sh
conda install -c conda-forge -c bioconda flashalign
```

Install the Python library from [PyPI](https://pypi.org/project/flashalign/) on Python 3.12 or newer. Prebuilt wheels cover Linux (x86-64 and ARM64) and macOS (Apple silicon). The wheel provides the Python module only and does not install the `flashalign` command:

```sh
pip install flashalign
```

Building from source requires CMake 3.18 or newer, C and C++17 compilers, and zlib 1.2.9 or newer development files:

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --target flashalign -j
```

This builds `build/flashalign` on both x86-64 and ARM64. Run `cmake --install build --prefix /usr/local` to install the binary, manual page and C++ library.

## General usage

By default, `flashalign align` uses the `lr` preset and writes approximate mappings in PAF to standard output. Without base-level alignment, PAF records omit CIGAR strings and report approximate coordinates:

```sh
flashalign align ref.fa reads.fq > approx.paf
```

Pass `-c` to compute base-level alignments and write CIGAR strings in the PAF `cg` tag, or `-a` to output SAM:

```sh
flashalign align -c ref.fa reads.fq > aln.paf
flashalign align -a ref.fa reads.fq > aln.sam
```

Passing a FASTA reference builds an index in memory each time. To reuse the index across jobs, write a `.faix` file once with `flashalign index`, optionally adding an output path:

```sh
flashalign index -x lr:hq ref.fa                     # writes ref.fa.faix
flashalign align -a ref.fa.faix reads.fq > aln.sam
```

The `.faix` file stores the preset used to build it. `flashalign align` maps under that preset unless `-x` overrides it. Seeding and splitting options (`-k`, `-s` and `-I`) are fixed when indexing and cannot change at alignment time.

By default, `flashalign align` uses all hardware threads minus two (`all-2`), leaving two cores for input and output. `flashalign index` uses all available threads. Pass `-t INT` on shared cluster nodes to cap CPU usage. Large gzip, BGZF and BAM inputs decompress in parallel within the `-t` budget.

## Use cases

Choose a preset with `-x` to configure seeding, chaining and alignment for your data. Any option placed after `-x` overrides the preset setting. When `-x` is omitted and no `.faix` preset is present, `lr` is used.

| Data type or task | Preset | Typical command |
|---|---|---|
| PacBio HiFi genomic reads | `lr:hq` | `flashalign align -ax lr:hq ref.fa hifi.fq.gz > aln.sam` |
| Oxford Nanopore genomic reads | `lr` | `flashalign align -ax lr ref.fa ont.fq.gz > aln.sam` |
| Ultra-long Nanopore genomic reads | `lr` | `flashalign align -ax lr ref.fa ul.fq.gz > aln.sam` |
| PacBio Iso-Seq and Kinnex RNA | `splice:hq` | `flashalign align -ax splice:hq -u f ref.fa isoseq.fq.gz > aln.sam` |
| Oxford Nanopore cDNA reads | `splice` | `flashalign align -ax splice ref.fa cdna.fq.gz > aln.sam` |
| Oxford Nanopore direct RNA | `splice` (`-k 14`) | `flashalign index -x splice -k 14 ref.fa ref.k14.faix && flashalign align -ax splice -u f ref.k14.faix drna.fq.gz > aln.sam` |
| Spliced RNA with gene annotation | `splice` / `splice:hq` | `flashalign align -ax splice --junc-bed anno.bed ref.fa cdna.fq.gz > aln.sam` |
| Assembly-to-reference alignment | `asm5` | `flashalign align -cx asm5 ref.fa asm.fa > aln.paf` |
| Long-read all-vs-all overlap | `ava-ont`, `ava-hifi` | `flashalign align -x ava-ont reads.fq reads.fq > ovlp.paf` |

### Genomic DNA reads

FlashAlign was developed for modern R10-era Nanopore and HiFi sequencing, so `lr` targets Oxford Nanopore genomic reads while `lr:hq` targets the higher accuracy of PacBio HiFi reads (<1% error, corresponding to minimap2's `map-hifi`). Build separate `.faix` files for `lr` and `lr:hq`, because the two presets index different seed parameters.

Use the same `lr` preset and index for ultra-long Nanopore reads without extra bandwidth or gap flags. Both genomic presets accept multiple FASTA, FASTQ or BAM files in one command.

### Spliced RNA reads

Use `splice:hq` for accurate full-length transcripts from PacBio Iso-Seq or Kinnex libraries. Add `-u f` when reads already match the forward transcript strand, limiting splice search to that strand.

Use `splice` for Nanopore PCR-cDNA or unstranded cDNA reads. Its default `-u b` checks both strands to infer transcript orientation and records the result in the `ts` tag. Both `splice` and `splice:hq` build the same seed index, so one `.faix` file serves either preset when `-x` is passed to `align`.

For Nanopore direct RNA reads, build a `splice` index with `-k 14` and map with `-u f`. Shorter seeds recover more splice junctions in noisy direct RNA reads, especially across short first and last exons. Raise `-G NUM` when target genes contain unusually long introns.

Pass `--junc-bed FILE` with `splice` or `splice:hq` to favor known splice donors and acceptors during base-level alignment. Convert GTF or GFF3 files to 12-column BED with `paftools.js gff2bed anno.gtf > anno.bed`, or provide 6-column intron BED with strand.

### Assembly-to-reference alignment

Use `asm5` for intra-species assemblies within about 0.1% sequence divergence, or switch scoring to `asm10` (~1%) or `asm20` (several percent) for more diverged genomes. All three presets share one seed index and can also map against an existing `.faix` index; add `-c`, `--cs` or `-a` when CIGAR strings are needed.

### Long-read overlap

Use `ava-ont` for Nanopore all-vs-all read overlaps and `ava-hifi` for HiFi read overlaps. Overlap presets require unique read names, refuse `-a` and `-c`, and print each pair once unless `--dual=yes` is given. Large read sets mapped repeatedly can be indexed first with `flashalign index -x ava-ont reads.fq reads.faix`, adding `-I` when memory is tight.

## Input and output

Query inputs may be plain, gzip or BGZF FASTA or FASTQ files, or BAM given as a regular file. Several query files may follow the reference. `-` reads FASTA or FASTQ from standard input on a single-part index, while SAM text and CRAM inputs are refused.

When reading BAM and writing SAM, FlashAlign preserves each read's tags and merges input `@RG` and `@PG` header lines. Hard-clipped supplementary records omit full-read per-base tags such as `MM` and `ML`, so carried tags never disagree with a clipped sequence. For FASTA or FASTQ inputs, pass `-R '@RG\tID:id\tSM:sample'` to add a read group or `-y` to copy header comments.

`-o FILE` writes alignments to a file instead of standard output. For sorted BAM, emit SAM with `-a` and pipe to `samtools`. Add `--eqx -Y` to write `=`/`X` CIGAR operators and soft-clip supplementary records, keeping `MM`/`ML` methylation tags on split reads and satisfying PacBio tools:

```sh
flashalign align -ax lr:hq ref.fa hifi.fq.gz | samtools sort -o aln.bam
flashalign align -ax lr:hq --eqx -Y ref.fa reads.bam | samtools sort -o aln.bam
```

Unmapped reads appear in SAM unless `--sam-hit-only` is set, and in PAF only with `--paf-no-hit`. Secondary alignments are omitted unless `--secondary=yes` is given. `--cs` and `--MD` add difference tags, and indels are left-aligned in repeats. PAF columns and SAM/PAF tags are listed under [OUTPUT FORMAT](https://97yearsoldprogrammer.github.io/flashalign/#OUTPUT_FORMAT) in the manual.

Compared with minimap2, FlashAlign defaults to `--secondary=no`, adds `md` and `XA`, and omits `dv`, `rl` and `zd`. Furthermore, `cm` counts syncmer anchors, `s2` reports the secondary score weighed for mapping quality, and PAF without `-c` writes `AS`.

## Multi-part index

`-I NUM` caps the reference bases stored in each index part. Larger genomes split across whole contigs into a multi-part `.faix` file, and `align` maps the reads against one part at a time:

```sh
flashalign index -I 4G ref.fa
flashalign align -a ref.fa.faix reads.fq > aln.sam
```

Because parts are mapped independently, a read may receive a primary record in multiple parts and mapping quality is uncalibrated. Standard input (`-`) is refused with `-I` and multi-part indexes.

## Algorithm overview

Minimap2 runs two-pass chaining across all seed hits, using a first pass to filter out noisy anchors and a second pass to refine the chains. FlashAlign instead locates each read with a *vote*, a sparse seed sample across the read, before running one exact chaining pass on genomic reads.

1. **Index closed syncmers.** Extract *closed syncmers*, *k*-mers whose smallest *s*-mer sits at either end, and index their reference positions in a hash table.

2. **Vote across diagonal bins.** Each sampled query seed adds support to the *diagonal bins*, fixed-width intervals of reference-minus-query offset, of its hits.

3. **Select peaks and candidates.** Supported bins after neighbor folding become *peaks*, summarized by median diagonal. Top peaks not overshadowed on the same query region become *candidates*, the loci kept for chaining.

4. **Chain runs locally.** Binary search fetches syncmer hits in each candidate's span and merges overlapping same-diagonal anchors into *runs*, maximal exact matches on one diagonal. Genomic reads chain runs in one exact pass, linearly or through a 2-d tree in repeats. Spliced presets group peaks into exon loci before intron-aware chaining, and assembly presets chain twice.

5. **Select mappings and align bases.** Following minimap2, chains are classified into primary, supplementary and secondary mappings (incorporating vote support into mapping quality), and with `-a` or `-c` intervals between anchors and at read ends are aligned by SIMD dynamic programming with Z-drop after an ungapped check on same-diagonal intervals.

## Getting help

The [online manual](https://97yearsoldprogrammer.github.io/flashalign/) documents every command-line option, preset, output tag and exit code. It renders [`flashalign.1`](https://github.com/97YearsOldProgrammer/flashalign/blob/main/flashalign.1), which can also be read locally with `man ./flashalign.1`. Run `flashalign align --help` or `flashalign index --help` to list common options. Run `flashalign version` to print the installed release, or pass `--stats` to `align` for a run summary. Report bugs and ask questions on the [GitHub issue page](https://github.com/97YearsOldProgrammer/flashalign/issues).

## Citing FlashAlign

Please cite the preprint when using FlashAlign in published work:

> Chen, G. and Korf, I. (2026). FlashAlign: Faster Long-Read Alignment with Better Chaining. *bioRxiv*, [doi:10.64898/2026.11.28.769908](https://doi.org/10.64898/2026.11.28.769908).

To cite the software archive, use Zenodo: [doi:10.5281/zenodo.22985251](https://doi.org/10.5281/zenodo.22985251).

## Developers' guide

FlashAlign builds a shared C++17 library alongside the command-line executable. Public headers live in [`include/flashalign/`](https://github.com/97YearsOldProgrammer/flashalign/tree/main/include/flashalign). Running `cmake --install` exports the `FlashAlign::flashalign` target for `find_package(FlashAlign)`.

The Python package `flashalign` wraps the same library for CPython 3.12 or newer and does not install the `flashalign` executable:

```sh
pip install flashalign
python demo.py ref.fa reads.fq
```

Load a FASTA reference or `.faix` file once with `flashalign.Aligner` or `flashalign.Index`, then map sequences with `Aligner.map`. `flashalign.fastx_read` streams plain or compressed FASTA and FASTQ records. [`demo.py`](https://github.com/97YearsOldProgrammer/flashalign/blob/main/demo.py) shows a complete script. Full API signatures and docstrings appear in `help(flashalign.Aligner)` and [`python/flashalign/_flashalign.pyi`](https://github.com/97YearsOldProgrammer/flashalign/blob/main/python/flashalign/_flashalign.pyi). Both APIs support the genomic, spliced and assembly presets, and refuse `ava-ont` and `ava-hifi`.

## Limitations

- FlashAlign has no dedicated short-read or paired-end mode. Short fragments in a long-read DNA or RNA run are still aligned. Dedicated short-read libraries should use minibwa, bwa-mem2 or minimap2.
- FlashAlign requires x86-64 CPUs with SSE4.1 or ARM64 CPUs with NEON, and provides no scalar build.
- No single reference sequence may exceed 2,147,483,647 bp, although total reference length across contigs has no such limit.

## License

FlashAlign is released under the MIT License in [`LICENSE`](https://github.com/97YearsOldProgrammer/flashalign/blob/main/LICENSE). Third-party notices are in [`THIRD_PARTY_NOTICES.md`](https://github.com/97YearsOldProgrammer/flashalign/blob/main/THIRD_PARTY_NOTICES.md).
