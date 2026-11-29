# TollerTR 0.1.0rc1

TollerTR is an optimized, multi-process, ARM64 and x86_64 flavor of Tandem
Repeats Finder (`Benson-Genomics-Lab/TRF v4.09.1`, commit
`8c4af0f32ca1da631d7b8ac1da35486d7a122e23`), licensed under the GNU Affero
General Public License v3.0 or later (`AGPL-3.0-or-later`).

## Key Features

- **100% TRF v4.09.1 CLI and output parity**: Preserves all positional
  parameters, options (`-m`, `-f`, `-d`, `-h`, `-r`, `-l`, `-ngs`, `-u`, `-v`,
  `-` stdin), output formats (`.dat`, `-ngs`, `.mask`, `.html`), and exit code
  conventions (`0` in `-ngs`, sequence count in non-`-ngs` modes) with 0 byte
  diffs against stock TRF v4.09.1.
- **Deterministic multi-contig parallelism (`-T <n>` / `--threads <n>`)**:
  Dispatches contigs across a persistent `fork()` worker pool with isolated
  global state per worker and reorders `.dat`, `-ngs`, `.mask`, and HTML
  summary output in exact canonical input contig order.
- **On-demand DP matrix and exact inner-loop optimizations**: Replaces TRF's
  upfront full-length `S` and `AlignPair` allocations with chunked on-demand
  growth and stack-local scratch rows for non-traceback passes, reducing single-
  worker RAM by over 14x while accelerating single-thread narrowband DP and
  tuple scanning.
- **Native `libdeflate` `.fa.gz` / BGZF input**: Reads plain FASTA, single-
  member gzip, and multi-member BGZF files (and gzipped `stdin`) directly, with
  a clean `zlib` fallback (`USE_LIBDEFLATE=0`).
- **Advisory `--memory-budget <SIZE>`**: Caps effective concurrent workers and
  maximum per-worker DP wrap length (for example `--memory-budget 256M`).

## Building (Zero Autoconf)

```sh
make                         # auto-detects libdeflate, falls back to zlib
make USE_LIBDEFLATE=0        # force zlib fallback
make USE_LIBDEFLATE=0 USE_ZLIB=0  # plain FASTA only
```

## Usage

```sh
# Multi-contig -ngs streaming on 8 workers (plain or .fa.gz input)
./tollertr genome.fa.gz 2 7 7 80 10 50 500 -h -ngs -T 8 > repeats.ngs

# Data file + masked FASTA with Advisory 256M memory budget
./tollertr genome.fa 2 7 7 80 10 50 500 -d -h -m -T 4 --memory-budget 256M
```

## Upstream Attribution and License

TollerTR is derived from Tandem Repeats Finder (TRF) v4.09.1:
- Original author: Dr. Gary Benson, Program in Bioinformatics, Boston University
- Upstream repository: https://github.com/Benson-Genomics-Lab/TRF
- Original publication: G. Benson, "Tandem repeats finder: a program to analyze
  DNA sequences", Nucleic Acids Research (1999), Vol. 27, No. 2, pp. 573-580.
- License: GNU Affero General Public License v3.0 or later (see `COPYING`,
  `LICENSE`, and `THIRD_PARTY_NOTICES.md`).
