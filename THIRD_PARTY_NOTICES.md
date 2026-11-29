# Third-Party Notices for TollerTR 0.1.0rc1

TollerTR 0.1.0rc1 is licensed under the GNU Affero General Public License
version 3 or later (`AGPL-3.0-or-later`), preserving the copyleft license and
copyright notices of upstream `Benson-Genomics-Lab/TRF v4.09.1` verbatim in
`COPYING` and `LICENSE`.

## Upstream C Codebase

| Component | Version / Pin | Upstream Commit SHA | Copyright | License |
| :--- | :--- | :--- | :--- | :--- |
| `Benson-Genomics-Lab/TRF` | `v4.09.1` (June 2020) | `8c4af0f32ca1da631d7b8ac1da35486d7a122e23` | Copyright (C) 1999-2020 Gary Benson, Program in Bioinformatics, Boston University | AGPL-3.0-or-later |

## Linked System and Compression Libraries

All optional and runtime libraries linked by `tollertr` are strictly compatible
with `AGPL-3.0`:

| Library | License | Compatibility with AGPL-3.0 | Role in TollerTR |
| :--- | :--- | :--- | :--- |
| `libdeflate` | MIT | AGPL-3.0 compatible | Fast native single-member gzip and multi-member BGZF `.fa.gz` input decompression (default when detected) |
| `zlib` | Zlib License | AGPL-3.0 compatible | Clean fallback `.fa.gz` input decompression when built with `USE_LIBDEFLATE=0` |
| Standard C Math (`libm`) | OS runtime | System library exception | Mathematical functions (`sqrt`, `ceil`, `floor`, `log`) |
| POSIX C Runtime (`libc`) | OS runtime | System library exception | Process isolation (`fork`, `pipe`, `poll`, `waitpid`) for deterministic multi-contig execution |

## Modification Notice (AGPL-3.0 Section 5(a))

TollerTR 0.1.0rc1 (2026) modifies upstream Tandem Repeats Finder v4.09.1 to add:
- A portable zero-autoconf `Makefile` targeting Apple Clang and GCC 14 across
  macOS ARM64, Linux ARM64, and Linux x86_64 with strict C11 warning cleanups.
- Deterministic multi-process multi-contig execution (`-T <threads>` /
  `--threads <threads>`) using a persistent `fork()` worker pool with isolated
  process state and strict canonical input-order merging of `.dat`, `-ngs`,
  `.mask`, and HTML summary outputs.
- Native `libdeflate` `.fa.gz` and BGZF input decompression on files and
  `stdin` (with `zlib` and plain-only fallbacks).
- Advisory `--memory-budget <SIZE>` planning capping concurrent worker count
  and maximum per-worker wraparound DP rows.
- Exact on-demand chunked DP matrix (`S`, `Bandcenter`) and `AlignPair`
  allocation, stack-local scratch rows for non-traceback DP passes,
  aliasing-free scalar DP inner loops, lookup-table ACGT checks, bitmask tuple
  hashing, and buffered `.dat`/`-ngs`/`.mask` output serialization preserving
  0-diff parity with stock TRF v4.09.1.
