#!/usr/bin/env python3
"""Differential byte-for-byte parity test suite: stock TRF v4.09.1 vs TollerTR 0.1.0rc1."""

from __future__ import annotations

import argparse
import gzip
import random
import subprocess
import sys
import tempfile
from pathlib import Path


def rand_dna(rng: random.Random, length: int, gc: float) -> list[str]:
    p_gc = gc / 2.0
    p_at = (1.0 - gc) / 2.0
    c1 = p_at
    c2 = c1 + p_gc
    c3 = c2 + p_gc
    out: list[str] = []
    for _ in range(length):
        r = rng.random()
        if r < c1:
            out.append("A")
        elif r < c2:
            out.append("C")
        elif r < c3:
            out.append("G")
        else:
            out.append("T")
    return out


def make_tandem_array(
    rng: random.Random,
    period: int,
    copies: float,
    mut_rate: float,
    indel_rate: float,
    gc: float,
) -> str:
    motif = "".join(rand_dna(rng, period, gc))
    full_copies = int(copies)
    rem = int(round((copies - full_copies) * period))
    raw = motif * full_copies + motif[:rem]
    bases = ("A", "C", "G", "T")
    out: list[str] = []
    for ch in raw:
        r = rng.random()
        if r < indel_rate * 0.5:
            continue
        if r < indel_rate:
            out.append(rng.choice(bases))
            out.append(ch)
        elif r < indel_rate + mut_rate:
            out.append(rng.choice([b for b in bases if b != ch]))
        else:
            out.append(ch)
    return "".join(out)


def wrap_fasta(seq: str, width: int = 80) -> str:
    return "\n".join(seq[i : i + width] for i in range(0, len(seq), width))


def build_synthetic_fixtures(tmp: Path) -> dict[str, Path]:
    rng = random.Random(20261129)
    specs = [
        (2, 6, 10.0, 24.0, 0.05, 0.01),
        (7, 30, 5.0, 12.0, 0.09, 0.02),
        (31, 100, 3.5, 8.5, 0.12, 0.02),
        (101, 250, 3.0, 6.5, 0.13, 0.02),
    ]

    multi_records: list[tuple[str, str]] = []
    for c_idx in range(12):
        name = f"ci_contig_{c_idx + 1:02d}"
        clen = 50_000
        gc = 0.40 + 0.20 * (c_idx / 11.0)
        seq = rand_dna(rng, clen, gc)

        # Last contig has zero planted repeats to test empty-hit contig handling
        if c_idx == 11:
            multi_records.append((name, "".join(seq)))
            continue

        cursor = 0
        if c_idx == 0:
            arr = make_tandem_array(rng, 10, 8.0, 0.02, 0.0, gc)
            seq[0 : len(arr)] = list(arr)
            cursor = len(arr) + 1200
        else:
            cursor = rng.randint(500, 1600)

        slot_idx = 0
        while cursor < clen - 2600:
            pmin, pmax, cmin, cmax, mmax, imax = specs[slot_idx % len(specs)]
            slot_idx += 1
            arr = make_tandem_array(
                rng,
                rng.randint(pmin, pmax),
                rng.uniform(cmin, cmax),
                rng.uniform(0.0, mmax),
                rng.uniform(0.0, imax),
                gc,
            )
            if cursor + len(arr) >= clen - 1500:
                break
            seq[cursor : cursor + len(arr)] = list(arr)
            cursor += max(len(arr) + 400, 3200)

        if c_idx == 0:
            arr = make_tandem_array(rng, 14, 7.0, 0.01, 0.0, gc)
            seq[clen - len(arr) : clen] = list(arr)
        if c_idx == 2:
            seq[25_000:25_080] = ["N"] * 80
        if c_idx == 3:
            for i in range(0, clen // 2):
                seq[i] = seq[i].lower()

        multi_records.append((name, "".join(seq)))

    multi_fa = tmp / "synth_multi.fa"
    with multi_fa.open("w", encoding="ascii", newline="\n") as fh:
        for name, s in multi_records:
            fh.write(f">{name}\n{wrap_fasta(s)}\n")

    multi_bytes = multi_fa.read_bytes()
    multi_gz = tmp / "synth_multi.fa.gz"
    with gzip.open(multi_gz, "wb", compresslevel=6) as gz:
        gz.write(multi_bytes)

    # Multi-member concatenated gzip (BGZF-style framing)
    multi_bgzf = tmp / "synth_multi.bgzf.fa.gz"
    with multi_bgzf.open("wb") as fh:
        chunk_sz = 65536
        for off in range(0, len(multi_bytes), chunk_sz):
            fh.write(gzip.compress(multi_bytes[off : off + chunk_sz], compresslevel=5))

    single_fa = tmp / "synth_single.fa"
    single_fa.write_text(f">{multi_records[0][0]}\n{wrap_fasta(multi_records[0][1])}\n", encoding="ascii")
    single_gz = tmp / "synth_single.fa.gz"
    with gzip.open(single_gz, "wb", compresslevel=6) as gz:
        gz.write(single_fa.read_bytes())

    return {
        "multi_fa": multi_fa,
        "multi_gz": multi_gz,
        "multi_bgzf": multi_bgzf,
        "single_fa": single_fa,
        "single_gz": single_gz,
    }


def run_cmd(
    cmd: list[str],
    cwd: Path,
    stdin_bytes: bytes | None = None,
) -> subprocess.CompletedProcess[bytes]:
    return subprocess.run(
        cmd,
        cwd=str(cwd),
        input=stdin_bytes,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
    )


def assert_bytes_equal(label: str, expected: bytes, actual: bytes) -> None:
    if expected != actual:
        exp_lines = expected.decode("utf-8", errors="replace").splitlines()
        act_lines = actual.decode("utf-8", errors="replace").splitlines()
        diff_info = f"expected {len(expected)} bytes ({len(exp_lines)} lines), got {len(actual)} bytes ({len(act_lines)} lines)"
        for idx, (e, a) in enumerate(zip(exp_lines, act_lines), 1):
            if e != a:
                diff_info += f"\n  first diff line {idx}:\n    EXP: {e[:160]}\n    ACT: {a[:160]}"
                break
        raise AssertionError(f"PARITY MISMATCH in {label}: {diff_info}")


def validate_ngs_and_mask(ngs_text: str, mask_text: str, fa_path: Path, minscore: int, maxperiod: int) -> dict:
    # Load original contig lengths
    lengths: dict[str, int] = {}
    cur_name: str | None = None
    cur_len = 0
    for line in fa_path.read_text(encoding="ascii").splitlines():
        if line.startswith(">"):
            if cur_name is not None:
                lengths[cur_name] = cur_len
            cur_name = line[1:].strip()
            cur_len = 0
        else:
            cur_len += sum(1 for ch in line if ch.isalpha())
    if cur_name is not None:
        lengths[cur_name] = cur_len

    # Parse masked sequences
    masked: dict[str, str] = {}
    m_name: str | None = None
    m_chunks: list[str] = []
    for line in mask_text.splitlines():
        if line.startswith(">"):
            if m_name is not None:
                masked[m_name] = "".join(m_chunks)
            m_name = line[1:].strip()
            m_chunks = []
        elif line.strip():
            m_chunks.append(line.strip())
    if m_name is not None:
        masked[m_name] = "".join(m_chunks)

    # Parse -ngs records
    cur_seq = None
    total = 0
    micro = 0
    mini = 0
    macro = 0
    saw_left_edge = False
    saw_right_edge = False
    for raw in ngs_text.splitlines():
        if not raw.strip():
            continue
        if raw.startswith("@"):
            cur_seq = raw[1:].strip()
            assert cur_seq in lengths, f"Unknown contig {cur_seq}"
            continue
        cols = raw.split()
        assert len(cols) == 17, f"Expected 17 columns in -ngs record, got {len(cols)}: {raw[:120]}"
        first = int(cols[0])
        last = int(cols[1])
        period = int(cols[2])
        score = int(cols[7])
        seq_len = lengths[cur_seq]  # type: ignore[index]
        assert 1 <= first <= last <= seq_len, f"Bad coordinates {first}..{last} for {cur_seq} (len {seq_len})"
        assert 1 <= period <= maxperiod, f"Bad period {period} > {maxperiod}"
        assert score >= minscore, f"Score {score} < {minscore}"
        assert len(cols[14]) == (last - first + 1), "Repeat sequence length mismatch"
        if first == 1:
            assert cols[15] == ".", f"Expected '.' left flank at start, got {cols[15]}"
            saw_left_edge = True
        if last == seq_len:
            assert cols[16] == ".", f"Expected '.' right flank at end, got {cols[16]}"
            saw_right_edge = True
        # Check masked bases are 'N'
        mseq = masked[cur_seq]  # type: ignore[index]
        assert mseq[first - 1 : last] == "N" * (last - first + 1), f"Unmasked repeat {cur_seq}:{first}-{last}"

        total += 1
        if period <= 6:
            micro += 1
        elif period <= 100:
            mini += 1
        else:
            macro += 1

    return {
        "total": total,
        "micro": micro,
        "mini": mini,
        "macro": macro,
        "saw_left_edge": saw_left_edge,
        "saw_right_edge": saw_right_edge,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Differential byte-for-byte parity tests for TollerTR.")
    parser.add_argument("--stock", type=Path, required=True, help="Path to stock TRF v4.09.1 binary")
    parser.add_argument("--tollertr", type=Path, required=True, help="Path to TollerTR binary")
    parser.add_argument(
        "--extra-fa",
        action="append",
        default=[],
        help="Optional extra FASTA path (format: PATH or PATH:MINSCORE) to verify parity on",
    )
    args = parser.parse_args()

    stock = args.stock.resolve()
    toller = args.tollertr.resolve()
    checks = 0
    trf_params = ["2", "7", "7", "80", "10", "50", "500"]
    param_str = ".".join(trf_params)

    def record_ok(label: str) -> None:
        nonlocal checks
        checks += 1
        print(f"  [PASS #{checks:02d}] {label}")

    with tempfile.TemporaryDirectory(prefix="tollertr_parity_") as td_str:
        tmp = Path(td_str)
        fx = build_synthetic_fixtures(tmp)

        # ------------------------------------------------------------------
        # 1. Single-contig parity (-ngs, -d -h, -m, -r, HTML + -f, .fa.gz)
        # ------------------------------------------------------------------
        sdir = tmp / "s_single"
        tdir = tmp / "t_single"
        sdir.mkdir()
        tdir.mkdir()

        # 1a. -h -ngs
        sr = run_cmd([str(stock), str(fx["single_fa"]), *trf_params, "-h", "-ngs"], sdir)
        assert sr.returncode == 0, f"stock single -ngs failed: rc={sr.returncode}"
        for label, fa_in, extra in [
            ("single -h -ngs -T 1", fx["single_fa"], ["-T", "1"]),
            ("single -h -ngs -T 4", fx["single_fa"], ["-T", "4"]),
            ("single -h -ngs .fa.gz", fx["single_gz"], ["-T", "1"]),
            ("single -h -ngs --memory-budget 256M", fx["single_fa"], ["--memory-budget", "256M"]),
        ]:
            tr = run_cmd([str(toller), str(fa_in), *trf_params, "-h", "-ngs", *extra], tdir)
            assert tr.returncode == sr.returncode, f"{label}: rc {tr.returncode} != {sr.returncode}"
            assert_bytes_equal(label, sr.stdout, tr.stdout)
            record_ok(label)

        # 1b. -d -h -m (single contig -> exit code 1)
        sr = run_cmd([str(stock), str(fx["single_fa"]), *trf_params, "-d", "-h", "-m"], sdir)
        assert sr.returncode == 1, f"stock single -d -h -m rc={sr.returncode}"
        s_dat = (sdir / f"{fx['single_fa'].name}.{param_str}.dat").read_bytes()
        s_mask = (sdir / f"{fx['single_fa'].name}.{param_str}.mask").read_bytes()

        tr = run_cmd([str(toller), str(fx["single_fa"]), *trf_params, "-d", "-h", "-m", "-T", "4"], tdir)
        assert tr.returncode == sr.returncode, f"single -d -h -m rc {tr.returncode} != {sr.returncode}"
        assert_bytes_equal("single -d -h -m .dat", s_dat, (tdir / f"{fx['single_fa'].name}.{param_str}.dat").read_bytes())
        assert_bytes_equal("single -d -h -m .mask", s_mask, (tdir / f"{fx['single_fa'].name}.{param_str}.mask").read_bytes())
        record_ok("single -d -h -m (.dat + .mask + rc=1)")

        # 1c. -d -h -r (no redundancy elimination)
        sr_r = run_cmd([str(stock), str(fx["single_fa"]), *trf_params, "-d", "-h", "-r"], sdir)
        tr_r = run_cmd([str(toller), str(fx["single_fa"]), *trf_params, "-d", "-h", "-r"], tdir)
        assert tr_r.returncode == sr_r.returncode == 1
        assert_bytes_equal(
            "single -d -h -r .dat",
            (sdir / f"{fx['single_fa'].name}.{param_str}.dat").read_bytes(),
            (tdir / f"{fx['single_fa'].name}.{param_str}.dat").read_bytes(),
        )
        record_ok("single -d -h -r (no redundancy elimination)")

        # 1d. HTML + -f flanking mode on single contig
        shdir = tmp / "s_single_html"
        thdir = tmp / "t_single_html"
        shdir.mkdir()
        thdir.mkdir()
        sr_h = run_cmd([str(stock), str(fx["single_fa"]), *trf_params, "-d", "-f"], shdir)
        tr_h = run_cmd([str(toller), str(fx["single_fa"]), *trf_params, "-d", "-f"], thdir)
        assert tr_h.returncode == sr_h.returncode == 1
        s_files = sorted(p.name for p in shdir.iterdir())
        t_files = sorted(p.name for p in thdir.iterdir())
        assert s_files == t_files, f"single HTML file list mismatch: {s_files} vs {t_files}"
        for fn in s_files:
            assert_bytes_equal(f"single HTML -f {fn}", (shdir / fn).read_bytes(), (thdir / fn).read_bytes())
        record_ok(f"single HTML -d -f ({len(s_files)} files identical)")

        # ------------------------------------------------------------------
        # 2. Multi-contig parity (12 contigs: -ngs, -d -h, -m, -r, -l, PM=75,
        #    -T 1/4/8, --memory-budget, .fa.gz, multi-member BGZF, stdin, HTML)
        # ------------------------------------------------------------------
        mdir_s = tmp / "s_multi"
        mdir_s.mkdir()
        sr_ngs = run_cmd([str(stock), str(fx["multi_fa"]), *trf_params, "-h", "-ngs"], mdir_s)
        assert sr_ngs.returncode == 0, f"stock multi -ngs failed: rc={sr_ngs.returncode}"

        ngs_variants = [
            ("multi -h -ngs -T 1", fx["multi_fa"], ["-T", "1"], []),
            ("multi -h -ngs -T 4", fx["multi_fa"], ["-T", "4"], []),
            ("multi -h -ngs -T 8", fx["multi_fa"], ["-T", "8"], []),
            ("multi -h -ngs --threads=4", fx["multi_fa"], ["--threads=4"], []),
            ("multi leading -T 4 -h -ngs", fx["multi_fa"], [], ["-T", "4"]),
            ("multi -h -ngs -T 8 --memory-budget 256M", fx["multi_fa"], ["-T", "8", "--memory-budget", "256M"], []),
            ("multi -h -ngs -T 8 --memory-budget 64M", fx["multi_fa"], ["-T", "8", "--memory-budget=64M"], []),
            ("multi -h -ngs -l 3 -T 4", fx["multi_fa"], ["-l", "3", "-T", "4"], []),
            ("multi .fa.gz -h -ngs -T 1", fx["multi_gz"], ["-T", "1"], []),
            ("multi .fa.gz -h -ngs -T 4", fx["multi_gz"], ["-T", "4"], []),
            ("multi .fa.gz -h -ngs -T 8", fx["multi_gz"], ["-T", "8"], []),
            ("multi .fa.gz -h -ngs -T 8 --memory-budget 256M", fx["multi_gz"], ["-T", "8", "--memory-budget", "256M"], []),
            ("multi BGZF .fa.gz -h -ngs -T 4", fx["multi_bgzf"], ["-T", "4"], []),
        ]
        for label, fa_in, post_flags, pre_flags in ngs_variants:
            mdir_t = tmp / f"t_ngs_{checks}"
            mdir_t.mkdir()
            tr = run_cmd([str(toller), *pre_flags, str(fa_in), *trf_params, "-h", "-ngs", *post_flags], mdir_t)
            assert tr.returncode == 0, f"{label}: rc={tr.returncode}, stderr={tr.stderr.decode(errors='replace')}"
            assert_bytes_equal(label, sr_ngs.stdout, tr.stdout)
            record_ok(label)

        # Multi-contig -r (no redundancy elimination)
        sr_mr = run_cmd([str(stock), str(fx["multi_fa"]), *trf_params, "-h", "-ngs", "-r"], mdir_s)
        tr_mr = run_cmd([str(toller), str(fx["multi_fa"]), *trf_params, "-h", "-ngs", "-r", "-T", "4"], mdir_s)
        assert tr_mr.returncode == sr_mr.returncode == 0
        assert_bytes_equal("multi -h -ngs -r -T 4", sr_mr.stdout, tr_mr.stdout)
        record_ok("multi -h -ngs -r -T 4")

        # Multi-contig PM=75 (4 tuple sizes)
        pm75_params = ["2", "7", "7", "75", "10", "50", "500"]
        sr_75 = run_cmd([str(stock), str(fx["multi_fa"]), *pm75_params, "-h", "-ngs"], mdir_s)
        tr_75 = run_cmd([str(toller), str(fx["multi_fa"]), *pm75_params, "-h", "-ngs", "-T", "4"], mdir_s)
        assert tr_75.returncode == sr_75.returncode == 0
        assert_bytes_equal("multi PM=75 -h -ngs -T 4", sr_75.stdout, tr_75.stdout)
        record_ok("multi PM=75 (4 tuple sizes) -h -ngs -T 4")

        # Multi-contig stdin (plain and gzipped)
        plain_bytes = fx["multi_fa"].read_bytes()
        gz_bytes = fx["multi_gz"].read_bytes()
        for label, payload, flags in [
            ("multi stdin plain -h -ngs -T 1", plain_bytes, ["-T", "1"]),
            ("multi stdin plain -h -ngs -T 4", plain_bytes, ["-T", "4"]),
            ("multi stdin gzip -h -ngs -T 4", gz_bytes, ["-T", "4"]),
        ]:
            tr_in = run_cmd([str(toller), "-", *trf_params, "-h", "-ngs", *flags], mdir_s, stdin_bytes=payload)
            assert tr_in.returncode == 0, f"{label}: rc={tr_in.returncode}"
            assert_bytes_equal(label, sr_ngs.stdout, tr_in.stdout)
            record_ok(label)

        # Multi-contig -d -h -m (.dat + .mask + exact exit code = 12)
        sr_dhm = run_cmd([str(stock), str(fx["multi_fa"]), *trf_params, "-d", "-h", "-m"], mdir_s)
        assert sr_dhm.returncode == 12, f"stock multi -d -h -m expected rc=12, got {sr_dhm.returncode}"
        s_mdat = (mdir_s / f"{fx['multi_fa'].name}.{param_str}.dat").read_bytes()
        s_mmask = (mdir_s / f"{fx['multi_fa'].name}.{param_str}.mask").read_bytes()

        # Biological validation on stock/toller outputs
        bio = validate_ngs_and_mask(
            sr_ngs.stdout.decode("ascii"),
            s_mmask.decode("ascii"),
            fx["multi_fa"],
            minscore=50,
            maxperiod=500,
        )
        assert bio["total"] >= 100, f"Too few repeats detected: {bio}"
        assert bio["micro"] >= 10 and bio["mini"] >= 30 and bio["macro"] >= 15, f"Missing repeat class: {bio}"
        assert bio["saw_left_edge"] and bio["saw_right_edge"], f"Missing edge flank records: {bio}"
        record_ok(
            f"biological validation ({bio['total']} repeats: {bio['micro']} micro, "
            f"{bio['mini']} mini, {bio['macro']} macro, start/end edges & N-masking verified)"
        )

        for label, fa_in, extra in [
            ("multi -d -h -m -T 1", fx["multi_fa"], ["-T", "1"]),
            ("multi -d -h -m -T 4", fx["multi_fa"], ["-T", "4"]),
            ("multi -d -h -m -T 8", fx["multi_fa"], ["-T", "8"]),
            ("multi -d -h -m -T 8 --memory-budget 256M", fx["multi_fa"], ["-T", "8", "--memory-budget", "256M"]),
            ("multi .fa.gz -d -h -m -T 4", fx["multi_gz"], ["-T", "4"]),
        ]:
            mdir_t = tmp / f"t_dhm_{checks}"
            mdir_t.mkdir()
            tr_dhm = run_cmd([str(toller), str(fa_in), *trf_params, "-d", "-h", "-m", *extra], mdir_t)
            assert tr_dhm.returncode == 12, f"{label}: rc={tr_dhm.returncode} != 12"
            t_mdat = (mdir_t / f"{fa_in.name}.{param_str}.dat").read_bytes()
            t_mmask = (mdir_t / f"{fa_in.name}.{param_str}.mask").read_bytes()
            assert_bytes_equal(f"{label} .dat", s_mdat, t_mdat)
            assert_bytes_equal(f"{label} .mask", s_mmask, t_mmask)
            record_ok(f"{label} (.dat + .mask + rc=12)")

        # Multi-contig -h -ngs -m (stdout -ngs + masked FASTA simultaneously)
        mdir_nm = tmp / "t_ngs_mask"
        mdir_nm.mkdir()
        tr_nm = run_cmd([str(toller), str(fx["multi_fa"]), *trf_params, "-h", "-ngs", "-m", "-T", "4"], mdir_nm)
        assert tr_nm.returncode == 0
        assert_bytes_equal("multi -h -ngs -m -T 4 stdout", sr_ngs.stdout, tr_nm.stdout)
        assert_bytes_equal(
            "multi -h -ngs -m -T 4 .mask",
            s_mmask,
            (mdir_nm / f"{fx['multi_fa'].name}.{param_str}.mask").read_bytes(),
        )
        record_ok("multi -h -ngs -m -T 4 (stdout + .mask + rc=0)")

        # Multi-contig HTML + -f flanking mode (-T 1 and -T 4)
        mh_s = tmp / "s_mhtml"
        mh_s.mkdir()
        sr_mh = run_cmd([str(stock), str(fx["multi_fa"]), *trf_params, "-d", "-f"], mh_s)
        assert sr_mh.returncode == 12
        s_hfiles = sorted(p.name for p in mh_s.iterdir())
        for tval in ("1", "4"):
            mh_t = tmp / f"t_mhtml_T{tval}"
            mh_t.mkdir()
            tr_mh = run_cmd([str(toller), str(fx["multi_fa"]), *trf_params, "-d", "-f", "-T", tval], mh_t)
            assert tr_mh.returncode == 12
            t_hfiles = sorted(p.name for p in mh_t.iterdir())
            assert s_hfiles == t_hfiles, f"multi HTML file list mismatch (T={tval}): {len(s_hfiles)} vs {len(t_hfiles)}"
            for fn in s_hfiles:
                assert_bytes_equal(f"multi HTML -f T={tval} {fn}", (mh_s / fn).read_bytes(), (mh_t / fn).read_bytes())
            record_ok(f"multi HTML -d -f -T {tval} ({len(s_hfiles)} files byte-identical)")

        # ------------------------------------------------------------------
        # 3. Error-handling checks
        # ------------------------------------------------------------------
        er_miss = run_cmd([str(toller), str(tmp / "nonexistent.fa"), *trf_params, "-h", "-ngs"], tmp)
        assert er_miss.returncode != 0
        er_bad_t = run_cmd([str(toller), str(fx["single_fa"]), *trf_params, "-h", "-ngs", "-T", "0"], tmp)
        assert er_bad_t.returncode == 2
        er_bad_mb = run_cmd([str(toller), str(fx["single_fa"]), *trf_params, "-h", "-ngs", "--memory-budget", "bogus"], tmp)
        assert er_bad_mb.returncode == 2
        record_ok("CLI error handling (missing file, -T 0, invalid --memory-budget)")

        # ------------------------------------------------------------------
        # 4. Optional extra FASTA fixtures (e.g., annot_ref.fa, tandem_16c_4mb.fa)
        # ------------------------------------------------------------------
        for spec in args.extra_fa:
            if ":" in spec and spec.rsplit(":", 1)[1].isdigit():
                fa_s, ms_s = spec.rsplit(":", 1)
                extra_minscore = ms_s
            else:
                fa_s = spec
                extra_minscore = "50"
            extra_fa = Path(fa_s).resolve()
            if not extra_fa.exists():
                raise FileNotFoundError(f"Extra fixture not found: {extra_fa}")

            eparams = ["2", "7", "7", "80", "10", extra_minscore, "500"]
            ep_str = ".".join(eparams)
            edir_s = tmp / f"extra_s_{checks}"
            edir_s.mkdir()

            # If gzipped extra fixture, decompress once for stock baseline
            stock_in = extra_fa
            if extra_fa.suffix == ".gz":
                stock_in = tmp / f"dec_{checks}_{extra_fa.stem}"
                with gzip.open(extra_fa, "rb") as gz:
                    stock_in.write_bytes(gz.read())

            es_ngs = run_cmd([str(stock), str(stock_in), *eparams, "-h", "-ngs"], edir_s)
            assert es_ngs.returncode == 0
            es_dhm = run_cmd([str(stock), str(stock_in), *eparams, "-d", "-h", "-m"], edir_s)
            es_dat = (edir_s / f"{stock_in.name}.{ep_str}.dat").read_bytes()
            es_mask = (edir_s / f"{stock_in.name}.{ep_str}.mask").read_bytes()

            for extra_flags in (["-T", "1"], ["-T", "4"], ["-T", "8", "--memory-budget", "256M"]):
                lbl = f"extra {extra_fa.name} (minscore={extra_minscore}) -h -ngs {' '.join(extra_flags)}"
                et_ngs = run_cmd([str(toller), str(extra_fa), *eparams, "-h", "-ngs", *extra_flags], edir_s)
                assert et_ngs.returncode == 0
                assert_bytes_equal(lbl, es_ngs.stdout, et_ngs.stdout)
                record_ok(lbl)

            edir_t = tmp / f"extra_t_{checks}"
            edir_t.mkdir()
            et_dhm = run_cmd([str(toller), str(extra_fa), *eparams, "-d", "-h", "-m", "-T", "4"], edir_t)
            assert et_dhm.returncode == es_dhm.returncode
            assert_bytes_equal(
                f"extra {extra_fa.name} (minscore={extra_minscore}) -d -h -m .dat",
                es_dat,
                (edir_t / f"{extra_fa.name}.{ep_str}.dat").read_bytes(),
            )
            assert_bytes_equal(
                f"extra {extra_fa.name} (minscore={extra_minscore}) -d -h -m .mask",
                es_mask,
                (edir_t / f"{extra_fa.name}.{ep_str}.mask").read_bytes(),
            )
            record_ok(
                f"extra {extra_fa.name} (minscore={extra_minscore}) -d -h -m -T 4 (.dat + .mask + rc={et_dhm.returncode})"
            )

    print(f"\nALL {checks} PARITY CHECKS PASSED WITH 0 DIFFS.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
