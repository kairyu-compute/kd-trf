/*
TollerTR 0.1.0rc1 (2026) - Deterministic Multi-Process Multi-Contig Engine
Derived from Tandem Repeats Finder (TRF) v4.09.1
Copyright (C) 1999-2020 Gary Benson

This file is part of TollerTR, a modified version of Tandem Repeats Finder (TRF).

TollerTR is free software: you can redistribute it and/or modify
it under the terms of the GNU Affero General Public License as
published by the Free Software Foundation, either version 3 of
the License, or (at your option) any later version.

TollerTR is distributed in the hope that it will be useful, but
WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See
the GNU Affero General Public License for more details.

You should have received a copy of the GNU Affero General Public
License along with TollerTR.  If not, see <https://www.gnu.org/licenses/>.
*/

#ifndef TOLLER_PARALLEL_H
#define TOLLER_PARALLEL_H

#include <stddef.h>
#include <stdint.h>

#include "toller_io.h"

/* Compute effective worker count and per-worker maxwraplength under Advisory memory budget. */
void toller_plan_resources(int requested_threads,
                           uint64_t memory_budget_bytes,
                           unsigned int requested_maxwrap,
                           int *out_workers,
                           unsigned int *out_maxwrap);

/* Worker callback executed inside an isolated forked worker process.
 * Must return 0 on success, non-zero on fatal error. */
typedef int (*TollerWorkerFn)(int ordinal,
                              const FASTASEQUENCE *seq,
                              TollerBuf *dat_out,
                              TollerBuf *mask_out,
                              int *out_repeat_count,
                              void *user_ctx);

/* Parent emit callback invoked in strict canonical input contig order (1..N).
 * Must return 0 on success, non-zero on fatal error. */
typedef int (*TollerEmitFn)(int ordinal,
                            const char *seq_name,
                            int repeat_count,
                            const char *dat_bytes,
                            size_t dat_len,
                            const char *mask_bytes,
                            size_t mask_len,
                            void *user_ctx);

/* Execute a multi-sequence FASTA file across a persistent fork() worker pool.
 * first_seq is already loaded (ordinal = 1) with first_loadstatus > 0.
 * Ownership of first_seq->sequence is taken and freed by this function.
 * Returns total number of sequences processed (>= 2) on success, or negative
 * error code (-2 on bad format / worker failure). */
int toller_run_parallel(TollerReader *reader,
                        FASTASEQUENCE *first_seq,
                        int num_workers,
                        uint64_t memory_budget_bytes,
                        TollerWorkerFn worker_fn,
                        TollerEmitFn emit_fn,
                        void *user_ctx);

#endif /* TOLLER_PARALLEL_H */
