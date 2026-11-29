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

#include "toller_parallel.h"

#include <errno.h>
#include <fcntl.h>
#include <poll.h>
#include <signal.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>

#define TOLLER_MAX_WORKERS 256
#define TOLLER_PER_WORKER_MIN_BYTES (24ull * 1024ull * 1024ull)
#define TOLLER_DP_BYTES_PER_ROW 628ull
#define TOLLER_MIN_BUDGET_WRAP_ROWS 16384u

typedef struct {
    int      ordinal;
    uint32_t name_len;
    uint32_t seq_len;
    int      composition[26];
    int      nucleotides;
} TollerJobHdr;

typedef struct {
    int      ordinal;
    int      repeat_count;
    int      status;
    uint64_t dat_len;
    uint64_t mask_len;
} TollerResHdr;

enum RxState {
    RX_HDR  = 0,
    RX_DAT  = 1,
    RX_MASK = 2
};

typedef struct {
    pid_t        pid;
    int          to_fd;
    int          from_fd;
    int          busy;
    int          inflight_ordinal;
    char         inflight_name[MAXSEQNAMELEN];
    enum RxState rx_state;
    TollerResHdr rx_hdr;
    size_t       rx_off;
    char        *rx_dat;
    char        *rx_mask;
} WorkerSlot;

typedef struct {
    int    ordinal;
    int    repeat_count;
    char   name[MAXSEQNAMELEN];
    char  *dat_bytes;
    size_t dat_len;
    char  *mask_bytes;
    size_t mask_len;
} PendingResult;

void toller_plan_resources(int requested_threads,
                           uint64_t memory_budget_bytes,
                           unsigned int requested_maxwrap,
                           int *out_workers,
                           unsigned int *out_maxwrap) {
    int          workers = (requested_threads < 1) ? 1 : requested_threads;
    unsigned int maxwrap = requested_maxwrap;

    if (workers > TOLLER_MAX_WORKERS)
        workers = TOLLER_MAX_WORKERS;

    if (memory_budget_bytes > 0ull) {
        uint64_t max_w = memory_budget_bytes / TOLLER_PER_WORKER_MIN_BYTES;
        if (max_w < 1ull)
            max_w = 1ull;
        if ((uint64_t)workers > max_w)
            workers = (int)max_w;

        uint64_t share    = memory_budget_bytes / (uint64_t)workers;
        uint64_t dp_bytes = (share * 3ull) / 4ull;
        uint64_t rows     = dp_bytes / TOLLER_DP_BYTES_PER_ROW;
        if (rows < (uint64_t)TOLLER_MIN_BUDGET_WRAP_ROWS)
            rows = (uint64_t)TOLLER_MIN_BUDGET_WRAP_ROWS;
        if (rows < (uint64_t)maxwrap)
            maxwrap = (unsigned int)rows;
    }

    if (out_workers != NULL)
        *out_workers = workers;
    if (out_maxwrap != NULL)
        *out_maxwrap = maxwrap;
}

static int write_full(int fd, const void *buf, size_t n) {
    const unsigned char *p = (const unsigned char *)buf;
    size_t               off = 0u;
    while (off < n) {
        ssize_t w = write(fd, p + off, n - off);
        if (w < 0) {
            if (errno == EINTR)
                continue;
            return -1;
        }
        if (w == 0)
            return -1;
        off += (size_t)w;
    }
    return 0;
}

/* Returns 1 on full read, 0 on clean EOF at offset 0, -1 on error / partial EOF. */
static int read_full(int fd, void *buf, size_t n) {
    unsigned char *p   = (unsigned char *)buf;
    size_t         off = 0u;
    while (off < n) {
        ssize_t r = read(fd, p + off, n - off);
        if (r < 0) {
            if (errno == EINTR)
                continue;
            return -1;
        }
        if (r == 0) {
            return (off == 0u) ? 0 : -1;
        }
        off += (size_t)r;
    }
    return 1;
}

static void worker_loop(int to_fd, int from_fd, TollerWorkerFn worker_fn, void *user_ctx) {
    TollerBuf     dat_buf;
    TollerBuf     mask_buf;
    char         *seq_storage = NULL;
    size_t        seq_cap     = 0u;
    FASTASEQUENCE seq;

    toller_buf_init(&dat_buf);
    toller_buf_init(&mask_buf);

    for (;;) {
        TollerJobHdr hdr;
        TollerResHdr res;
        int          rc;
        int          repeat_count = 0;

        rc = read_full(to_fd, &hdr, sizeof(hdr));
        if (rc == 0)
            break; /* clean EOF: parent finished */
        if (rc < 0)
            _exit(2);

        if (hdr.name_len >= MAXSEQNAMELEN)
            _exit(3);

        if (hdr.name_len > 0u) {
            if (read_full(to_fd, seq.name, hdr.name_len) != 1)
                _exit(2);
        }
        seq.name[hdr.name_len] = '\0';

        if ((size_t)hdr.seq_len + 1u > seq_cap) {
            size_t new_cap = (size_t)hdr.seq_len + 1u;
            char  *tmp     = (char *)realloc(seq_storage, new_cap);
            if (tmp == NULL)
                _exit(4);
            seq_storage = tmp;
            seq_cap     = new_cap;
        }
        if (hdr.seq_len > 0u) {
            if (read_full(to_fd, seq_storage, hdr.seq_len) != 1)
                _exit(2);
        }
        seq_storage[hdr.seq_len] = '\0';

        seq.sequence    = seq_storage;
        seq.length      = hdr.seq_len;
        seq.nucleotides = hdr.nucleotides;
        memcpy(seq.composition, hdr.composition, sizeof(seq.composition));

        toller_buf_reset(&dat_buf);
        toller_buf_reset(&mask_buf);

        rc = worker_fn(hdr.ordinal, &seq, &dat_buf, &mask_buf, &repeat_count, user_ctx);

        memset(&res, 0, sizeof(res));
        res.ordinal      = hdr.ordinal;
        res.repeat_count = repeat_count;
        res.status       = rc;
        res.dat_len      = (uint64_t)dat_buf.len;
        res.mask_len     = (uint64_t)mask_buf.len;

        if (write_full(from_fd, &res, sizeof(res)) != 0)
            _exit(5);
        if (dat_buf.len > 0u && write_full(from_fd, dat_buf.data, dat_buf.len) != 0)
            _exit(5);
        if (mask_buf.len > 0u && write_full(from_fd, mask_buf.data, mask_buf.len) != 0)
            _exit(5);

        if (rc != 0)
            _exit(6);
    }

    free(seq_storage);
    toller_buf_free(&dat_buf);
    toller_buf_free(&mask_buf);
    _exit(0);
}

static int dispatch_job(WorkerSlot *ws, int ordinal, const FASTASEQUENCE *seq) {
    TollerJobHdr hdr;
    size_t       nlen = strlen(seq->name);
    if (nlen >= MAXSEQNAMELEN)
        nlen = MAXSEQNAMELEN - 1u;

    memset(&hdr, 0, sizeof(hdr));
    hdr.ordinal     = ordinal;
    hdr.name_len    = (uint32_t)nlen;
    hdr.seq_len     = seq->length;
    hdr.nucleotides = seq->nucleotides;
    memcpy(hdr.composition, seq->composition, sizeof(hdr.composition));

    if (write_full(ws->to_fd, &hdr, sizeof(hdr)) != 0)
        return -1;
    if (nlen > 0u && write_full(ws->to_fd, seq->name, nlen) != 0)
        return -1;
    if (seq->length > 0u && write_full(ws->to_fd, seq->sequence, seq->length) != 0)
        return -1;

    ws->busy             = 1;
    ws->inflight_ordinal = ordinal;
    memcpy(ws->inflight_name, seq->name, nlen);
    ws->inflight_name[nlen] = '\0';
    ws->rx_state            = RX_HDR;
    ws->rx_off              = 0u;
    ws->rx_dat              = NULL;
    ws->rx_mask             = NULL;
    return 0;
}

/* Non-blocking incremental read from worker pipe.
 * Returns: 1 = complete result ready, 0 = need more data, -1 = error/EOF. */
static int pump_worker_rx(WorkerSlot *ws) {
    for (;;) {
        if (ws->rx_state == RX_HDR) {
            size_t  need = sizeof(ws->rx_hdr) - ws->rx_off;
            ssize_t r    = read(ws->from_fd, ((unsigned char *)&ws->rx_hdr) + ws->rx_off, need);
            if (r < 0) {
                if (errno == EINTR)
                    continue;
                if (errno == EAGAIN || errno == EWOULDBLOCK)
                    return 0;
                return -1;
            }
            if (r == 0)
                return -1;
            ws->rx_off += (size_t)r;
            if (ws->rx_off < sizeof(ws->rx_hdr))
                return 0;

            ws->rx_off = 0u;
            if (ws->rx_hdr.dat_len > 0u) {
                ws->rx_dat = (char *)malloc((size_t)ws->rx_hdr.dat_len);
                if (ws->rx_dat == NULL)
                    return -1;
                ws->rx_state = RX_DAT;
            } else if (ws->rx_hdr.mask_len > 0u) {
                ws->rx_mask = (char *)malloc((size_t)ws->rx_hdr.mask_len);
                if (ws->rx_mask == NULL)
                    return -1;
                ws->rx_state = RX_MASK;
            } else {
                return 1;
            }
        } else if (ws->rx_state == RX_DAT) {
            size_t  need = (size_t)ws->rx_hdr.dat_len - ws->rx_off;
            ssize_t r    = read(ws->from_fd, ws->rx_dat + ws->rx_off, need);
            if (r < 0) {
                if (errno == EINTR)
                    continue;
                if (errno == EAGAIN || errno == EWOULDBLOCK)
                    return 0;
                return -1;
            }
            if (r == 0)
                return -1;
            ws->rx_off += (size_t)r;
            if (ws->rx_off < (size_t)ws->rx_hdr.dat_len)
                return 0;

            ws->rx_off = 0u;
            if (ws->rx_hdr.mask_len > 0u) {
                ws->rx_mask = (char *)malloc((size_t)ws->rx_hdr.mask_len);
                if (ws->rx_mask == NULL)
                    return -1;
                ws->rx_state = RX_MASK;
            } else {
                return 1;
            }
        } else { /* RX_MASK */
            size_t  need = (size_t)ws->rx_hdr.mask_len - ws->rx_off;
            ssize_t r    = read(ws->from_fd, ws->rx_mask + ws->rx_off, need);
            if (r < 0) {
                if (errno == EINTR)
                    continue;
                if (errno == EAGAIN || errno == EWOULDBLOCK)
                    return 0;
                return -1;
            }
            if (r == 0)
                return -1;
            ws->rx_off += (size_t)r;
            if (ws->rx_off < (size_t)ws->rx_hdr.mask_len)
                return 0;
            return 1;
        }
    }
}

int toller_run_parallel(TollerReader *reader,
                        FASTASEQUENCE *first_seq,
                        int num_workers,
                        uint64_t memory_budget_bytes,
                        TollerWorkerFn worker_fn,
                        TollerEmitFn emit_fn,
                        void *user_ctx) {
    FASTASEQUENCE *pre_seqs       = NULL;
    int            pre_count      = 0;
    int            pre_head       = 0;
    int            more_in_reader = 1;
    size_t         pre_bytes      = 0u;
    size_t         pre_limit      = 32u * 1024u * 1024u;
    int            w;
    int            actual_workers;
    WorkerSlot    *workers        = NULL;
    struct pollfd *pfds           = NULL;
    PendingResult *pending        = NULL;
    size_t         pending_count  = 0u;
    size_t         pending_cap    = 0u;
    size_t         pending_bytes  = 0u;
    size_t         max_pending_bytes = 64u * 1024u * 1024u;
    int            busy_count     = 0;
    int            next_ordinal   = 1;
    int            next_emit      = 1;
    int            fatal_err      = 0;
    FASTASEQUENCE  staged;
    int            has_staged     = 0;
    void (*prev_sigpipe)(int);

    if (num_workers < 1)
        num_workers = 1;
    if (num_workers > TOLLER_MAX_WORKERS)
        num_workers = TOLLER_MAX_WORKERS;

    if (memory_budget_bytes > 0ull) {
        size_t q = (size_t)(memory_budget_bytes / 4ull);
        if (q < 8u * 1024u * 1024u)
            q = 8u * 1024u * 1024u;
        if (q < pre_limit)
            pre_limit = q;
        max_pending_bytes = q;
    }

    /* Bounded lookahead pre-read up to num_workers contigs so small files
     * (e.g., 2 contigs with -T 8) only fork as many workers as needed. */
    pre_seqs = (FASTASEQUENCE *)calloc((size_t)num_workers, sizeof(FASTASEQUENCE));
    if (pre_seqs == NULL) {
        free(first_seq->sequence);
        first_seq->sequence = NULL;
        return -2;
    }
    pre_seqs[0]         = *first_seq;
    first_seq->sequence = NULL;
    pre_count           = 1;
    pre_bytes           = pre_seqs[0].length;

    while (pre_count < num_workers && more_in_reader && pre_bytes < pre_limit) {
        int ls = toller_load_sequence(reader, &pre_seqs[pre_count]);
        if (ls < 0) {
            fatal_err = -2;
            break;
        }
        pre_bytes += pre_seqs[pre_count].length;
        pre_count++;
        if (ls == 0)
            more_in_reader = 0;
    }

    if (fatal_err != 0) {
        for (int i = 0; i < pre_count; i++)
            free(pre_seqs[i].sequence);
        free(pre_seqs);
        return fatal_err;
    }

    actual_workers = (!more_in_reader && pre_count < num_workers) ? pre_count : num_workers;
    if (actual_workers < 1)
        actual_workers = 1;

    workers = (WorkerSlot *)calloc((size_t)actual_workers, sizeof(WorkerSlot));
    pfds    = (struct pollfd *)calloc((size_t)actual_workers, sizeof(struct pollfd));
    if (workers == NULL || pfds == NULL) {
        for (int i = 0; i < pre_count; i++)
            free(pre_seqs[i].sequence);
        free(pre_seqs);
        free(workers);
        free(pfds);
        return -2;
    }
    for (w = 0; w < actual_workers; w++) {
        workers[w].pid     = -1;
        workers[w].to_fd   = -1;
        workers[w].from_fd = -1;
    }

    prev_sigpipe = signal(SIGPIPE, SIG_IGN);
    fflush(NULL);

    /* Fork persistent worker pool */
    for (w = 0; w < actual_workers; w++) {
        int   p_to[2];
        int   p_from[2];
        pid_t pid;

        if (pipe(p_to) != 0) {
            fatal_err = -2;
            break;
        }
        if (pipe(p_from) != 0) {
            close(p_to[0]);
            close(p_to[1]);
            fatal_err = -2;
            break;
        }

        pid = fork();
        if (pid < 0) {
            close(p_to[0]);
            close(p_to[1]);
            close(p_from[0]);
            close(p_from[1]);
            fatal_err = -2;
            break;
        }
        if (pid == 0) {
            /* Child worker: close parent's fds and previously opened worker pipes */
            signal(SIGPIPE, SIG_DFL);
            close(p_to[1]);
            close(p_from[0]);
            for (int j = 0; j < w; j++) {
                if (workers[j].to_fd >= 0)
                    close(workers[j].to_fd);
                if (workers[j].from_fd >= 0)
                    close(workers[j].from_fd);
            }
            /* Release parent's pre-read sequence memory before entering worker loop */
            for (int j = 0; j < pre_count; j++)
                free(pre_seqs[j].sequence);
            free(pre_seqs);
            free(workers);
            free(pfds);
            worker_loop(p_to[0], p_from[1], worker_fn, user_ctx);
        }

        /* Parent */
        close(p_to[0]);
        close(p_from[1]);
        {
            int flags = fcntl(p_from[0], F_GETFL, 0);
            if (flags >= 0)
                (void)fcntl(p_from[0], F_SETFL, flags | O_NONBLOCK);
        }
        workers[w].pid     = pid;
        workers[w].to_fd   = p_to[1];
        workers[w].from_fd = p_from[0];
    }

    /* Prime first staged sequence */
    if (fatal_err == 0 && pre_head < pre_count) {
        staged     = pre_seqs[pre_head++];
        has_staged = 1;
    }

    /* Main dispatch + poll + canonical-order emit loop */
    while (fatal_err == 0 && (has_staged || busy_count > 0)) {
        /* 1. Dispatch to any idle workers while within reorder memory cap */
        for (w = 0; w < actual_workers && has_staged; w++) {
            if (workers[w].busy)
                continue;
            if (busy_count > 0 && pending_bytes >= max_pending_bytes)
                break;

            if (dispatch_job(&workers[w], next_ordinal, &staged) != 0) {
                fatal_err = -2;
                break;
            }
            busy_count++;
            next_ordinal++;
            free(staged.sequence);
            staged.sequence = NULL;
            has_staged      = 0;

            /* Load next sequence into staged slot */
            if (pre_head < pre_count) {
                staged     = pre_seqs[pre_head++];
                has_staged = 1;
            } else if (more_in_reader) {
                int ls = toller_load_sequence(reader, &staged);
                if (ls < 0) {
                    fatal_err = -2;
                    break;
                }
                has_staged = 1;
                if (ls == 0)
                    more_in_reader = 0;
            }
        }

        if (fatal_err != 0 || busy_count == 0)
            break;

        /* 2. Wait for at least one busy worker to produce data */
        int nfds = 0;
        int map_w[TOLLER_MAX_WORKERS];
        for (w = 0; w < actual_workers; w++) {
            if (workers[w].busy) {
                pfds[nfds].fd      = workers[w].from_fd;
                pfds[nfds].events  = POLLIN;
                pfds[nfds].revents = 0;
                map_w[nfds]        = w;
                nfds++;
            }
        }

        int pr = poll(pfds, (nfds_t)nfds, -1);
        if (pr < 0) {
            if (errno == EINTR)
                continue;
            fatal_err = -2;
            break;
        }

        for (int k = 0; k < nfds; k++) {
            if (!(pfds[k].revents & (POLLIN | POLLHUP | POLLERR)))
                continue;

            WorkerSlot *ws = &workers[map_w[k]];
            int         rx = pump_worker_rx(ws);
            if (rx < 0) {
                fatal_err = -2;
                break;
            }
            if (rx == 0)
                continue;

            /* Full result arrived from ws */
            ws->busy = 0;
            busy_count--;

            if (ws->rx_hdr.status != 0) {
                free(ws->rx_dat);
                free(ws->rx_mask);
                ws->rx_dat  = NULL;
                ws->rx_mask = NULL;
                fatal_err   = -2;
                break;
            }

            if (ws->rx_hdr.ordinal == next_emit) {
                if (emit_fn(ws->rx_hdr.ordinal, ws->inflight_name,
                            ws->rx_hdr.repeat_count,
                            ws->rx_dat, (size_t)ws->rx_hdr.dat_len,
                            ws->rx_mask, (size_t)ws->rx_hdr.mask_len,
                            user_ctx) != 0) {
                    fatal_err = -2;
                }
                free(ws->rx_dat);
                free(ws->rx_mask);
                ws->rx_dat  = NULL;
                ws->rx_mask = NULL;
                next_emit++;

                /* Drain any consecutive ready results in pending buffer */
                while (fatal_err == 0) {
                    size_t found = pending_count;
                    for (size_t p = 0u; p < pending_count; p++) {
                        if (pending[p].ordinal == next_emit) {
                            found = p;
                            break;
                        }
                    }
                    if (found == pending_count)
                        break;

                    PendingResult pr_item = pending[found];
                    pending[found]        = pending[pending_count - 1u];
                    pending_count--;
                    pending_bytes -= (pr_item.dat_len + pr_item.mask_len);

                    if (emit_fn(pr_item.ordinal, pr_item.name,
                                pr_item.repeat_count,
                                pr_item.dat_bytes, pr_item.dat_len,
                                pr_item.mask_bytes, pr_item.mask_len,
                                user_ctx) != 0) {
                        fatal_err = -2;
                    }
                    free(pr_item.dat_bytes);
                    free(pr_item.mask_bytes);
                    next_emit++;
                }
            } else {
                if (pending_count == pending_cap) {
                    size_t         new_cap = (pending_cap == 0u) ? 16u : pending_cap * 2u;
                    PendingResult *tmp     = (PendingResult *)realloc(pending, new_cap * sizeof(PendingResult));
                    if (tmp == NULL) {
                        free(ws->rx_dat);
                        free(ws->rx_mask);
                        ws->rx_dat  = NULL;
                        ws->rx_mask = NULL;
                        fatal_err   = -2;
                        break;
                    }
                    pending     = tmp;
                    pending_cap = new_cap;
                }
                PendingResult *slot = &pending[pending_count++];
                slot->ordinal       = ws->rx_hdr.ordinal;
                slot->repeat_count  = ws->rx_hdr.repeat_count;
                memcpy(slot->name, ws->inflight_name, MAXSEQNAMELEN);
                slot->dat_bytes     = ws->rx_dat;
                slot->dat_len       = (size_t)ws->rx_hdr.dat_len;
                slot->mask_bytes    = ws->rx_mask;
                slot->mask_len      = (size_t)ws->rx_hdr.mask_len;
                pending_bytes      += slot->dat_len + slot->mask_len;
                ws->rx_dat          = NULL;
                ws->rx_mask         = NULL;
            }
        }
    }

    /* Shut down and reap all workers */
    for (w = 0; w < actual_workers; w++) {
        if (workers[w].to_fd >= 0) {
            close(workers[w].to_fd);
            workers[w].to_fd = -1;
        }
        if (workers[w].from_fd >= 0) {
            close(workers[w].from_fd);
            workers[w].from_fd = -1;
        }
        free(workers[w].rx_dat);
        free(workers[w].rx_mask);
    }

    for (w = 0; w < actual_workers; w++) {
        if (workers[w].pid > 0) {
            int   st = 0;
            pid_t wp;
            if (fatal_err != 0)
                (void)kill(workers[w].pid, SIGTERM);
            do {
                wp = waitpid(workers[w].pid, &st, 0);
            } while (wp < 0 && errno == EINTR);
            if (fatal_err == 0 && (!WIFEXITED(st) || WEXITSTATUS(st) != 0))
                fatal_err = -2;
        }
    }

    signal(SIGPIPE, prev_sigpipe);

    if (has_staged)
        free(staged.sequence);
    for (int i = pre_head; i < pre_count; i++)
        free(pre_seqs[i].sequence);
    free(pre_seqs);

    for (size_t p = 0u; p < pending_count; p++) {
        free(pending[p].dat_bytes);
        free(pending[p].mask_bytes);
    }
    free(pending);
    free(workers);
    free(pfds);

    if (fatal_err != 0)
        return fatal_err;

    return next_emit - 1;
}
