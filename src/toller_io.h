/*
TollerTR 0.1.0rc1 (2026) - Gzip/Plain FASTA I/O, Memory Budget, and Buffer Utilities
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

#ifndef TOLLER_IO_H
#define TOLLER_IO_H

#include <stddef.h>
#include <stdint.h>
#include <stdio.h>

#ifndef TOLLER_FASTASEQ_DEFINED
#define TOLLER_FASTASEQ_DEFINED
#define MAXSEQNAMELEN 200

typedef struct {
    unsigned int length;
    int          composition[26];
    int          nucleotides;
    char         name[MAXSEQNAMELEN];
    char        *sequence;
} FASTASEQUENCE;
#endif

typedef struct TollerReader TollerReader;

typedef struct {
    char  *data;
    size_t len;
    size_t cap;
} TollerBuf;

/* Returns "libdeflate", "zlib", or "none". */
const char *toller_gzip_backend_name(void);

/* Parse size string like "256M", "1GiB", "512K", "67108864". Returns 0 on success. */
int toller_parse_memory_budget(const char *str, uint64_t *out_bytes);

/* Open a plain or gzip/BGZF FASTA input file (or stdin when use_stdin != 0).
 * Returns NULL on open/decompression error and writes a short message to errbuf. */
TollerReader *toller_reader_open(const char *path, int use_stdin,
                                 char *errbuf, size_t errbuf_sz, int *out_errcode);

void toller_reader_close(TollerReader *reader);

/* Load next FASTA sequence with exact TRF v4.09.1 semantics:
 *  1 : sequence loaded and another '>' follows
 *  0 : sequence loaded and EOF reached
 * -1 : invalid format / OOM
 * -2 : FASTA input terminated too early (EOF inside header) */
int toller_load_sequence(TollerReader *reader, FASTASEQUENCE *pseq);

/* Growable byte buffer helpers for deterministic in-memory output capture. */
void toller_buf_init(TollerBuf *b);
void toller_buf_reset(TollerBuf *b);
void toller_buf_free(TollerBuf *b);
int  toller_buf_reserve(TollerBuf *b, size_t extra);
int  toller_buf_append(TollerBuf *b, const void *src, size_t n);
int  toller_buf_putc(TollerBuf *b, char ch);
int  toller_buf_printf(TollerBuf *b, const char *fmt, ...)
#if defined(__GNUC__) || defined(__clang__)
    __attribute__((format(printf, 2, 3)))
#endif
    ;

#endif /* TOLLER_IO_H */
