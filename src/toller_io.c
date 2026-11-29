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

#include "toller_io.h"

#include <ctype.h>
#include <errno.h>
#include <limits.h>
#include <stdarg.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>

#ifdef HAVE_LIBDEFLATE
#include <libdeflate.h>
#endif

#ifdef HAVE_ZLIB
#include <zlib.h>
#endif

#define TOLLER_IO_CHUNK (256u * 1024u)
#define TOLLER_SEQ_INIT_CAP (64u * 1024u)

enum TollerReaderKind {
    TOLLER_KIND_PLAIN = 0,
    TOLLER_KIND_MEM   = 1,
    TOLLER_KIND_ZLIB  = 2
};

struct TollerReader {
    enum TollerReaderKind kind;
    FILE                 *fp;
    int                   owns_fp;

    /* Plain or decompressed output buffer */
    unsigned char        *buf;
    size_t                pos;
    size_t                len;
    size_t                cap;

    int                   has_pushed;
    unsigned char         pushed_byte;
    int                   eof;

#ifdef HAVE_ZLIB
    z_stream              zs;
    int                   zs_init;
    unsigned char        *z_in;
    size_t                z_in_cap;
    int                   z_stream_done;
#endif
};

const char *toller_gzip_backend_name(void) {
#ifdef HAVE_LIBDEFLATE
    return "libdeflate";
#elif defined(HAVE_ZLIB)
    return "zlib";
#else
    return "none";
#endif
}

int toller_parse_memory_budget(const char *str, uint64_t *out_bytes) {
    char    *end = NULL;
    double   val;
    uint64_t mult = 1u;

    if (str == NULL || *str == '\0' || out_bytes == NULL)
        return -1;

    while (isspace((unsigned char)*str))
        str++;
    if (*str == '\0' || *str == '-')
        return -1;

    errno = 0;
    val   = strtod(str, &end);
    if (errno != 0 || end == str || !(val > 0.0))
        return -1;

    while (isspace((unsigned char)*end))
        end++;

    if (*end != '\0') {
        char u[8];
        size_t n = 0;
        while (*end != '\0' && !isspace((unsigned char)*end) && n < sizeof(u) - 1) {
            u[n++] = (char)tolower((unsigned char)*end++);
        }
        u[n] = '\0';
        while (isspace((unsigned char)*end))
            end++;
        if (*end != '\0')
            return -1;

        if (strcmp(u, "b") == 0) {
            mult = 1ull;
        } else if (strcmp(u, "k") == 0 || strcmp(u, "kb") == 0 || strcmp(u, "kib") == 0) {
            mult = 1024ull;
        } else if (strcmp(u, "m") == 0 || strcmp(u, "mb") == 0 || strcmp(u, "mib") == 0) {
            mult = 1024ull * 1024ull;
        } else if (strcmp(u, "g") == 0 || strcmp(u, "gb") == 0 || strcmp(u, "gib") == 0) {
            mult = 1024ull * 1024ull * 1024ull;
        } else if (strcmp(u, "t") == 0 || strcmp(u, "tb") == 0 || strcmp(u, "tib") == 0) {
            mult = 1024ull * 1024ull * 1024ull * 1024ull;
        } else {
            return -1;
        }
    }

    if (val > (double)UINT64_MAX / (double)mult)
        return -1;

    *out_bytes = (uint64_t)(val * (double)mult);
    return (*out_bytes > 0u) ? 0 : -1;
}

#ifdef HAVE_LIBDEFLATE
static uint32_t read_le32(const unsigned char *p) {
    return (uint32_t)p[0] | ((uint32_t)p[1] << 8) |
           ((uint32_t)p[2] << 16) | ((uint32_t)p[3] << 24);
}

static int read_all_with_prefix(FILE *fp, const unsigned char *prefix, size_t prefix_len,
                                unsigned char **out_buf, size_t *out_len) {
    struct stat    st;
    size_t         cap = 65536u;
    size_t         len = 0u;
    unsigned char *buf = NULL;

    if (fstat(fileno(fp), &st) == 0 && S_ISREG(st.st_mode) && st.st_size > 0) {
        size_t sz = (size_t)st.st_size;
        if (sz > cap)
            cap = sz;
    }
    if (cap < prefix_len + 4096u)
        cap = prefix_len + 4096u;

    buf = (unsigned char *)malloc(cap);
    if (buf == NULL)
        return -1;
    if (prefix_len > 0u) {
        memcpy(buf, prefix, prefix_len);
        len = prefix_len;
    }

    for (;;) {
        if (len == cap) {
            size_t new_cap = cap * 2u;
            unsigned char *tmp;
            if (new_cap < cap) {
                free(buf);
                return -1;
            }
            tmp = (unsigned char *)realloc(buf, new_cap);
            if (tmp == NULL) {
                free(buf);
                return -1;
            }
            buf = tmp;
            cap = new_cap;
        }
        size_t n = fread(buf + len, 1u, cap - len, fp);
        len += n;
        if (n == 0u) {
            if (ferror(fp)) {
                free(buf);
                return -1;
            }
            break;
        }
    }

    *out_buf = buf;
    *out_len = len;
    return 0;
}

/* Decompress single-member gzip or multi-member BGZF streams using libdeflate. */
static int decompress_gzip_libdeflate(const unsigned char *in_buf, size_t in_len,
                                      unsigned char **out_buf, size_t *out_len) {
    struct libdeflate_decompressor *d = libdeflate_alloc_decompressor();
    size_t         in_pos  = 0u;
    size_t         out_pos = 0u;
    size_t         out_cap;
    unsigned char *buf;

    if (d == NULL)
        return -1;

    out_cap = (in_len >= 18u) ? (size_t)read_le32(in_buf + in_len - 4u) : 0u;
    if (out_cap < in_len * 4u)
        out_cap = in_len * 4u;
    if (out_cap < 65536u)
        out_cap = 65536u;
    if (out_cap > (size_t)1024u * 1024u * 1024u && out_cap > in_len * 16u)
        out_cap = in_len * 6u;

    buf = (unsigned char *)malloc(out_cap);
    if (buf == NULL) {
        libdeflate_free_decompressor(d);
        return -1;
    }

    while (in_pos < in_len) {
        size_t consumed = 0u;
        size_t produced = 0u;
        enum libdeflate_result res;

        if (out_cap - out_pos < 4096u) {
            size_t new_cap = out_cap * 2u;
            unsigned char *tmp;
            if (new_cap < out_cap) {
                free(buf);
                libdeflate_free_decompressor(d);
                return -1;
            }
            tmp = (unsigned char *)realloc(buf, new_cap);
            if (tmp == NULL) {
                free(buf);
                libdeflate_free_decompressor(d);
                return -1;
            }
            buf     = tmp;
            out_cap = new_cap;
        }

        res = libdeflate_gzip_decompress_ex(
            d, in_buf + in_pos, in_len - in_pos,
            buf + out_pos, out_cap - out_pos,
            &consumed, &produced);

        if (res == LIBDEFLATE_SUCCESS) {
            in_pos += consumed;
            out_pos += produced;
            if (consumed == 0u) {
                free(buf);
                libdeflate_free_decompressor(d);
                return -1;
            }
            /* Tolerate trailing zero padding after valid member (rare bgzf/tools) */
            while (in_pos < in_len && in_buf[in_pos] == 0u)
                in_pos++;
        } else if (res == LIBDEFLATE_INSUFFICIENT_SPACE) {
            size_t new_cap = out_cap * 2u;
            unsigned char *tmp;
            if (new_cap < out_cap) {
                free(buf);
                libdeflate_free_decompressor(d);
                return -1;
            }
            tmp = (unsigned char *)realloc(buf, new_cap);
            if (tmp == NULL) {
                free(buf);
                libdeflate_free_decompressor(d);
                return -1;
            }
            buf     = tmp;
            out_cap = new_cap;
        } else {
            free(buf);
            libdeflate_free_decompressor(d);
            return -1;
        }
    }

    libdeflate_free_decompressor(d);
    *out_buf = buf;
    *out_len = out_pos;
    return 0;
}
#endif

TollerReader *toller_reader_open(const char *path, int use_stdin,
                                 char *errbuf, size_t errbuf_sz, int *out_errcode) {
    FILE          *fp = NULL;
    unsigned char  peek[2];
    size_t         peek_len;
    int            is_gzip = 0;
    TollerReader  *r;

    if (out_errcode != NULL)
        *out_errcode = 0;

    if (use_stdin) {
        fp = stdin;
    } else {
        fp = fopen(path, "rb");
        if (fp == NULL) {
            if (errbuf != NULL && errbuf_sz > 0)
                snprintf(errbuf, errbuf_sz, "%s not found", path);
            if (out_errcode != NULL)
                *out_errcode = -1;
            return NULL;
        }
    }

    peek_len = fread(peek, 1u, 2u, fp);
    if (peek_len == 2u && peek[0] == 0x1fu && peek[1] == 0x8bu) {
        is_gzip = 1;
    }

    r = (TollerReader *)calloc(1u, sizeof(TollerReader));
    if (r == NULL) {
        if (!use_stdin)
            fclose(fp);
        if (errbuf != NULL && errbuf_sz > 0)
            snprintf(errbuf, errbuf_sz, "Insufficient memory opening input");
        if (out_errcode != NULL)
            *out_errcode = -2;
        return NULL;
    }

    if (is_gzip) {
#ifdef HAVE_LIBDEFLATE
        unsigned char *comp_buf = NULL;
        size_t         comp_len = 0u;
        unsigned char *dec_buf  = NULL;
        size_t         dec_len  = 0u;

        if (read_all_with_prefix(fp, peek, peek_len, &comp_buf, &comp_len) != 0) {
            if (!use_stdin)
                fclose(fp);
            free(r);
            if (errbuf != NULL && errbuf_sz > 0)
                snprintf(errbuf, errbuf_sz, "Error reading compressed input");
            if (out_errcode != NULL)
                *out_errcode = -2;
            return NULL;
        }
        if (!use_stdin)
            fclose(fp);

        if (decompress_gzip_libdeflate(comp_buf, comp_len, &dec_buf, &dec_len) != 0) {
            free(comp_buf);
            free(r);
            if (errbuf != NULL && errbuf_sz > 0)
                snprintf(errbuf, errbuf_sz, "Error decompressing gzip input via libdeflate");
            if (out_errcode != NULL)
                *out_errcode = -2;
            return NULL;
        }
        free(comp_buf);

        r->kind    = TOLLER_KIND_MEM;
        r->fp      = NULL;
        r->owns_fp = 0;
        r->buf     = dec_buf;
        r->pos     = 0u;
        r->len     = dec_len;
        r->cap     = dec_len;
        r->eof     = (dec_len == 0u) ? 1 : 0;
        return r;
#elif defined(HAVE_ZLIB)
        r->kind     = TOLLER_KIND_ZLIB;
        r->fp       = fp;
        r->owns_fp  = !use_stdin;
        r->cap      = TOLLER_IO_CHUNK;
        r->buf      = (unsigned char *)malloc(r->cap);
        r->z_in_cap = TOLLER_IO_CHUNK;
        r->z_in     = (unsigned char *)malloc(r->z_in_cap);
        if (r->buf == NULL || r->z_in == NULL) {
            free(r->buf);
            free(r->z_in);
            if (!use_stdin)
                fclose(fp);
            free(r);
            if (errbuf != NULL && errbuf_sz > 0)
                snprintf(errbuf, errbuf_sz, "Insufficient memory for zlib reader");
            if (out_errcode != NULL)
                *out_errcode = -2;
            return NULL;
        }
        memcpy(r->z_in, peek, peek_len);
        r->zs.zalloc   = Z_NULL;
        r->zs.zfree    = Z_NULL;
        r->zs.opaque   = Z_NULL;
        r->zs.next_in  = r->z_in;
        r->zs.avail_in = (uInt)peek_len;
        if (inflateInit2(&r->zs, 16 + MAX_WBITS) != Z_OK) {
            free(r->buf);
            free(r->z_in);
            if (!use_stdin)
                fclose(fp);
            free(r);
            if (errbuf != NULL && errbuf_sz > 0)
                snprintf(errbuf, errbuf_sz, "Error initializing zlib gzip decoder");
            if (out_errcode != NULL)
                *out_errcode = -2;
            return NULL;
        }
        r->zs_init = 1;
        return r;
#else
        if (!use_stdin)
            fclose(fp);
        free(r);
        if (errbuf != NULL && errbuf_sz > 0)
            snprintf(errbuf, errbuf_sz,
                     "Gzip input detected but TollerTR was built without libdeflate or zlib");
        if (out_errcode != NULL)
            *out_errcode = -2;
        return NULL;
#endif
    }

    /* Plain uncompressed FASTA */
    r->kind    = TOLLER_KIND_PLAIN;
    r->fp      = fp;
    r->owns_fp = !use_stdin;
    r->cap     = TOLLER_IO_CHUNK;
    r->buf     = (unsigned char *)malloc(r->cap);
    if (r->buf == NULL) {
        if (!use_stdin)
            fclose(fp);
        free(r);
        if (errbuf != NULL && errbuf_sz > 0)
            snprintf(errbuf, errbuf_sz, "Insufficient memory for input buffer");
        if (out_errcode != NULL)
            *out_errcode = -2;
        return NULL;
    }
    if (peek_len > 0u) {
        memcpy(r->buf, peek, peek_len);
        r->len = peek_len;
    } else {
        r->eof = 1;
    }
    return r;
}

void toller_reader_close(TollerReader *r) {
    if (r == NULL)
        return;
#ifdef HAVE_ZLIB
    if (r->zs_init)
        inflateEnd(&r->zs);
    free(r->z_in);
#endif
    if (r->owns_fp && r->fp != NULL)
        fclose(r->fp);
    free(r->buf);
    free(r);
}

static int toller_reader_refill(TollerReader *r) {
    if (r->eof)
        return 0;

    if (r->kind == TOLLER_KIND_MEM) {
        r->eof = 1;
        return 0;
    }

    if (r->kind == TOLLER_KIND_PLAIN) {
        size_t n = fread(r->buf, 1u, r->cap, r->fp);
        r->pos   = 0u;
        r->len   = n;
        if (n == 0u) {
            r->eof = 1;
            return 0;
        }
        return 1;
    }

#ifdef HAVE_ZLIB
    if (r->kind == TOLLER_KIND_ZLIB) {
        r->pos = 0u;
        r->len = 0u;
        while (r->len == 0u) {
            if (r->zs.avail_in == 0u) {
                size_t n = fread(r->z_in, 1u, r->z_in_cap, r->fp);
                if (n == 0u) {
                    r->eof = 1;
                    return 0;
                }
                r->zs.next_in  = r->z_in;
                r->zs.avail_in = (uInt)n;
            }
            if (r->z_stream_done) {
                /* Multi-member gzip / BGZF: start next member if magic matches */
                if (r->zs.avail_in >= 1u && r->zs.next_in[0] == 0x1fu) {
                    if (inflateReset2(&r->zs, 16 + MAX_WBITS) != Z_OK) {
                        r->eof = 1;
                        return -1;
                    }
                    r->z_stream_done = 0;
                } else {
                    r->eof = 1;
                    return 0;
                }
            }
            r->zs.next_out  = r->buf;
            r->zs.avail_out = (uInt)r->cap;
            int zret        = inflate(&r->zs, Z_NO_FLUSH);
            size_t produced = r->cap - (size_t)r->zs.avail_out;
            if (zret == Z_STREAM_END) {
                r->z_stream_done = 1;
                if (produced > 0u) {
                    r->len = produced;
                    return 1;
                }
                continue;
            }
            if (zret != Z_OK && zret != Z_BUF_ERROR) {
                r->eof = 1;
                return -1;
            }
            if (produced > 0u) {
                r->len = produced;
                return 1;
            }
        }
    }
#endif
    return 0;
}

static inline int toller_getc(TollerReader *r) {
    if (r->has_pushed) {
        r->has_pushed = 0;
        return (int)r->pushed_byte;
    }
    if (r->pos < r->len)
        return (int)r->buf[r->pos++];
    if (toller_reader_refill(r) > 0)
        return (int)r->buf[r->pos++];
    return EOF;
}

static inline void toller_ungetc(TollerReader *r, unsigned char ch) {
    r->has_pushed  = 1;
    r->pushed_byte = ch;
}

int toller_load_sequence(TollerReader *r, FASTASEQUENCE *pseq) {
    int    i, c;
    int    next = -1;
    size_t seq_cap;
    size_t seq_len = 0u;
    char  *seq_buf;

    c = toller_getc(r);
    if (c == EOF || (char)c != '>')
        return -1;

    for (i = 0; i < MAXSEQNAMELEN - 1; i++) {
        c = toller_getc(r);
        if (c == 10 || c == 13) {
            break;
        } else if (c == EOF) {
            return -2;
        } else {
            pseq->name[i] = (char)c;
        }
    }
    pseq->name[i] = '\0';

    if (i == MAXSEQNAMELEN - 1) {
        c = 0;
        while (c != 13 && c != 10 && c != EOF)
            c = toller_getc(r);
    }

    for (i = 0; i < 26; i++)
        pseq->composition[i] = 0;

    seq_cap = TOLLER_SEQ_INIT_CAP;
    seq_buf = (char *)malloc(seq_cap + 1u);
    if (seq_buf == NULL)
        return -1;

    while (c != EOF && (char)c != '>') {
        /* Drain directly from reader buffer in tight chunks */
        if (!r->has_pushed && r->pos < r->len) {
            const unsigned char *src     = r->buf + r->pos;
            size_t               avail   = r->len - r->pos;
            size_t               k       = 0u;
            int                  stopped = 0;

            if (seq_len + avail + 1u > seq_cap) {
                size_t new_cap = seq_cap;
                while (seq_len + avail + 1u > new_cap) {
                    if (new_cap > (size_t)UINT_MAX / 2u) {
                        new_cap = seq_len + avail + 1u;
                        break;
                    }
                    new_cap *= 2u;
                }
                char *tmp = (char *)realloc(seq_buf, new_cap + 1u);
                if (tmp == NULL) {
                    free(seq_buf);
                    return -1;
                }
                seq_buf = tmp;
                seq_cap = new_cap;
            }

            for (k = 0u; k < avail; k++) {
                unsigned char ch = src[k];
                if (ch >= 'A' && ch <= 'Z') {
                    seq_buf[seq_len++] = (char)ch;
                    pseq->composition[ch - 'A']++;
                } else if (ch >= 'a' && ch <= 'z') {
                    unsigned char up = (unsigned char)(ch - ('a' - 'A'));
                    seq_buf[seq_len++] = (char)up;
                    pseq->composition[up - 'A']++;
                } else if (ch == '>') {
                    r->pos += k; /* leave '>' unread in buffer */
                    next    = 1;
                    stopped = 1;
                    break;
                }
            }
            if (stopped)
                break;
            r->pos = r->len;
        }

        c = toller_getc(r);
        if (c == EOF) {
            next = 0;
            break;
        }
        if ((char)c == '>') {
            next = 1;
            toller_ungetc(r, '>');
            break;
        }
        if (seq_len + 2u > seq_cap) {
            size_t new_cap = seq_cap * 2u;
            char  *tmp     = (char *)realloc(seq_buf, new_cap + 1u);
            if (tmp == NULL) {
                free(seq_buf);
                return -1;
            }
            seq_buf = tmp;
            seq_cap = new_cap;
        }
        if (c >= 'A' && c <= 'Z') {
            seq_buf[seq_len++] = (char)c;
            pseq->composition[c - 'A']++;
        } else if (c >= 'a' && c <= 'z') {
            int up = c - ('a' - 'A');
            seq_buf[seq_len++] = (char)up;
            pseq->composition[up - 'A']++;
        }
    }

    seq_buf[seq_len] = '\0';
    pseq->sequence   = seq_buf;
    pseq->length     = (unsigned int)seq_len;
    pseq->nucleotides =
        pseq->composition['A' - 'A'] + pseq->composition['C' - 'A'] +
        pseq->composition['G' - 'A'] + pseq->composition['T' - 'A'];

    return next;
}

void toller_buf_init(TollerBuf *b) {
    b->data = NULL;
    b->len  = 0u;
    b->cap  = 0u;
}

void toller_buf_reset(TollerBuf *b) {
    b->len = 0u;
}

void toller_buf_free(TollerBuf *b) {
    free(b->data);
    b->data = NULL;
    b->len  = 0u;
    b->cap  = 0u;
}

int toller_buf_reserve(TollerBuf *b, size_t extra) {
    if (b->len + extra <= b->cap)
        return 0;
    size_t new_cap = (b->cap == 0u) ? 4096u : b->cap;
    while (new_cap < b->len + extra) {
        if (new_cap > SIZE_MAX / 2u) {
            new_cap = b->len + extra;
            break;
        }
        new_cap *= 2u;
    }
    char *tmp = (char *)realloc(b->data, new_cap);
    if (tmp == NULL)
        return -1;
    b->data = tmp;
    b->cap  = new_cap;
    return 0;
}

int toller_buf_append(TollerBuf *b, const void *src, size_t n) {
    if (n == 0u)
        return 0;
    if (toller_buf_reserve(b, n) != 0)
        return -1;
    memcpy(b->data + b->len, src, n);
    b->len += n;
    return 0;
}

int toller_buf_putc(TollerBuf *b, char ch) {
    if (toller_buf_reserve(b, 1u) != 0)
        return -1;
    b->data[b->len++] = ch;
    return 0;
}

int toller_buf_printf(TollerBuf *b, const char *fmt, ...) {
    va_list ap, ap2;
    int     need;

    if (toller_buf_reserve(b, 256u) != 0)
        return -1;

    va_start(ap, fmt);
    va_copy(ap2, ap);
    need = vsnprintf(b->data + b->len, b->cap - b->len, fmt, ap);
    va_end(ap);
    if (need < 0) {
        va_end(ap2);
        return -1;
    }
    if ((size_t)need >= b->cap - b->len) {
        if (toller_buf_reserve(b, (size_t)need + 1u) != 0) {
            va_end(ap2);
            return -1;
        }
        vsnprintf(b->data + b->len, b->cap - b->len, fmt, ap2);
    }
    va_end(ap2);
    b->len += (size_t)need;
    return 0;
}
