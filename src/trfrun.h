/*
Tandem Repeats Finder
Copyright (C) 1999-2020 Gary Benson

Modified in TollerTR 0.1.0rc1 (2026): native libdeflate/zlib .fa.gz reader,
deterministic persistent fork() multi-contig worker pool (-T/--threads),
Advisory --memory-budget planning, on-demand chunked DP matrix allocation,
and fast buffered .dat/-ngs/.mask output formatting.

This file is part of TollerTR, a modified version of Tandem Repeats Finder (TRF).

TRF is free software: you can redistribute it and/or modify
it under the terms of the GNU Affero General Public License as
published by the Free Software Foundation, either version 3 of
the License, or (at your option) any later version.

TRF is distributed in the hope that it will be useful, but
WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See
the GNU Affero General Public License for more details.

You should have received a copy of the GNU Affero General Public
License along with TRF.  If not, see <https://www.gnu.org/licenses/>.
*/

/**************************************************************
 *   trfrun.h :  This file contains the code that calls the TRF
 *               algorithm.
 *               It declares all the variables that control how
 *               the program runs and where the output is saved.
 *               If the input file contains more than one
 *               sequence then the input in broken into single
 *               sequences by the control routine and fed to the
 *               algorithm one sequence at a time.
 *               The output is assembled by the control routine
 *               as described in the file readme.txt
 *
 *                                           December 10, 2001
 *


 Last updated Dec 14,2004
 ***************************************************************/

#ifndef TRFRUN_H
#define TRFRUN_H

#include <stdio.h>
#include <stdlib.h>

/* Added by Yozen to explicitly include header for windows GUI definitons on Jan
 * 25, 2016 */
#ifdef WINDOWSGUI
#include <windows.h>
#include <windef.h>
#include <winuser.h>
#endif

/* These declarations moved by Yevgeniy Gelfand on Jan 27, 2010  */
/* To have smaller sequences not send results */
/* to disc to improve performance             */

/* define Index List structure */

struct index_list {
    int   count;   /* indicates order in original file */
    char  ref[45]; /* records label for linking */
    int   first;   /* first index */
    int   last;    /* last index */
    int   period;  /* period size */
    float copies;  /* number of copies */
    int   size;    /* consensus size */
    int   matches;
    int   indels;
    int   score;
    int   acount;
    int   ccount;
    int   gcount;
    int   tcount;
    float entropy;
    char *pattern;

    struct index_list *next;
};
typedef struct index_list IL;

IL *GlobalIndexList     = NULL;
IL *GlobalIndexListTail = NULL;

void FreeList( IL *headptr );

/* end of changes  on Jan 27, 2010  */

#include "tr30dat.h"
#include "tr30dat.c"
#include "trfclean.h"
#include "toller_io.h"
#include "toller_parallel.h"

#ifndef _MAX_PATH
#define _MAX_PATH 4096
#endif

// how much memory to allocate at first when loading a sequence
// (added by Eugene Scherba, 2010-02-16)
#define MEMBLOCK ( 10 * 1024 * 1024 )

int LoadSequenceFromFileEugene(
  FASTASEQUENCE *pseq, FILE *fp ); /* may use stdin and better file reading for
                                      handling large files over 2GB */
int LoadSequenceFromFileBenson( FASTASEQUENCE *pseq,
  FILE *fp ); /* old function, uses filepos, 32bit version of this would not
                 process a file over 2GB properly */
int  TRFControlRoutine( void );
void TRF( FASTASEQUENCE *pseq );
void PrintError( const char *errortext );
void PrintProgress( const char *progresstext );
void SetProgressBar( void );

#ifdef UNIXGUI
extern void set_progress_bar( double fraction );
#endif

static int TollerFormatDatToBuffer( IL *list, const FASTASEQUENCE *seq,
  int include_file_header, TollerBuf *out ) {
    IL *lpointer;
    const char *seq1 = seq->sequence - 1;
    int seq_len      = (int) seq->length;

    if ( include_file_header && paramset.ngs != 1 ) {
        if ( toller_buf_printf( out,
               "Tandem Repeats Finder Program written by:\n\n"
               "Gary Benson\n"
               "Program in Bioinformatics\n"
               "Boston University\n"
               "Version %s\n",
               versionstring ) != 0 )
            return -1;
    }

    if ( paramset.ngs ) {
        if ( list != NULL ) {
            if ( toller_buf_printf( out, "@%s\n", seq->name ) != 0 )
                return -1;
        }
    } else {
        if ( toller_buf_printf( out,
               "\n\nSequence: %s\n\n\n\nParameters: %d %d %d %d %d %d %d\n\n\n",
               seq->name, paramset.match, paramset.mismatch, paramset.indel,
               paramset.PM, paramset.PI, paramset.minscore,
               paramset.maxperiod ) != 0 )
            return -1;
    }

    for ( lpointer = list; lpointer != NULL; lpointer = lpointer->next ) {
        if ( toller_buf_printf( out,
               "%d %d %d %.1f %d %d %d %d %d %d %d %d %.2f %s ",
               lpointer->first, lpointer->last, lpointer->period,
               lpointer->copies, lpointer->size, lpointer->matches,
               lpointer->indels, lpointer->score, lpointer->acount,
               lpointer->ccount, lpointer->gcount, lpointer->tcount,
               lpointer->entropy, lpointer->pattern ) != 0 )
            return -1;

        if ( lpointer->last >= lpointer->first ) {
            if ( toller_buf_append( out, seq1 + lpointer->first,
                   (size_t)( lpointer->last - lpointer->first + 1 ) ) != 0 )
                return -1;
        }

        if ( paramset.ngs ) {
            int flankstart = max( 1, lpointer->first - 50 );
            int flankend   = min( seq_len, lpointer->last + 50 );

            if ( toller_buf_putc( out, ' ' ) != 0 )
                return -1;
            if ( lpointer->first == 1 ) {
                if ( toller_buf_putc( out, '.' ) != 0 )
                    return -1;
            } else {
                if ( toller_buf_append( out, seq1 + flankstart,
                       (size_t)( lpointer->first - flankstart ) ) != 0 )
                    return -1;
            }

            if ( toller_buf_putc( out, ' ' ) != 0 )
                return -1;
            if ( lpointer->last == seq_len ) {
                if ( toller_buf_putc( out, '.' ) != 0 )
                    return -1;
            } else {
                if ( toller_buf_append( out, seq1 + lpointer->last + 1,
                       (size_t)( flankend - lpointer->last ) ) != 0 )
                    return -1;
            }
        }

        if ( toller_buf_putc( out, '\n' ) != 0 )
            return -1;
    }
    return 0;
}

static void toller_copy_str( char *dst, size_t dst_sz, const char *src ) {
    size_t n;
    if ( dst_sz == 0u )
        return;
    n = strlen( src );
    if ( n >= dst_sz )
        n = dst_sz - 1u;
    memcpy( dst, src, n );
    dst[n] = '\0';
}

typedef struct {
    char  prefix[_MAX_PATH];
    char  paramstring[128];
    FILE *destdfp;
    FILE *destmfp;
    FILE *desthfp;
    int   foundsome;
} TollerMultiCtx;

static int TollerWorkerExec( int ordinal, const FASTASEQUENCE *seq,
  TollerBuf *dat_out, TollerBuf *mask_out, int *out_repeat_count,
  void *user_ctx ) {
    TollerMultiCtx *ctx = (TollerMultiCtx *) user_ctx;
    char            input[_MAX_PATH + 32];
    char            outh[_MAX_PATH + 192];
    char            line[_MAX_PATH + 192];
    FASTASEQUENCE   local_seq = *seq;

    snprintf( hsequence, sizeof( hsequence ), "Sequence: %s\n", local_seq.name );
    snprintf( hlength, sizeof( hlength ), "Length:  %u", local_seq.length );

    snprintf( input, sizeof( input ), "%s.s%d", ctx->prefix, ordinal );
    toller_copy_str(
      paramset.inputfilename, sizeof( paramset.inputfilename ), input );
    toller_copy_str(
      paramset.outputprefix, sizeof( paramset.outputprefix ), input );
    paramset.multisequencefile = 1;
    paramset.sequenceordinal   = ordinal;
    paramset.quiet_progress    = 1;

    counterInSeq = 0;
    TRF( &local_seq );

    if ( paramset.datafile ) {
        if ( TollerFormatDatToBuffer(
               GlobalIndexList, &local_seq, ( ordinal == 1 ), dat_out ) != 0 ) {
            FreeList( GlobalIndexList );
            GlobalIndexList     = NULL;
            GlobalIndexListTail = NULL;
            return -1;
        }
    }

    if ( !paramset.HTMLoff && paramset.outputcount == 0 ) {
        snprintf( outh, sizeof( outh ), "%s.%s.1.html", input,
          ctx->paramstring );
        remove( outh );
        snprintf( line, sizeof( line ), "%s.%s.1.txt.html", input,
          ctx->paramstring );
        remove( line );
    }

    if ( paramset.maskedfile ) {
        if ( FormatMaskedToBuffer( GlobalIndexList, Sequence, local_seq.length,
               local_seq.name, mask_out ) != 0 ) {
            FreeList( GlobalIndexList );
            GlobalIndexList     = NULL;
            GlobalIndexListTail = NULL;
            return -1;
        }
    }

    *out_repeat_count = paramset.outputcount;

    FreeList( GlobalIndexList );
    GlobalIndexList     = NULL;
    GlobalIndexListTail = NULL;
    return 0;
}

static int TollerParentEmit( int ordinal, const char *seq_name,
  int repeat_count, const char *dat_bytes, size_t dat_len,
  const char *mask_bytes, size_t mask_len, void *user_ctx ) {
    TollerMultiCtx *ctx = (TollerMultiCtx *) user_ctx;

    if ( paramset.datafile && dat_len > 0u ) {
        if ( fwrite( dat_bytes, 1u, dat_len, ctx->destdfp ) != dat_len )
            return -1;
    }

    if ( !paramset.HTMLoff && repeat_count > 0 ) {
        char outh[_MAX_PATH + 192];
        snprintf( outh, sizeof( outh ), "%s.s%d.%s.1.html", ctx->prefix,
          ordinal, ctx->paramstring );
        fprintf( ctx->desthfp,
          "<TR><TD><CENTER>%d</CENTER></TD>"
          "<TD><CENTER><A TARGET=\"%s\" HREF=\"%s\">%s</A>"
          "</CENTER></TD><TD><CENTER>%d</CENTER></TD></TR>",
          ordinal, outh, outh, seq_name, repeat_count );
        ctx->foundsome = 1;
    }

    if ( paramset.maskedfile && mask_len > 0u ) {
        if ( fwrite( mask_bytes, 1u, mask_len, ctx->destmfp ) != mask_len )
            return -1;
    }

    return 0;
}

/***********************************************
 *   This routine can act on a multiple-sequence
 *   file and calls TRF() routine as many times
 *   as it needs to.
 ************************************************/

int TRFControlRoutine( void ) {
    TollerReader *reader;
    FILE *        destmfp = NULL, *destdfp = NULL, *desthfp = NULL;
    char          source[_MAX_PATH], input[_MAX_PATH + 32], prefix[_MAX_PATH],
      destm[_MAX_PATH + 192], destd[_MAX_PATH + 192], desth[_MAX_PATH + 192],
      paramstring[128], outh[_MAX_PATH + 192];
    int           i, loadstatus, foundsome = 0;
    int           eff_workers = 1;
    unsigned int  eff_maxwrap = paramset.maxwraplength;
    char          line[_MAX_PATH + 192];
    int           open_err = 0;
    FASTASEQUENCE seq;

    /* save names locally so they can be replaced later */
    toller_copy_str( source, sizeof( source ), paramset.inputfilename );
    toller_copy_str( prefix, sizeof( prefix ), paramset.outputprefix );

    /* Apply Advisory --memory-budget resource planning */
    toller_plan_resources( paramset.threads, paramset.memory_budget_bytes,
      paramset.maxwraplength, &eff_workers, &eff_maxwrap );
    paramset.maxwraplength = eff_maxwrap;

    /* open plain or gzip/BGZF input stream */
    reader = toller_reader_open(
      source, paramset.use_stdin, line, sizeof( line ), &open_err );
    if ( reader == NULL ) {
        PrintError( line );
        paramset.endstatus = ( open_err == -1 ) ? CTRL_BADFNAME : CTRL_BADFORMAT;
        paramset.running   = 0;
        return paramset.endstatus;
    }

    /* get the first sequence */
    if ( paramset.ngs != 1 )
        PrintProgress( "Loading sequence..." );

    loadstatus = toller_load_sequence( reader, &seq );

    if ( loadstatus < 0 ) {
        if ( loadstatus == -2 )
            PrintError( "FASTA input terminated too early" );
        PrintError( "Error while loading sequence" );
        paramset.endstatus = CTRL_BADFORMAT; /* ok for now */
        paramset.running   = 0;
        toller_reader_close( reader );
        return CTRL_BADFORMAT;
    }

    /* generate the parameter string to be used in file names */
    snprintf( paramstring, sizeof( paramstring ), "%d.%d.%d.%d.%d.%d.%d",
      paramset.match, paramset.mismatch, paramset.indel, paramset.PM,
      paramset.PI, paramset.minscore, paramset.maxperiod );

    snprintf( hparameters, sizeof( hparameters ),
      "Parameters: %d %d %d %d %d %d %d\n", paramset.match, paramset.mismatch,
      paramset.indel, paramset.PM, paramset.PI, paramset.minscore,
      paramset.maxperiod );

    /* based on number of sequences in file use different approach */
    if ( loadstatus == 0 ) /* only one sequence in file */
    {
        TollerBuf dat_buf;
        TollerBuf mask_buf;

        snprintf( hsequence, sizeof( hsequence ), "Sequence: %s\n", seq.name );
        snprintf( hlength, sizeof( hlength ), "Length:  %u", seq.length );

        paramset.multisequencefile = 0;
        paramset.sequenceordinal   = 1;
        /* call trf and return */
        counterInSeq = 0;
        TRF( &seq );

        if ( paramset.datafile ) {
            if ( paramset.ngs ) {
                destdfp = stdout;
            } else {
                snprintf( destd, sizeof( destd ), "%s.%s.dat", prefix,
                  paramstring );
                destdfp = fopen( destd, "w" );
                if ( destdfp == NULL ) {
                    PrintError( "Unable to open data file for writing in "
                                "TRFControlRoutine routine!" );
                    exit( -1 );
                }
            }

            toller_buf_init( &dat_buf );
            if ( TollerFormatDatToBuffer( GlobalIndexList, &seq, 1, &dat_buf ) !=
                 0 ) {
                PrintError( "Insufficient memory formatting data output" );
                exit( -1 );
            }
            if ( dat_buf.len > 0u )
                fwrite( dat_buf.data, 1u, dat_buf.len, destdfp );
            toller_buf_free( &dat_buf );
        }

        if ( paramset.maskedfile ) {
            snprintf( destm, sizeof( destm ), "%s.%s.mask", prefix, paramstring );
            destmfp = fopen( destm, "w" );
            if ( destmfp == NULL ) {
                PrintError( "Unable to open output file for writing in "
                            "MakeMaskedFile routine!" );
                exit( -1 );
            }
            toller_buf_init( &mask_buf );
            if ( FormatMaskedToBuffer(
                   GlobalIndexList, Sequence, seq.length, seq.name, &mask_buf ) !=
                 0 ) {
                PrintError( "Insufficient memory formatting masked output" );
                exit( -1 );
            }
            if ( mask_buf.len > 0u )
                fwrite( mask_buf.data, 1u, mask_buf.len, destmfp );
            toller_buf_free( &mask_buf );
            fclose( destmfp );
        }

        FreeList( GlobalIndexList );
        GlobalIndexList     = NULL;
        GlobalIndexListTail = NULL;

        free( seq.sequence );
        toller_reader_close( reader );

        if ( destdfp ) {
            if ( destdfp == stdout )
                fflush( stdout );
            else
                fclose( destdfp );
            destdfp = NULL;
        }

        paramset.endstatus = CTRL_SUCCESS;
        paramset.running   = 0;
        return 1;
    }
    paramset.multisequencefile = 1;
    paramset.sequenceordinal   = 1;

    /*********************************************************
     *   if there are more files need to produce sumary-style
     *   output.
     **********************************************************/

    /* open sumary table file */
    snprintf( desth, sizeof( desth ), "%s.%s.summary.html", prefix, paramstring );
    if ( !paramset.HTMLoff ) {
        desthfp = fopen( desth, "w" );
        if ( desthfp == NULL ) {
            PrintError( "Unable to open summary file for writing in "
                        "TRFControlRoutine routine!" );
            exit( -1 );
        }
    }

    /* open masked file if requested */
    if ( paramset.maskedfile ) {
        snprintf( destm, sizeof( destm ), "%s.%s.mask", prefix, paramstring );
        destmfp = fopen( destm, "w" );
        if ( destmfp == NULL ) {
            PrintError( "Unable to open masked file for writing in "
                        "TRFControlRoutine routine!" );
            exit( -1 );
        }
    }
    /* open datafile if requested */
    if ( paramset.datafile ) {
        if ( paramset.ngs ) {
            destdfp = stdout;
        } else {
            snprintf( destd, sizeof( destd ), "%s.%s.dat", prefix, paramstring );
            destdfp = fopen( destd, "w" );
            if ( destdfp == NULL ) {
                PrintError( "Unable to open data file for writing in "
                            "TRFControlRoutine routine!" );
                exit( -1 );
            }
        }
    }

    if ( !paramset.HTMLoff ) {
        /* start output of sumary file */
        fprintf( desthfp, "<HTML>" );
        fprintf( desthfp, "<HEAD>" );
        fprintf( desthfp, "<TITLE>Output Summary</TITLE>" );
        /* fprintf(desthfp,"<BASE TARGET=\"Table\">"); */
        fprintf( desthfp, "</HEAD>" );
        fprintf( desthfp, "<BODY bgcolor=\"#FBF8BC\">" );
        fprintf( desthfp, "<PRE>" );

        fprintf(
          desthfp, "\nTandem Repeats Finder Program written by:<CENTER>" );
        fprintf( desthfp, "\nGary Benson" );
        fprintf( desthfp, "\nProgram in Bioinformatics" );
        fprintf( desthfp, "\nBoston University" );
        fprintf( desthfp, "\nVersion %s</CENTER>\n", versionstring );
        fprintf(
          desthfp, "\nPlease cite:\nG. Benson,\n\"Tandem repeats finder: a "
                   "program to analyze DNA sequences\"\nNucleic Acid "
                   "Research(1999)\nVol. 27, No. 2, pp. 573-580.\n" );

        fprintf( desthfp, "\n\n<B>Multiple Sequence Summary</B>\n\n" );
        fprintf( desthfp, "Only sequences containing repeats are shown!\n\n" );
        fprintf(
          desthfp, "Click on sequence description to view repeat table.\n\n" );

        /* print beginning of table */
        fprintf( desthfp, "<TABLE BORDER=1 CELLSPACING=0 CELLPADDING=0>\n" );
        fprintf( desthfp,
          "<TR><TD WIDTH=80><CENTER>Sequence\nIndex</CENTER></TD>"
          "<TD WIDTH=400><CENTER>Sequence\nDescription</CENTER></TD>"
          "<TD WIDTH=80><CENTER>Number of\nRepeats</CENTER></TD>"
          "</TR>\n" );
    }

    if ( eff_workers > 1 ) {
        TollerMultiCtx mctx;
        int            n_done;

        memset( &mctx, 0, sizeof( mctx ) );
        snprintf( mctx.prefix, sizeof( mctx.prefix ), "%s", prefix );
        snprintf(
          mctx.paramstring, sizeof( mctx.paramstring ), "%s", paramstring );
        mctx.destdfp   = destdfp;
        mctx.destmfp   = destmfp;
        mctx.desthfp   = desthfp;
        mctx.foundsome = 0;

        n_done = toller_run_parallel( reader, &seq, eff_workers,
          paramset.memory_budget_bytes, TollerWorkerExec, TollerParentEmit,
          &mctx );
        if ( n_done < 0 ) {
            PrintError( "Error while processing sequences in parallel workers" );
            toller_reader_close( reader );
            if ( paramset.maskedfile && destmfp )
                fclose( destmfp );
            if ( paramset.datafile && destdfp && destdfp != stdout )
                fclose( destdfp );
            if ( !paramset.HTMLoff && desthfp )
                fclose( desthfp );
            paramset.endstatus = CTRL_BADFORMAT;
            paramset.running   = 0;
            return CTRL_BADFORMAT;
        }
        i         = n_done;
        foundsome = mctx.foundsome;
    } else {
        TollerBuf dat_buf;
        TollerBuf mask_buf;

        toller_buf_init( &dat_buf );
        toller_buf_init( &mask_buf );

        /******************************************
         *   process every sequence in file (single-worker fast path)
         *******************************************/
        i = 1;
        for ( ;; ) {
            snprintf(
              hsequence, sizeof( hsequence ), "Sequence: %s\n", seq.name );
            snprintf( hlength, sizeof( hlength ), "Length:  %u", seq.length );

            /* set the prefix to be used for naming of output */
            snprintf( input, sizeof( input ), "%s.s%d", prefix, i );
            toller_copy_str(
              paramset.inputfilename, sizeof( paramset.inputfilename ), input );
            toller_copy_str(
              paramset.outputprefix, sizeof( paramset.outputprefix ), input );

            /* call the tandem repeats finder routine */
            counterInSeq = 0;
            TRF( &seq );

            if ( paramset.datafile ) {
                toller_buf_reset( &dat_buf );
                if ( TollerFormatDatToBuffer(
                       GlobalIndexList, &seq, ( i == 1 ), &dat_buf ) != 0 ) {
                    PrintError( "Insufficient memory formatting data output" );
                    exit( -1 );
                }
                if ( dat_buf.len > 0u )
                    fwrite( dat_buf.data, 1u, dat_buf.len, destdfp );
            }

            if ( !paramset.HTMLoff ) {
                /* print table rows based on repeat count */
                snprintf( outh, sizeof( outh ), "%s.%s.1.html", input,
                  paramstring );
                if ( paramset.outputcount > 0 ) {
                    /* print a table raw to the summary table */
                    fprintf( desthfp,
                      "<TR><TD><CENTER>%d</CENTER></TD>"
                      "<TD><CENTER><A TARGET=\"%s\" HREF=\"%s\">%s</A>"
                      "</CENTER></TD><TD><CENTER>%d</CENTER></TD></TR>",
                      i, outh, outh, seq.name, paramset.outputcount );
                    foundsome = 1;
                } else {
                    /* remove html files if no output in it */
                    remove( outh );
                    snprintf( line, sizeof( line ), "%s.%s.1.txt.html", input,
                      paramstring );
                    remove( line );
                }
            }

            if ( paramset.maskedfile ) {
                toller_buf_reset( &mask_buf );
                if ( FormatMaskedToBuffer( GlobalIndexList, Sequence,
                       seq.length, seq.name, &mask_buf ) != 0 ) {
                    PrintError(
                      "Insufficient memory formatting masked output" );
                    exit( -1 );
                }
                if ( mask_buf.len > 0u )
                    fwrite( mask_buf.data, 1u, mask_buf.len, destmfp );
            }

            FreeList( GlobalIndexList );
            GlobalIndexList     = NULL;
            GlobalIndexListTail = NULL;

            /* free the data associated with the sequence */
            free( seq.sequence );

            /* if more sequences load and repeat */
            if ( loadstatus > 0 ) {
                if ( paramset.ngs != 1 )
                    PrintProgress( "Loading sequence file..." );

                loadstatus = toller_load_sequence( reader, &seq );
                if ( loadstatus < 0 ) {
                    if ( loadstatus == -2 )
                        PrintError( "FASTA input terminated too early" );
                    PrintError( "Error while loading sequence" );
                    toller_buf_free( &dat_buf );
                    toller_buf_free( &mask_buf );
                    toller_reader_close( reader );
                    if ( paramset.maskedfile && destmfp )
                        fclose( destmfp );
                    if ( paramset.datafile && destdfp && destdfp != stdout )
                        fclose( destdfp );
                    if ( !paramset.HTMLoff && desthfp )
                        fclose( desthfp );
                    paramset.endstatus = CTRL_BADFORMAT;
                    paramset.running   = 0;
                    return CTRL_BADFORMAT;
                }

                paramset.sequenceordinal++;
                i++;
            } else {
                break;
            }
        }

        toller_buf_free( &dat_buf );
        toller_buf_free( &mask_buf );
    }

    if ( !paramset.HTMLoff ) {
        /* close table and html body */
        fprintf( desthfp, "\n</TABLE>\n" );
        if ( !foundsome ) {
            fprintf( desthfp, "\nNo Repeats Found!<BR>" );
        }
        fprintf( desthfp, "\n</BODY></HTML>\n" );
    }

    /* close files */
    toller_reader_close( reader );
    if ( paramset.maskedfile )
        fclose( destmfp );
    if ( paramset.datafile ) {
        if ( destdfp == stdout )
            fflush( stdout );
        else
            fclose( destdfp );
    }

    if ( !paramset.HTMLoff )
        fclose( desthfp );

    /* set output file name to the summary table */
    toller_copy_str(
      paramset.outputfilename, sizeof( paramset.outputfilename ), desth );

    paramset.endstatus = CTRL_SUCCESS;
    paramset.running   = 0;
    return i;
}

/*************************************************
 *   This routine acts on single-sequence files and
 *   is used by the control routine above.
 **************************************************/
void TRF( FASTASEQUENCE *pseq ) {
    int  i; /* used at the end to free memory */
    char htmlstring[_MAX_PATH + 256], txtstring[_MAX_PATH + 256],
      paramstring[128], datstring[_MAX_PATH + 256], maskstring[_MAX_PATH + 256],
      messagebuffer[100];

    /* added Nov 1, 2012 by Y. Gelfand */
    init_bestperiodlist();

    /*  Set global print_flanking that controls the generation of flanking */
    print_flanking = paramset.flankingsequence;

    /* allocate memory for file names */
    if ( paramset.ngs != 1 && !paramset.quiet_progress )
        PrintProgress( "Allocating Memory..." );

    /* change made for NGS data analysis */
    /* G. Benson */
    /* 1.26.10 */
    /* make MAXWRAPLENGTH = 1000 for smaller for small sequences */
    maxwraplength = min( paramset.maxwraplength, pseq->length );

    /* On-demand chunked DP matrix and AlignPair allocation (TollerTR 0.1.0rc1) */
    toller_dp_init( maxwraplength );
    toller_alignpair_init();

    /* set algorithm's parameters */
    Alpha       = paramset.match;
    Beta        = -paramset.mismatch;
    Delta       = -paramset.indel;
    PM          = paramset.PM;
    PI          = paramset.PI;
    Minscore    = paramset.minscore;
    MaxPeriod   = paramset.maxperiod;
    MAXDISTANCE = MAXPATTERNSIZE = paramset.maxperiod;
    if ( MAXDISTANCE < 500 ) {
        MAXDISTANCE = MAXPATTERNSIZE = 500;
    }

    MAXDISTANCE = MAXPATTERNSIZE =
      min( MAXDISTANCE, (int) ( pseq->length * .6 ) );
    MAXDISTANCE = MAXPATTERNSIZE = max( MAXDISTANCE, 200 );

    /* generate the parameter string to be used in file names */
    snprintf( paramstring, sizeof( paramstring ), "%d.%d.%d.%d.%d.%d.%d",
      paramset.match, paramset.mismatch, paramset.indel, paramset.PM,
      paramset.PI, paramset.minscore, paramset.maxperiod );

    Reportmin       = 0;
    ldong           = 0;
    Rows            = 0;
    Totalcharacters = 0;
    Test            = 1;

    /* print the names of the files */
    snprintf( htmlstring, sizeof( htmlstring ), "%s.%s.html",
      paramset.outputprefix, paramstring );
    snprintf( txtstring, sizeof( txtstring ), "%s.%s.txt.html",
      paramset.outputprefix, paramstring );
    snprintf( datstring, sizeof( datstring ), "%s.%s.dat",
      paramset.outputprefix, paramstring );
    snprintf( maskstring, sizeof( maskstring ), "%s.%s.mask",
      paramset.outputprefix, paramstring );

    /* start txt file */
    if ( !paramset.HTMLoff ) {
        Fptxt = fopen( txtstring, "w" );
        if ( Fptxt == NULL ) {
            PrintError(
              "Unable to open alignment file for writing in TRF() routine!" );
            exit( -1 );
        }

        fprintf( Fptxt, "<HTML>" );
        fprintf( Fptxt, "<HEAD>" );
        fprintf( Fptxt, "<TITLE>%s</TITLE>", txtstring );
        fprintf( Fptxt, "</HEAD>" );
        fprintf( Fptxt, "<BODY bgcolor=\"#FBF8BC\">" );
        fprintf( Fptxt, "<PRE>" );

        fprintf( Fptxt, "\nTandem Repeats Finder Program written by:" );
        fprintf( Fptxt, "\n\n                 Gary Benson" );
        fprintf( Fptxt, "\n      Program in Bioinformatics" );
        fprintf( Fptxt, "\n          Boston University" );
        fprintf( Fptxt, "\n\nVersion %s", versionstring );

        fprintf( Fptxt,
          "\n\nSequence: %s\n\nParameters: %d %d %d %d %d %d %d\n", pseq->name,
          paramset.match, paramset.mismatch, paramset.indel, paramset.PM,
          paramset.PI, paramset.minscore, paramset.maxperiod );
    }

    if ( paramset.ngs != 1 && !paramset.quiet_progress )
        PrintProgress( "Initializing data structures..." );

    Distance = new_distancelist();
    clear_distancelist( Distance );
    Tag    = newTags( MAXDISTANCE / TAGSEP + 1 );
    Toptag = (int) ceil( MAXDISTANCE / TAGSEP );
    init_links();

    init_index();
    /* init_distanceseenlist(); */
    /* modified 5/23/05 G. Benson */
    init_distanceseenarray();

    if ( paramset.ngs != 1 && !paramset.quiet_progress )
        PrintProgress( "Computing TR Model Statistics..." );

    init_and_fill_coin_toss_stats2000_with_4tuplesizes();

    /* over allocate statistics_distance array to prevent spill in alignments
       with execive insertion counts Jan 07, 2003 */
    Statistics_Distance = (int *) calloc( 4 * MAXDISTANCE, sizeof( int ) );
    if ( Statistics_Distance == NULL ) {
        PrintError( "Unable to allocate memory for Statistics_Distance array" );
        exit( -3 );
    }

    /* set the sequence pointer. more global vars! */
    Sequence = pseq->sequence - 1; /* start one character before */
    Length   = pseq->length;

    if ( !paramset.HTMLoff ) {
        fprintf( Fptxt, "\n\nLength: %d", Length );
        fprintf( Fptxt, "\nACGTcount: A:%3.2f, C:%3.2f, G:%3.2f, T:%3.2f\n\n",
          (double) pseq->composition['A' - 'A'] / Length,
          (double) pseq->composition['C' - 'A'] / Length,
          (double) pseq->composition['G' - 'A'] / Length,
          (double) pseq->composition['T' - 'A'] / Length );

        if ( ( pseq->length - pseq->nucleotides ) > 0 ) {
            fprintf( Fptxt,
              "Warning! %d characters in sequence are not A, C, G, or T\n\n",
              ( pseq->length - pseq->nucleotides ) );
        }
    }

    Totalcharacters += Length;
    WDPcount = 0;

    /* G. Benson 1/28/2004 */
    /* following four memory allocations increased to avoid memory error when
       consensus length exceeds MAXDISTANCE after returning from
       get_consensus(d) */

    Criteria_count = (int *) calloc( 2 * ( MAXDISTANCE + 1 ), sizeof( int ) );
    if ( Criteria_count == NULL ) {
        PrintError( "Unable to allocate Criteria_count" );
        exit( -4 );
    }
    Consensus_count = (int *) calloc( 2 * ( MAXDISTANCE + 1 ), sizeof( int ) );
    if ( Consensus_count == NULL ) {
        PrintError( "Unable to allocate memory for Consensus_count" );
        exit( -5 );
    }
    Cell_count = (double *) calloc( 2 * ( MAXDISTANCE + 1 ), sizeof( double ) );
    if ( Cell_count == NULL ) {
        PrintError( "Unable to allocate memory for Cell_count" );
        exit( -6 );
    }
    Outputsize_count = (int *) calloc( 2 * ( MAXDISTANCE + 1 ), sizeof( int ) );
    if ( Outputsize_count == NULL ) {
        PrintError( "Unable to allocate memory for Outputsize_count" );
        exit( -7 );
    }

    if ( paramset.multisequencefile ) {
        snprintf( messagebuffer, sizeof( messagebuffer ),
          "Scanning Sequence %d...", paramset.sequenceordinal );
        if ( paramset.ngs != 1 && !paramset.quiet_progress )
            PrintProgress( messagebuffer );
    } else if ( paramset.ngs != 1 && !paramset.quiet_progress ) {
        PrintProgress( "Scanning..." );
    }

    clear_distancelist( Distance );

    newtupbo(); /* this is the main function of the algorithm */

    Cell_total = 0;
    for ( i = MAXDISTANCE; i >= 1; i-- ) {
        Cell_total += Cell_count[i];
        if ( i <= SMALLDISTANCE )
            Wasted_total +=
              ( Criteria_count[i] + Consensus_count[i] ) * i * i * 2;
        else
            Wasted_total += ( Criteria_count[i] + Consensus_count[i] ) * i *
                            ( 2 * d_range( i ) + 1 ) * 2;
    }

    if ( !paramset.HTMLoff ) {
        fprintf( Fptxt, "Done.\n" );
        fprintf( Fptxt, "</PRE>" );
        fprintf( Fptxt, "</BODY>" );
        fprintf( Fptxt, "</HTML>" );
        fclose( Fptxt );
    }

    /****************************************************************
     * The following memory deallocations where not originally
     * implemented. There may still exist some marginal memory leaks
     * but due messy code structure and extensive use of macros and
     * global variables this could be impossible to fix.
     *****************************************************************/

    if ( paramset.ngs != 1 && !paramset.quiet_progress )
        PrintProgress( "Freeing Memory..." );

    toller_dp_free();
    free( Statistics_Distance );
    free( Criteria_count );
    free( Consensus_count );
    free( Cell_count );
    free( Outputsize_count );
    toller_alignpair_free();
    free( Tag );
    free( Index );
    /* free_distanceseenlist(); */
    /* modified 5/23/05 G. Benson */
    free_distanceseenarray();

    /* free distance list and all its entries */
    // for(i=1;i<=MAXDISTANCE;i++) free(Distance[i].entry);
    free( _DistanceEntries );
    free( Distance );

    for ( i = 1; i <= NTS; i++ ) {
        free( Tuplehash[i] );
        free( History[i] );
    }

    free( Sortmultiples );

    if ( paramset.ngs != 1 && !paramset.quiet_progress )
        PrintProgress( "Resolving output..." );

    /* this function define on trfclean.h */
    TRFClean( datstring, txtstring, htmlstring, MaxPeriod, paramset.datafile,
      paramset.maskedfile, Sequence, maskstring );

    /* Set the name of the outputfilename global to name given to
       file in routines defined in trfclean.h */
    MakeFileName( paramset.outputfilename, htmlstring, 1 );

    /* added Nov 1, 2012 by Y. Gelfand */
    free_bestperiodlist();

    if ( paramset.ngs != 1 && !paramset.quiet_progress )
        PrintProgress( "Done." );

    return;
}

void PrintError( const char *errortext ) {
    /* the code here depends on the environment defined above */
#if defined( WINDOWSGUI )
    MessageBox(
      (HWND) paramset.guihandle, errortext, "TRF", MB_ICONERROR | MB_OK );
#elif defined( WINDOWSCONSOLE )
    fprintf( stderr, "\nError: %s", errortext );
#elif defined( UNIXGUI )
    unix_gui_error( "\nError: %s", errortext );
#elif defined( UNIXCONSOLE )
    fprintf( stderr, "\nError: %s", errortext );
#endif

    return;
}

void PrintProgress( const char *progresstext ) {
    /* platform dependent code */
#if defined( WINDOWSGUI )
    /* send message to status bar */
    SendDlgItemMessage( (HWND) paramset.guihandle, IDC_STATUSBAR, SB_SETTEXT,
      (WPARAM) 0, (LPARAM) progresstext );
    SendDlgItemMessage( (HWND) paramset.guihandle, IDC_STATUSBAR, WM_PAINT,
      (WPARAM) 0, (LPARAM) 0 );
#elif defined( WINDOWSCONSOLE )
    fprintf( stderr, "\n%s", progresstext );
#elif defined( UNIXGUI )
    print_progress( "\n%s", progresstext );
#elif defined( UNIXCONSOLE )
    fprintf( stderr, "\n%s", progresstext );
#endif

    return;
}

void SetProgressBar( void ) {
    static int ready = 0;

#if defined( WINDOWSGUI )
    static HWND barhwnd;
    static HDC  hdc;
    static RECT rect, rect2;
    static char buffer[100];
#elif defined( WINDOWSCONSOLE )

#elif defined( UNIXGUI )

#elif defined( UNIXCONSOLE )

#endif

    /* if percent is minus one then un-ready the progress indicator */
    if ( paramset.percent < 0 ) {
        if ( !ready )
            return;
        ready = 0;
        /* hide the progress indicator */
#if defined( WINDOWSGUI )
        InvalidateRect( barhwnd, NULL, TRUE );
        ReleaseDC( barhwnd, hdc );
#elif defined( WINDOWSCONSOLE )
        putchar( '\n' );
#elif defined( UNIXGUI )
        set_progress_bar( 0.0 );
#elif defined( UNIXCONSOLE )
        putchar( '\n' );
#endif

        return;
    }

    /* if not ready make ready */
    if ( !ready ) {
        ready = 1;

        /* position the progress progress indicator */
#if defined( WINDOWSGUI )
        /* get the rectangle of the second part of status bar */
        barhwnd = GetDlgItem( (HWND) paramset.guihandle, IDC_STATUSBAR );
        SendMessage(
          barhwnd, SB_GETRECT, (WPARAM) 1, ( LPARAM )(LPRECT) &rect );
        /* adjust for borders */
        rect.left += 2;
        rect.right -= 2;
        rect.top += 2;
        rect.bottom -= 2;
        /* set up progress rectangle */
        rect2       = rect;
        rect2.right = rect2.left;

        /* obtain a dc and draw on second panel */
        hdc = GetDC( barhwnd );
        FillRect( hdc, &rect, ( HBRUSH )( COLOR_WINDOW + 1 ) );
        FillRect( hdc, &rect2, ( HBRUSH )( COLOR_ACTIVECAPTION + 1 ) );

#elif defined( WINDOWSCONSOLE )
        putchar( '\n' );
#elif defined( UNIXGUI )

#elif defined( UNIXCONSOLE )
        putchar( '\n' );
#endif
    }

    /* set progress indicator to percent value */
    if ( paramset.percent > 100 )
        paramset.percent = 100;

#if defined( WINDOWSGUI )
    FillRect( hdc, &rect, ( HBRUSH )( COLOR_WINDOW + 1 ) );
    rect2.right =
      rect2.left + ( rect.right - rect.left ) * paramset.percent / 100;
    FillRect( hdc, &rect2, ( HBRUSH )( COLOR_ACTIVECAPTION + 1 ) );
#elif defined( WINDOWSCONSOLE )
    if ( !( paramset.percent % 5 ) )
        putchar( '.' );
#elif defined( UNIXGUI )
    set_progress_bar( paramset.percent / 100.0 );
#elif defined( UNIXCONSOLE )
    if ( !( paramset.percent % 5 ) )
        putchar( '.' );
#endif

    return;
}

/*******************************************************
 * this is an older version of LoadSequenceFromFile
 * it was replaced because the older version bactracked in the
 * input file after determining sequence length which made the
 * program fail when input stream from stdin had to be read.
 *
 * new version written on 2010-02-18 by Eugene Scherba
 ******************************************************/
int LoadSequenceFromFileBenson( FASTASEQUENCE *pseq, FILE *fp ) {
    int   letter, i, pos1, length, next;
    char *ptext;

    // read the FASTA '>' symbol
    letter = getc( fp );
    if ( letter != '>' )
        return -1; // invalid format

    // read name and description text
    for ( i = 0, ptext = pseq->name; i < ( MAXSEQNAMELEN - 1 ); i++, ptext++ ) {
        letter = getc( fp );
        if ( letter == EOF )
            break;
        *ptext = letter;
        if ( *ptext == 10 || *ptext == 13 ) {
            break;
        }
    }
    *ptext = '\0';
    // if line was not read completely flush the rest
    if ( i == ( MAXSEQNAMELEN - 1 ) ) {
        letter = 0;
        while ( letter != 13 && letter != 10 && letter != EOF )
            letter = getc( fp );
    }

    // get the length of the sequence
    pos1   = ftell( fp );
    length = 0;
    for ( ;; ) {
        letter = getc( fp );
        if ( letter == EOF || letter == '>' )
            break;
        length++;
    }

    // allocate memory including white space
    pseq->sequence = (char *) malloc( sizeof( char ) * ( length + 1 ) );
    if ( pseq->sequence == NULL )
        return -1;

    // read sequence into buffer
    fseek( fp, pos1, SEEK_SET );
    pseq->length = 0;
    ptext        = pseq->sequence;
    for ( i = 0; i < 26; i++ )
        pseq->composition[i] = 0;
    for ( ;; ) {
        // get a character from file
        letter = getc( fp );
        // break if end of file
        if ( letter == EOF ) {
            next = 0;
            break;
        }
        // break if another sequence found
        if ( letter == '>' ) {
            next = 1;
            ungetc( '>', fp );
            break;
        }
        *ptext = letter;
        // if character is in range of alpha characters
        if ( *ptext >= 'A' && *ptext <= 'z' ) // in alpha range
        {
            if ( *ptext <= 'Z' ) // in upper case range
            {
                pseq->composition[*ptext - 'A']++;
                ptext++;
                pseq->length++;
            } else if ( *ptext >= 'a' ) // in lower case range
            {
                // make upper case
                ( *ptext ) += ( 'A' - 'a' );

                pseq->composition[*ptext - 'A']++;
                ptext++;
                pseq->length++;
            }
        }
    }
    // terminate sequence text as a string
    *ptext = '\0';

    // compute member
    pseq->nucleotides =
      pseq->composition['A' - 'A'] + pseq->composition['C' - 'A'] +
      pseq->composition['G' - 'A'] + pseq->composition['T' - 'A'];

    return next;
}

/*******************************************************
 *   loads a sequence from an open file. If the routine
 *   comes to another sequence header while reading a
 *   sequence the sequence returns 1 to indicate that
 *   more sequences are present. Otherwise the routine
 *   returns 0 to indicate EOF or -1 to indicate error.
 *   The member sequence must be NULL before the routine
 *   iscalled. The calling function must free the allo-
 *   cated memory after use.
 ********************************************************/

int LoadSequenceFromFileEugene( FASTASEQUENCE *pseq, FILE *fp ) {
    int   i, j, c;
    int   next = -1; // whether a next sequence was encountered
    char *ptemp;
    char  to_upper;

    // read the FASTA '>' symbol
    c = getc( fp );
    if ( (char) c != '>' || c == EOF )
        return -1; // invalid format

    // read name and description text
    for ( i = 0; i < MAXSEQNAMELEN - 1; i++ ) {
        c = getc( fp );
        if ( c == 10 || c == 13 ) {
            break;
        } else if ( c == EOF ) {
            PrintError( "FASTA input terminated too early" );
            return -1;
        } else {
            pseq->name[i] = (char) c;
        }
    }
    pseq->name[i] = '\0';

    // if line was not read completely flush the rest
    if ( i == MAXSEQNAMELEN - 1 ) {
        c = 0;
        while ( c != 13 && c != 10 && c != EOF )
            c = getc( fp );
    }

    // read sequence into buffer
    pseq->sequence = NULL;
    for ( i = 0; i < 26; i++ )
        pseq->composition[i] = 0;
    to_upper = 'A' - 'a';

    i = 0;
    for ( j = 0; c != EOF && (char) c != '>'; j += MEMBLOCK ) {
        if ( ( ptemp = realloc( pseq->sequence,
                 sizeof( char ) * ( i + MEMBLOCK + 1 ) ) ) == NULL ) {
            PrintError( "Insufficient memory" );
            return -1;
        }
        pseq->sequence = ptemp;
        for ( i = j; i < j + MEMBLOCK; ) {
            c = getc( fp ); // get a character from file
            if ( (char) c >= 'A' &&
                 (char) c <= 'Z' ) { // in upper-case range of alpha characters
                pseq->sequence[i] = (char) c;
                pseq->composition[c - (int) 'A']++;
                i++;
            } else if ( (char) c >= 'a' &&
                        (char) c <=
                          'z' ) { // in lower-case range of alpha characters
                pseq->sequence[i] = (char) c + to_upper; // make upper-case
                pseq->composition[c - (int) 'a']++;
                i++;
            } else if ( (char) c == '>' ) { // break if another sequence found
                next = 1;
                ungetc( '>', fp );
                break;
            } else if ( c == EOF ) { // break if end of file
                next = 0;
                break;
            }
        }
    }
    pseq->length = i; // set sequence length
    if ( i > 0 ) {
        pseq->sequence[i] = '\0'; // terminate sequence text as a string
    }

    // compute member
    pseq->nucleotides =
      pseq->composition['A' - 'A'] + pseq->composition['C' - 'A'] +
      pseq->composition['G' - 'A'] + pseq->composition['T' - 'A'];

    return next;
}

#endif
