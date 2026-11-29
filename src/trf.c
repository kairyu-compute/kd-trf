/*
Tandem Repeats Finder
Copyright (C) 1999-2020 Gary Benson

Modified in TollerTR 0.1.0rc1 (2026): added -T/--threads parallel multi-contig
execution, Advisory --memory-budget, native libdeflate/zlib .fa.gz input, and
portable C11 ARM64/x86_64 compilation while preserving 100% of TRF v4.09.1 CLI
options, output formats, and exit code conventions.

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
 * trf.c :   Command line interface to TollerTR / Tandem Repeats Finder
 *
 ***************************************************************/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <getopt.h>
#include "trfrun.h"

#define TOLLERTR_VERSION "0.1.0rc1"

const char *usage =
  "\n\nPlease use: %s File Match Mismatch Delta PM PI Minscore MaxPeriod "
  "[options]\n"
  "\nWhere: (all weights, penalties, and scores are positive)"
  "\n  File = sequences input file (plain FASTA or gzip/BGZF .fa.gz)"
  "\n  Match  = matching weight"
  "\n  Mismatch  = mismatching penalty"
  "\n  Delta = indel penalty"
  "\n  PM = match probability (whole number)"
  "\n  PI = indel probability (whole number)"
  "\n  Minscore = minimum alignment score to report"
  "\n  MaxPeriod = maximum period size to report"
  "\n  [options] = one or more of the following:"
  "\n        -m        masked sequence file"
  "\n        -f        flanking sequence"
  "\n        -d        data file"
  "\n        -h        suppress html output"
  "\n        -r        no redundancy elimination"
  "\n        -l <n>    maximum TR length expected (in millions) (eg, -l 3 or "
  "-l=3 for 3 million)"
  "\n                  Human genome HG38 would need -l 6"
#if ( defined( UNIXGUI ) + defined( UNIXCONSOLE ) ) >= 1
  "\n        -ngs      more compact .dat output on multisequence files, "
  "returns 0 on success."
  "\n                  Output is printed to the screen, not a file. You may "
  "pipe input in with"
  "\n                  this option using - for file name. Short 50 flanks are "
  "appended to .dat"
  "\n                  output."
#endif
  "\n        -T <n>, --threads <n>"
  "\n                  parallel worker processes for multi-contig FASTA "
  "(default: 1)"
  "\n        --memory-budget <SIZE>"
  "\n                  Advisory memory cap (e.g. 256M, 1G) bounding worker "
  "count and max TR wrap rows"
  "\n"
  "\nSee more information on the TRF Unix Help web page: "
  "https://tandem.bu.edu/trf/trf.unix.help.html"
  "\n"
  "\nNote the sequence file should be in FASTA format:"
  "\n"
  "\n>Name of sequence"
  "\naggaaacctgccatggcctcctggtgagctgtcctcatccactgctcgctgcctctccag"
  "\natactctgacccatggatcccctgggtgcagccaagccacaatggccatggcgccgctgt"
  "\nactcccacccgccccaccctcctgatcctgctatggacatggcctttccacatccctgtg"
  "\n"
  "\n"
  "\nTollerTR " TOLLERTR_VERSION
  " (modified from Tandem Repeats Finder v4.09.1)"
  "\nTandem Repeats Finder"
  "\nCopyright (C) 1999-2020 Gary Benson"
  "\n"
  "\nThis program is free software: you can redistribute it and/or modify"
  "\nit under the terms of the GNU Affero General Public License as"
  "\npublished by the Free Software Foundation, either version 3 of"
  "\nthe License, or (at your option) any later version."
  "\n";

char *GetNamePartAddress( char *name );
void  PrintBanner( void );

static int parse_threads_arg( const char *arg, int *out_threads ) {
    char *end = NULL;
    long  val;
    if ( arg == NULL || *arg == '\0' )
        return -1;
    val = strtol( arg, &end, 10 );
    if ( end == arg || *end != '\0' || val < 1 || val > 256 )
        return -1;
    *out_threads = (int) val;
    return 0;
}

int main( int ac, char **av ) {
    char  *pname;
    char **pos_av = NULL;
    int    pos_ac = 0;

    /* Handle lone version or help flags */
    if ( ac == 2 ) {
        if ( strcmp( av[1], "-v" ) == 0 || strcmp( av[1], "-V" ) == 0 ||
             strcmp( av[1], "--version" ) == 0 ) {
            PrintBanner();
            exit( 0 );
        }
        if ( strcmp( av[1], "-u" ) == 0 || strcmp( av[1], "-U" ) == 0 ||
             strcmp( av[1], "--help" ) == 0 ) {
            printf( usage, av[0] );
            exit( 0 );
        }
    }

    /* set option defaults */
    paramset.datafile            = 0;
    paramset.maskedfile          = 0;
    paramset.flankingsequence    = 0;
    paramset.flankinglength      = 500; /* Currently not user-configurable */
    paramset.HTMLoff             = 0;
    paramset.redundoff           = 0;
    paramset.maxwraplength       = 2000000;
    paramset.ngs                 = 0; /* this is for unix systems only */
    paramset.threads             = 1;
    paramset.memory_budget_bytes = 0;
    paramset.quiet_progress      = 0;

    /* Allow -T/--threads and --memory-budget either before or after the 8
     * positional TRF arguments by extracting leading occurrences cleanly. */
    pos_av = (char **) malloc( (size_t) ac * sizeof( char * ) );
    if ( pos_av == NULL ) {
        fprintf( stderr, "Error: out of memory parsing arguments\n" );
        exit( 2 );
    }
    pos_av[pos_ac++] = av[0];
    {
        int idx = 1;
        while ( idx < ac && pos_ac < 9 ) {
            if ( strcmp( av[idx], "-T" ) == 0 ||
                 strcmp( av[idx], "--threads" ) == 0 ||
                 strcmp( av[idx], "-threads" ) == 0 ) {
                if ( idx + 1 >= ac ||
                     parse_threads_arg( av[idx + 1], &paramset.threads ) != 0 ) {
                    fprintf( stderr,
                      "Error: invalid thread count for %s (expected 1..256)\n",
                      av[idx] );
                    free( pos_av );
                    exit( 2 );
                }
                idx += 2;
                continue;
            }
            if ( strncmp( av[idx], "--threads=", 10 ) == 0 ||
                 strncmp( av[idx], "-threads=", 9 ) == 0 ) {
                const char *val = strchr( av[idx], '=' ) + 1;
                if ( parse_threads_arg( val, &paramset.threads ) != 0 ) {
                    fprintf( stderr,
                      "Error: invalid thread count in %s (expected 1..256)\n",
                      av[idx] );
                    free( pos_av );
                    exit( 2 );
                }
                idx++;
                continue;
            }
            if ( strcmp( av[idx], "--memory-budget" ) == 0 ||
                 strcmp( av[idx], "-memory-budget" ) == 0 ) {
                if ( idx + 1 >= ac ||
                     toller_parse_memory_budget(
                       av[idx + 1], &paramset.memory_budget_bytes ) != 0 ) {
                    fprintf( stderr,
                      "Error: invalid size for %s (e.g. 256M, 1G)\n",
                      av[idx] );
                    free( pos_av );
                    exit( 2 );
                }
                idx += 2;
                continue;
            }
            if ( strncmp( av[idx], "--memory-budget=", 16 ) == 0 ||
                 strncmp( av[idx], "-memory-budget=", 15 ) == 0 ) {
                const char *val = strchr( av[idx], '=' ) + 1;
                if ( toller_parse_memory_budget(
                       val, &paramset.memory_budget_bytes ) != 0 ) {
                    fprintf( stderr,
                      "Error: invalid size in %s (e.g. 256M, 1G)\n",
                      av[idx] );
                    free( pos_av );
                    exit( 2 );
                }
                idx++;
                continue;
            }
            pos_av[pos_ac++] = av[idx++];
        }
        while ( idx < ac ) {
            pos_av[pos_ac++] = av[idx++];
        }
    }

    /* Expects exactly 8 non-option arguments */
    if ( pos_ac < 9 ) {
        fprintf( stderr, usage, av[0] );
        free( pos_av );
        exit( 1 );
    }

    /* Parse trailing command line options starting after the 8 positional args */
    char **opt_arr        = &pos_av[8];
    int    remaining_opts = pos_ac - 8;
    while ( 1 ) {
        enum { OPT_MEM_BUDGET = 1001 };
        static struct option long_options[] = {
            { "help", no_argument, 0, 'u' },                  /* -u, -U */
            { "version", no_argument, 0, 'v' },               /* -v, -V */
            { "dat", no_argument, &paramset.datafile, 1 },    /* -d, -D */
            { "mask", no_argument, &paramset.maskedfile, 1 }, /* -m, -M */
            { "flank", no_argument, &paramset.flankingsequence,
              1 },                                                 /* -f, -F */
            { "html-off", no_argument, &paramset.HTMLoff, 1 },     /* -h, -H */
            { "redund-off", no_argument, &paramset.redundoff, 1 }, /* -r, -R */
#if ( defined( UNIXGUI ) + defined( UNIXCONSOLE ) ) >= 1
            { "ngs", no_argument, &paramset.ngs, 1 }, /* -ngs */
            { "Ngs", no_argument, &paramset.ngs, 1 }, /* -Ngs */
            { "NGS", no_argument, &paramset.ngs, 1 }, /* -NGS */
#endif
            { "maxlength", required_argument, 0, 'l' }, /* -l, -L */
            { "threads", required_argument, 0, 'T' },   /* -T, --threads */
            { "memory-budget", required_argument, 0, OPT_MEM_BUDGET },
            { 0, 0, 0, 0 }
        };
        /* getopt_long stores the option index here. */
        int option_index = 0;

        /* Accept upper and lower-case variants of options */
        int c = getopt_long_only( remaining_opts, opt_arr,
          "uvdmfhrUVDMFHRl:L:T:", long_options, &option_index );

        /* Detect the end of the options. */
        if ( c == -1 )
            break;

        switch ( c ) {
        case 0:
            if ( long_options[option_index].flag == 0 )
                break;
            break;

        case 'u':
        case 'U':
            printf( usage, av[0] );
            free( pos_av );
            exit( 0 );
            break;

        case 'v':
        case 'V':
            PrintBanner();
            free( pos_av );
            exit( 0 );
            break;

        case 'd':
        case 'D':
            paramset.datafile = 1;
            break;

        case 'm':
        case 'M':
            paramset.maskedfile = 1;
            break;

        case 'f':
        case 'F':
            paramset.flankingsequence = 1;
            break;

        case 'h':
        case 'H':
            paramset.HTMLoff = 1;
            break;

        case 'r':
        case 'R':
            paramset.redundoff = 1;
            break;

        case 'l':
        case 'L':
            if ( ( atol( optarg ) < 1 ) ) {
                fprintf(
                  stderr, "Error: max TR length must be at least 1 million\n" );
                free( pos_av );
                exit( 2 );
            }
            paramset.maxwraplength = (unsigned int) ( atof( optarg ) * 1e6 );
            break;

        case 'T':
            if ( parse_threads_arg( optarg, &paramset.threads ) != 0 ) {
                fprintf( stderr,
                  "Error: invalid thread count '%s' (expected 1..256)\n",
                  optarg );
                free( pos_av );
                exit( 2 );
            }
            break;

        case OPT_MEM_BUDGET:
            if ( toller_parse_memory_budget(
                   optarg, &paramset.memory_budget_bytes ) != 0 ) {
                fprintf( stderr,
                  "Error: invalid --memory-budget '%s' (e.g. 256M, 1G)\n",
                  optarg );
                free( pos_av );
                exit( 2 );
            }
            break;

        case '?':
            /* getopt_long already printed an error message. */
            break;

        default:
            break;
        }
    }

    /* get input parameters */
    snprintf(
      paramset.inputfilename, sizeof( paramset.inputfilename ), "%s", pos_av[1] );
    paramset.use_stdin = 0;
    pname              = GetNamePartAddress( pos_av[1] );
    snprintf(
      paramset.outputprefix, sizeof( paramset.outputprefix ), "%s", pname );
    paramset.match     = atoi( pos_av[2] );
    paramset.mismatch  = atoi( pos_av[3] );
    paramset.indel     = atoi( pos_av[4] );
    paramset.PM        = atoi( pos_av[5] );
    paramset.PI        = atoi( pos_av[6] );
    paramset.minscore  = atoi( pos_av[7] );
    paramset.maxperiod = atoi( pos_av[8] );
    paramset.guihandle = 0;
    if ( paramset.HTMLoff )
        paramset.datafile = 1;

    if ( paramset.ngs == 1 ) {
        paramset.datafile = 1;
    } else {
        PrintBanner();
    }

#if ( defined( UNIXGUI ) + defined( UNIXCONSOLE ) ) >= 1
    if ( 0 == strcmp( "-", pos_av[1] ) ) {
        if ( paramset.ngs ) {
            paramset.use_stdin = 1;
            paramset.HTMLoff   = 1;
        } else {
            fprintf(
              stderr, "\n\nPlease use -ngs flag if piping input into TRF" );
            fprintf( stderr, "\n" );
            free( pos_av );
            exit( -1 );
        }
    }
#endif

    free( pos_av );

    /* call the function in trfrun.h that controls execution */
    if ( paramset.ngs ) {

        int rc = TRFControlRoutine();

        if ( rc >= 1 )
            return 0;
        if ( rc == 0 )
            return CTRL_NOTHINGPROCESSED;
        else
            return rc;
    } else {
        return TRFControlRoutine();
    }
}

char *GetNamePartAddress( char *name ) {
    int   i;
    char *pname;
#if defined( UNIXCONSOLE ) || defined( UNIXGUI )
    char dirsymbol = '/';
#elif defined( WINDOWSCONSOLE ) || defined( WINDOWSGUI )
    char dirsymbol = '\\';
#endif

    i     = (int) strlen( name ) - 1;
    pname = &name[i];
    while ( i > 0 && *pname != dirsymbol ) {
        pname--;
        i--;
    }
    if ( *pname == dirsymbol )
        pname++;
    return pname;
}

void PrintBanner( void ) {
    fprintf( stderr,
      "\nTollerTR %s (modified from Tandem Repeats Finder v4.09.1, gzip=%s)",
      TOLLERTR_VERSION, toller_gzip_backend_name() );
    fprintf( stderr, "\nTandem Repeats Finder, Version %s", versionstring );
    fprintf( stderr,
      "\nCopyright (C) Dr. Gary Benson 1999-2020. All rights reserved.\n" );
    fprintf( stderr,
      "Licensed under GNU Affero General Public License v3.0 or later.\n" );

    return;
}
