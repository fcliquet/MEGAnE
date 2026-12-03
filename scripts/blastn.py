#!/usr/bin/env python

'''
Author: Shohei Kojima @ RIKEN
Copyright (c) 2020 RIKEN
All Rights Reserved
See file LICENSE for details.
'''


from Bio.Blast.Applications import NcbiblastnCommandline
from Bio.Blast.Applications import NcbimakeblastdbCommandline
import log,traceback,subprocess


def run_culling(args, cline):
    '''Runs a culling BLAST command line. With the default thread split (by database), which hits -culling_limit
    keeps among near-equal ones can vary between runs of the same input. -reproducible adds -mt_mode 1 (split by
    query; BLAST+ >= 2.10), which gives the same hits every run but takes about twice as long. Biopython 1.78 does
    not know the option, so it is appended to the command line (fcliquet/MEGAnE).'''
    if getattr(args, 'reproducible', False) is True:
        subprocess.run(str(cline) + ' -mt_mode 1', shell=True, check=True)
    else:
        cline()


def blastn(args, params, q_path, db_path, outfpath):
    log.logger.debug('started')
    try:
        NcbiblastnCommandline(db=db_path, query=q_path, evalue=params.blastn_evalue, perc_identity=params.blastn_ident, word_size=params.blastn_word_size, num_threads=args.p, outfmt=6, out=outfpath)()
    except:
        log.logger.error('\n'+ traceback.format_exc())
        exit(1)


def blastn_culling(args, params, q_path, db_path, outfpath, culling_limit):
    log.logger.debug('started')
    try:
        run_culling(args, NcbiblastnCommandline(db=db_path, query=q_path, evalue=params.blastn_evalue, perc_identity=params.blastn_ident, word_size=params.blastn_word_size, num_threads=args.p, outfmt=6, out=outfpath, culling_limit=culling_limit))
    except:
        log.logger.error('\n'+ traceback.format_exc())
        exit(1)


def blastn_single_thread(args, params, q_path, db_path, outfpath):
    log.logger.debug('started')
    try:
        NcbiblastnCommandline(db=db_path, query=q_path, evalue=params.blastn_evalue, perc_identity=params.blastn_ident, word_size=params.blastn_word_size, num_threads=1, outfmt=6, out=outfpath)()
    except:
        log.logger.error('\n'+ traceback.format_exc())
        exit(1)


def blastn_for_unknown_rep_ident(args, params, q_path, db_path, outfpath):
    log.logger.debug('started')
    try:
        NcbiblastnCommandline(db=db_path, query=q_path, evalue=params.blastn_evalue, perc_identity=params.blastn_ident, word_size=7, num_threads=args.p, outfmt=6, out=outfpath)()
    except:
        log.logger.error('\n'+ traceback.format_exc())
        exit(1)


def makeblastdb(fasta_file, dbpath):
    log.logger.debug('started')
    try:
        NcbimakeblastdbCommandline(input_file=fasta_file, dbtype='nucl', out=dbpath, parse_seqids=True)()
    except:
        log.logger.error('\n'+ traceback.format_exc())
        exit(1)
