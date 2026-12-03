#!/usr/bin/env python

'''
Author: Shohei Kojima @ RIKEN
Copyright (c) 2020 RIKEN
All Rights Reserved
See file LICENSE for details.
'''


import os
import log,traceback


def parse(params, f_blast_res, outfpath):  
    log.logger.debug('started')
    try:
        evalue_threshold=params.overhang_evalue_threshold

        def determine_best_hit(list):
            evals=[]
            for l in list:
                evals.append(float(l[10]))
            eval=min(evals)
            if eval <= evalue_threshold:
                hits=[]
                for l in list:
                    if float(l[10]) == eval:
                        if int(l[8]) <= int(l[9]):
                            sstart= int(l[8]) - 1  # 0-base
                            send= int(l[9])
                            strand='+'
                        else:
                            sstart= int(l[9]) - 1  # 0-base
                            send= int(l[8])
                            strand='-'
                        hits.append('%s,%d,%d,%s' % (l[1], sstart, send, strand))
                return l[0], ';'.join(hits), str(eval)
            else:
                return 'NA', 'NA', 'NA'

        # main
        with open(outfpath, 'w') as outifle:
            currentq='any'
            tmp=[]
            with open(f_blast_res) as infile:
                for line in infile:
                    ls=line.split()
                    if ls[0] == currentq:
                        tmp.append(ls)
                    elif len(tmp) >= 1:
                        id,hits,eval=determine_best_hit(tmp)
                        if not id == 'NA':
                            outifle.write(id +'\t'+ hits +'\t'+ eval +'\n')
                        tmp=[ls]
                        currentq=ls[0]
                    else:
                        tmp=[ls]
                        currentq=ls[0]
                    pass
            id,hits,eval=determine_best_hit(tmp)
            if not id == 'NA':
                outifle.write(id +'\t'+ hits +'\t'+ eval +'\n')
    except:
        log.logger.error('\n'+ traceback.format_exc())
        exit(1)


def unmapped_to_fa(params, unmapped_fa, blast_res, outfpath):
    log.logger.debug('started')
    try:
        fai={}
        res={}
        with open(blast_res) as infile:
            for line in infile:
                ls=line.split()
                if not ls[0] in fai:
                    fai[ls[0]]=[]
                    res[ls[0]]=[]
                res[ls[0]].append(line)

        # load query length
        with open(unmapped_fa) as infile:
            for line in infile:
                header=line.strip().replace('>', '')
                seq=next(infile).strip()
                if header in fai:
                    fai[header].append(len(seq))
                    fai[header].append(seq)

        # output remaining seqs where should be reference seq; sorted, because this is the query file of a BLAST
        # with -culling_limit whose hits depend on query order, and the input order varies between runs
        # (unmapped.fa is written by several threads) (fcliquet/MEGAnE)
        with open(outfpath, 'w') as outfile:
            for id in sorted(res):
                tmp={}
                seqlen,seq=fai[id]
                for line in res[id]:
                    ls=line.split()
                    qstart,qend= int(ls[6]) - 1, int(ls[7])  # 1-base to 0-base
                    if int(ls[8]) <= int(ls[9]):
                        sstart,send= int(ls[8]) - 1, int(ls[9])  # 1-base to 0-base
                        strand='+'
                    else:
                        sstart,send= int(ls[9]) - 1, int(ls[8])  # 1-base to 0-base
                        strand='-'
                    rc= seqlen - qend
                    if (qstart >= params.discordant_reads_clip_len) or (rc >= params.discordant_reads_clip_len):
                        clipseq=''
                        if qstart > rc:
                            clipseq += seq[:qstart]
                            dir='L'
                        elif rc > qstart:
                            clipseq += seq[qend:]
                            dir='R'
                        if len(clipseq) >= 1:
                            if not clipseq in tmp:
                                tmp[clipseq]=[]
                            tmp[clipseq].append('%s/%s/%s,%d,%d/%s' %(id, dir, ls[1], sstart, send, strand))
                if len(tmp) >= 1:
                    for cs in sorted(tmp):
                        hs='>' + ';'.join(sorted(tmp[cs]))
                        if len(hs) >= 2:
                            outfile.write(hs +'\n'+ cs +'\n')
            outfile.flush()
            os.fdatasync(outfile.fileno())
    except:
        log.logger.error('\n'+ traceback.format_exc())
        exit(1)


def best_evalue_hits(lines):
    '''BLAST tabular lines of one query -> those with its smallest e-value. Upstream compared a stale variable
    (the last line of the whole file) and so kept every hit (fcliquet/MEGAnE).'''
    best=min(float(line.split()[10]) for line in lines)
    return [line for line in lines if float(line.split()[10]) == best]


def unmapped_ref_ids(meis, refs):
    '''Pairs the element hits (meis: [breakpoint, readname, strand, te]) of the clipped part of an unmapped read
    with the genome hits (refs: [region, strand, evalue]) of the rest -> (finalid, evalue, 'te,strand').
    Upstream flipped breakpoint and strand in place, so each genome hit inherited the flips of the hits before
    it and the result depended on BLAST output order (fcliquet/MEGAnE).'''
    out=[]
    for breakpoint,mid,mdir,te in meis:
        for rid,rdir,eval in refs:
            bp=('R' if breakpoint == 'L' else 'L') if rdir == '-' else breakpoint
            md='+' if mdir == rdir else '-'
            out.append((rid +'/'+ bp +'/'+ mid +'/'+ rdir +';', eval, '%s,%s' % (te, md)))
    return out


def find_chimeric_unmapped(args, params, blast_res, outfpath):
    log.logger.debug('started')
    try:
        # load blast results
        res={}
        with open(blast_res) as infile:
            for line in infile:
                ls=line.split()
                if not ls[0] in res:
                    res[ls[0]]=[]
                res[ls[0]].append(line)

        # select hits with less than params.max_ref_genome_hits_for_unmapped
        res_few={}
        for id in res:
            if len(res[id]) <= params.max_ref_genome_hits_for_unmapped:
                res_few[id]=best_evalue_hits(res[id])
        del(res)

        # reshape results
        tmp_d={}
        for id in res_few:
            refs=[]
            meis=[]
            for i in id.split(';'):
                tmp,dir=i.rsplit('/', 1)
                tmp,te=tmp.rsplit('/', 1)
                readname,breakpoint=tmp.rsplit('/', 1)
                breakpoint='R' if breakpoint == 'L' else 'L'
                meis.append([breakpoint, readname, dir, te])
            for line in res_few[id]:
                ls=line.split()
                if ls[1] in args.main_chrs_set:
                    if int(ls[8]) <= int(ls[9]):
                        sstart,send= int(ls[8]) - 1, int(ls[9])  # 1-base to 0-base
                        dir='+'
                    else:
                        sstart,send= int(ls[9]) - 1, int(ls[8])  # 1-base to 0-base
                        dir='-'
                    refs.append([ls[1] +':'+ str(sstart) +'-'+ str(send), dir, ls[10]])
            for finalid,eval,te_dir in unmapped_ref_ids(meis, refs):
                if not finalid in tmp_d:
                    tmp_d[finalid]={}
                if not eval in tmp_d[finalid]:
                    tmp_d[finalid][eval]=[]
                tmp_d[finalid][eval].append(te_dir)

        # group same eval hits
        with open(outfpath, 'w') as outfile:
            for id in tmp_d:
                evals=list(tmp_d[id].keys())
                eval=min(evals, key=float)  # e-values are strings: '1e-05' < '9e-11' as text
                te=';'.join(tmp_d[id][eval])
                outfile.write(id +'\t'+ te +'\t'+ eval +'\n')
            outfile.flush()
            os.fdatasync(outfile.fileno())
    except:
        log.logger.error('\n'+ traceback.format_exc())
        exit(1)

