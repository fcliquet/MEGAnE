#!/usr/bin/env python

'''
SVA rescue (fork of MEGAnE, fcliquet/MEGAnE).

MEGAnE pairs the clipped reads of both breakpoints of an insertion, and BLAST often fails on the 5' end of an
SVA (hexamer repeats, low complexity, 5' transductions), so many SVAs leave evidence on one side only and are
never called, while reference SVAs produce false calls. This step runs after MEI_final_gaussian.bed is
written and before genotyping. From MEGAnE's own intermediate files it finds:
  R3  clusters of clipped reads aligned to SVA with no call within 100 bp (one-sided SVAs);
  R4  pooled SVA breakpoint pairs removed by the read-count filter;
  R5  clusters of hybrid reads with an SVA mate and no clipped read;
  R2  SVA calls filtered LC;
  R1  non-SVA calls with hybrid reads whose mate is in SVA (relabelled SVA);
  R0  SVA calls inside or within 1 kb of a reference SVA (VNTR length variation, not insertions).
Candidates pass if they meet the rules (DEFAULT_RULES, frozen on four HGSVC3 genomes; -sva_rules for a JSON
file of the same shape). R3, R4 and R5 calls are appended to MEI_final_gaussian.bed (confidence:low, so they
do not move the genotyping thresholds, which are fitted on confidence:high calls) and genotyped with the other
calls. The decisions are written to sva_rescue.txt and applied by the VCF writers (apply_to_record):
R0 calls that would PASS get FILTER RefSVA; R1, R2 and added calls PASS; a PASS SVA left undecided by the
genotyper (CN 1.5: depth says two copies, discordant reads too few, as BLAST under-counts them for SVA) is
called homozygous. Every changed record carries INFO RESCUE=<rule>. Alu and L1 calls are not changed,
except those relabelled by R1.
Benchmark: bench/ in the fork (sva_rescue.py, sva_genotype.py), plan in the SVA prototype notes.
'''


import os,re,gzip,bisect,json,collections
import log,traceback


SVA='Retroposon/SVA'
CLIP=re.compile(r'([^:]+):(\d+)-(\d+)/([LR])/')
TSD_GAP=50      # MEGAnE pairing: -max_breakpoint_gap < l - r < max_TSD_len, both 50
HYB_W=500       # hybrid_read_range_from_breakpint
NEAR=100        # one call per site
ADDED=('R3', 'R4', 'R5')
ACTIONS_FILE='sva_rescue.txt'

# rules frozen on HG00731, HG00732, HG00733, NA19240 (bench/rules/frozen_v1_R5.json); feature -> [min, max].
# v1.1.1 (bench/rules/v1_1_1.json): R4 also needs a hybrid read with an SVA mate. On 10 cohort trios, R4 calls
# without one were mostly absent from both parents, from MELT and from every other genome.
DEFAULT_RULES={
    'R0': [{'ref_sva_dist': [None, 999]}],
    'R2': [{'ref_sva_dist': [1000, None]}],
    'R3': [{'ref_sva_dist': [1000, None], 'hyb_sva': [2, None], 'polya_any': [1, None], 'sva_clips': [1, None],
            'clips_opp_any': [1, None]}],
    'R4': [{'ref_sva_dist': [1000, None], 'chim_total': [8, None], 'hyb_sva': [1, None]}],
    'R1': [{'ref_sva_dist': [1000, None]}],
    'R5': [{'ref_sva_dist': [1000, None], 'hyb_sva': [5, None], 'hyb_right_minus': [1, None], 'polya_opp': [2, None]}],
}


def opn(p):
    return gzip.open(p, 'rt') if p.endswith('.gz') else open(p)


def find(p):
    for q in (p, p + '.gz'):
        if os.path.exists(q):
            return q
    return None


def library(rep, removed):
    '''repeat name -> class, from the -rep library minus the non-ME classes (-repremove)'''
    out={}
    for line in open(rep):
        if line.startswith('>'):
            f=line[1:].rstrip('\n').split('\t')
            if len(f) >= 2 and f[1] not in removed:
                out[f[0]]=f[1]
    return out


def ref_sva(repout):
    '''reference SVA elements from the RepeatMasker .out: chrom -> sorted [(start, end)]'''
    out=collections.defaultdict(list)
    for line in open(repout):
        f=line.split()
        if len(f) > 10 and f[0].isdigit() and f[10] == SVA:
            out[f[4]].append((int(f[5]), int(f[6])))
    for c in out:
        out[c].sort()
    return out


def dist_to(intervals, p):
    if not intervals:
        return 10 ** 9
    i=bisect.bisect_left(intervals, (p,))
    best=10 ** 9
    for j in (i - 1, i):
        if 0 <= j < len(intervals):
            s,e=intervals[j]
            best=min(best, 0 if s <= p <= e else min(abs(p - s), abs(p - e)))
    j=i - 2  # long elements starting further left may still overlap
    while j >= 0 and j >= i - 20:
        s,e=intervals[j]
        if s <= p <= e:
            return 0
        j -= 1
    return best


def count_in(sorted_pos, lo, hi):
    return bisect.bisect_right(sorted_pos, hi) - bisect.bisect_left(sorted_pos, lo)


def cluster(points, gap):
    '''sorted positions -> [(mode, n, lo, hi)]'''
    out,cur=[],[]
    for p in points:
        if cur and p - cur[-1] > gap:
            out.append(cur)
            cur=[]
        cur.append(p)
    if cur:
        out.append(cur)
    res=[]
    for c in out:
        mode=collections.Counter(c).most_common(1)[0][0]
        res.append((mode, len(c), c[0], c[-1]))
    return res


def other(side):
    return 'L' if side == 'R' else 'R'


def bed_id(f):
    return f[-1].replace('ID=', '').rstrip(';')


class Evidence:
    def __init__(self, filenames, n2c):
        self.sva_clips=collections.defaultdict(list)    # (chrom, side) -> positions of SVA-aligned clips
        self.clip_classes=collections.defaultdict(collections.Counter)  # (chrom, side) -> (pos, class) -> n
        for line in opn(find(filenames.overhang_MEI)):
            f=line.rstrip('\n').split('\t')
            classes={n2c.get(h.split(',')[0], '') for h in f[1].split(';') if h}
            for rd in f[0].strip(';').split(';'):
                m=CLIP.match(rd)
                if not m:
                    continue
                side=m.group(4)
                pos=int(m.group(3)) if side == 'R' else int(m.group(2))
                if SVA in classes:
                    self.sva_clips[(m.group(1), side)].append(pos)
                for cl in classes:
                    self.clip_classes[(m.group(1), side)][(pos, cl)] += 1
        for k in self.sva_clips:
            self.sva_clips[k].sort()
        self.polya=collections.defaultdict(list)
        for p in (filenames.overhang_pA, filenames.additional_pA):
            p=find(p)
            if p is None:
                continue
            for line in opn(p):
                m=CLIP.match(line)
                if m:
                    side=m.group(4)
                    self.polya[(m.group(1), side)].append(int(m.group(3)) if side == 'R' else int(m.group(2)))
        for k in self.polya:
            self.polya[k].sort()
        self.hyb=collections.defaultdict(list)  # chrom -> [(start, strand, is_sva)]
        for line in opn(find(filenames.hybrid)):
            f=line.rstrip('\n').split('\t')
            self.hyb[f[0]].append((int(f[1]), f[5], n2c.get(f[3], '') == SVA))
        for c in self.hyb:
            self.hyb[c].sort()
        self.final=collections.defaultdict(list)  # chrom -> [(start, end, class, conf, fields)]
        for line in open(filenames.bp_final_g):
            f=line.rstrip('\n').split('\t')
            self.final[f[0]].append((int(f[1]), int(f[2]), f[3], f[6].replace('confidence:', ''), f))
        for c in self.final:
            self.final[c].sort(key=lambda x: x[0])

    def calls_near(self, c, p, w=NEAR):
        return [x for x in self.final.get(c, []) if x[0] - w <= p <= x[1] + w]

    def hybrid_feats(self, c, p):
        lst=self.hyb.get(c, [])
        i=bisect.bisect_left(lst, (p - HYB_W,))
        n_sva=n_oth=left_plus=right_minus=0
        for s,strand,is_sva in lst[i:]:
            if s > p + HYB_W:
                break
            if is_sva:
                n_sva += 1
                if s < p and strand == '+':
                    left_plus += 1
                elif s >= p and strand == '-':
                    right_minus += 1
            else:
                n_oth += 1
        return n_sva, n_oth, left_plus, right_minus


def r3_r5_candidates(ev, refsva):
    rows=[]
    for (c, side),pos in ev.sva_clips.items():
        for mode,n,lo,hi in cluster(pos, 5):
            if ev.calls_near(c, mode):
                continue
            rows.append(dict(rule='R3', chrom=c, pos=mode, side=side, sva_clips=n,
                             sva_clips_opp=count_in(ev.sva_clips.get((c, other(side)), []), mode - TSD_GAP, mode + TSD_GAP)))
    rows.sort(key=lambda r: (r['chrom'], r['pos']))
    merged=[]
    for r in rows:  # one row per site: keep the anchor with most SVA clips
        if merged and merged[-1]['chrom'] == r['chrom'] and r['pos'] - merged[-1]['pos'] <= NEAR:
            if r['sva_clips'] > merged[-1]['sva_clips']:
                r['sva_clips_opp']=max(r['sva_clips_opp'], merged[-1]['sva_clips_opp'])
                merged[-1]=r
            continue
        merged.append(r)
    for c,lst in ev.hyb.items():
        pts=[s for s,_,is_sva in lst if is_sva]
        for mode,n,lo,hi in cluster(pts, 300):
            if n < 3:
                continue
            mid=(lo + hi) // 2
            if ev.calls_near(c, mid, HYB_W) or any(
                    count_in(ev.sva_clips.get((c, sd), []), mid - HYB_W, mid + HYB_W) for sd in 'LR'):
                continue
            merged.append(dict(rule='R5', chrom=c, pos=mid, side='.', sva_clips=0, sva_clips_opp=0))
    for r in merged:
        c,p=r['chrom'],r['pos']
        r['hyb_sva'],r['hyb_other'],r['hyb_left_plus'],r['hyb_right_minus']=ev.hybrid_feats(c, p)
        sd=r['side'] if r['side'] != '.' else 'R'
        r['polya_same']=count_in(ev.polya.get((c, sd), []), p - 10, p + 10) if r['side'] != '.' else 0
        r['polya_opp']=count_in(ev.polya.get((c, other(sd)), []), p - TSD_GAP, p + TSD_GAP) if r['side'] != '.' else \
            count_in(ev.polya.get((c, 'L'), []), p - HYB_W, p + HYB_W) + count_in(ev.polya.get((c, 'R'), []), p - HYB_W, p + HYB_W)
        r['ref_sva_dist']=dist_to(refsva.get(c, []), p)
        r['clips_opp_any']=0
        r['opp_pos']=collections.Counter()
    return merged


def scan_opposite_clips(filenames, rows):
    '''clipped reads of any label (or none) on the other side within TSD distance of each R3 anchor, from
    overhang.fa: their number (clips_opp_any) and positions (for the other breakpoint)'''
    want=collections.defaultdict(list)
    for r in rows:
        if r['rule'] == 'R3':
            want[(r['chrom'], other(r['side']))].append(r)
    for k in want:
        want[k].sort(key=lambda r: r['pos'])
    starts={k: [r['pos'] for r in v] for k,v in want.items()}
    p=find(filenames.overhang_fa)
    if p is None or not want:
        return
    with opn(p) as f:
        for head in f:
            next(f)
            for rd in head[1:].rstrip().strip(';').split(';'):
                m=CLIP.match(rd)
                if not m:
                    continue
                key=(m.group(1), m.group(4))
                if key not in want:
                    continue
                q=int(m.group(3)) if m.group(4) == 'R' else int(m.group(2))
                ps=starts[key]
                i=bisect.bisect_left(ps, q - TSD_GAP + 1)
                while i < len(ps) and ps[i] < q + TSD_GAP:
                    want[key][i]['clips_opp_any'] += 1
                    want[key][i]['opp_pos'][q] += 1
                    i += 1


def call_candidates(ev, filenames, refsva):
    '''R2 (LC SVA calls), R1 (non-SVA calls with SVA hybrid reads), R0 (SVA calls near a reference SVA; applied
    at output to those that PASS), R4 (pooled SVA records filtered out)'''
    rows=[]
    for c,lst in ev.final.items():
        for s,e,cls,conf,f in lst:
            p=(s + e) // 2
            hs,ho,lp,rm=ev.hybrid_feats(c, p)
            m_l=re.search(r'chimeric=(\d+),hybrid=(\d+)', f[4])
            m_r=re.search(r'chimeric=(\d+),hybrid=(\d+)', f[5])
            base=dict(chrom=c, pos=p, side='.', sva_clips=0, sva_clips_opp=0, hyb_sva=hs, hyb_other=ho,
                      hyb_left_plus=lp, hyb_right_minus=rm, polya_same=0, polya_opp=0, clips_opp_any=0,
                      chim_L=m_l.group(1) if m_l else 'NA', hyb_L=m_l.group(2) if m_l else 'NA',
                      chim_R=m_r.group(1) if m_r else 'NA', hyb_R=m_r.group(2) if m_r else 'NA',
                      ref_sva_dist=dist_to(refsva.get(c, []), p), call_id=bed_id(f))
            if cls == SVA and conf == 'low':
                rows.append(dict(base, rule='R2'))
            elif cls == SVA:
                rows.append(dict(base, rule='R0'))
            elif hs >= 1:
                rows.append(dict(base, rule='R1'))
    kept=set()
    for line in opn(find(filenames.bp_merged_filt_g)):
        f=line.split('\t')
        kept.add((f[0], f[1], f[2], f[7]))
    for line in opn(find(filenames.bp_merged_all)):
        f=line.rstrip('\n').split('\t')
        if f[7] != SVA or (f[0], f[1], f[2], f[7]) in kept:
            continue
        c,p=f[0],(int(f[1]) + int(f[2])) // 2
        hs,ho,lp,rm=ev.hybrid_feats(c, p)
        rows.append(dict(rule='R4', chrom=c, pos=p, side='.', sva_clips=0, sva_clips_opp=0, hyb_sva=hs, hyb_other=ho,
                         hyb_left_plus=lp, hyb_right_minus=rm, polya_same=0, polya_opp=0, clips_opp_any=0,
                         chim_R=f[3].split(':')[1], chim_L=f[4].split(':')[1], hyb_R=f[12], hyb_L=f[13],
                         ref_sva_dist=dist_to(refsva.get(c, []), p), pooled=f))
    return rows


def derived(r):
    if 'chim_total' not in r:
        try:
            r['chim_total']=sum(int(float(r[k])) for k in ('chim_L', 'chim_R') if r.get(k) not in (None, '', 'NA'))
        except ValueError:
            r['chim_total']=''
    if 'polya_any' not in r:
        r['polya_any']=int(r.get('polya_same') or 0) + int(r.get('polya_opp') or 0)
    return r


def passes(r, rule):
    derived(r)
    for k,(lo,hi) in rule.items():
        v=r.get(k, '')
        if v in ('', 'NA', '-', None):
            return False
        v=float(v)
        if (lo is not None and v < lo) or (hi is not None and v > hi):
            return False
    return True


def ival(x):
    try:
        return int(float(x))
    except (TypeError, ValueError):
        return 0


def added_bed_line(r):
    '''MEGAnE BED line for an added call; an R clip (mapped part ending at the junction) gives MEI_left:ref_pos,
    an L clip MEI_right:ref_pos'''
    c,p,rule=r['chrom'],r['pos'],r['rule']
    hl,hr=ival(r.get('hyb_left_plus')),ival(r.get('hyb_right_minus'))
    if rule == 'R3':
        q=r['opp_pos'].most_common(1)[0][0] if r['opp_pos'] else p
        if r['side'] == 'R':
            left,right,cl,cr=p,q,ival(r['sva_clips']),ival(r['clips_opp_any'])
        else:
            left,right,cl,cr=q,p,ival(r['clips_opp_any']),ival(r['sva_clips'])
    elif rule == 'R4':
        f=r['pooled']
        left,cl=(int(x) for x in f[3].split(':'))
        right,cr=(int(x) for x in f[4].split(':'))
        hl,hr=ival(f[12]),ival(f[13])
    else:
        left=right=p
        cl=cr=0
    rid='rescue_%s_%s_%d' % (rule, c, p)
    return rid, [c, str(min(left, right)), str(max(left, right)), SVA,
                 'MEI_left:ref_pos=%d,chimeric=%d,hybrid=%d' % (left, cl, hl),
                 'MEI_right:ref_pos=%d,chimeric=%d,hybrid=%d' % (right, cr, hr),
                 'confidence:low', 'unique:yes,50bp_or_longer:yes,orig_conf:low',
                 'subfamily_pred:status=FAILED,MEI=NA', '3transduction:no', 'ID=%s;' % rid]


def rescue(args, params, filenames):
    '''find SVA candidates, append the added calls to MEI_final_gaussian.bed, write sva_rescue.txt'''
    log.logger.debug('started')
    try:
        rules=DEFAULT_RULES
        if args.sva_rules is not None:
            rules=json.load(open(args.sva_rules))
        n2c=library(args.rep, args.rep_headers_to_be_removed)
        refsva=ref_sva(args.repout)
        ev=Evidence(filenames, n2c)
        rows=r3_r5_candidates(ev, refsva)
        scan_opposite_clips(filenames, rows)
        rows += call_candidates(ev, filenames, refsva)
        chosen=[r for r in rows if r['rule'] in rules and any(passes(r, alt) for alt in rules[r['rule']])]
        add=[]
        order={'R3': 0, 'R4': 1, 'R5': 2}
        for r in sorted((r for r in chosen if r['rule'] in order), key=lambda r: order[r['rule']]):
            if not any(x['chrom'] == r['chrom'] and abs(x['pos'] - r['pos']) <= NEAR for x in add):
                add.append(r)  # one added call per site, R3 before R4 before R5
        actions=[]
        for r in chosen:
            if r['rule'] in ('R0', 'R1', 'R2'):
                actions.append((r['call_id'], r['rule'], r))
        lines=[]
        for r in sorted(add, key=lambda r: (r['chrom'], r['pos'])):
            rid,f=added_bed_line(r)
            lines.append('\t'.join(f) + '\n')
            actions.append((rid, r['rule'], r))
        with open(filenames.bp_final_g, 'a') as outfile:
            outfile.write(''.join(lines))
        keys=['chrom', 'pos', 'side', 'sva_clips', 'clips_opp_any', 'polya_any', 'polya_opp', 'hyb_sva',
              'hyb_right_minus', 'chim_total', 'ref_sva_dist']
        with open(os.path.join(args.outdir, ACTIONS_FILE), 'w') as outfile:
            outfile.write('#id\trule\t' + '\t'.join(keys) + '\n')
            for rid,rule,r in actions:
                outfile.write('%s\t%s\t%s\n' % (rid, rule, '\t'.join(str(r.get(k, '')) for k in keys)))
        n=collections.Counter(rule for _,rule,_ in actions)
        log.logger.info('SVA rescue: %s.' % ', '.join('%s=%d' % (k, n[k]) for k in sorted(n)))
    except:
        log.logger.error('\n'+ traceback.format_exc())
        exit(1)


def load_actions(args, filenames):
    '''id -> rule when the BED being written is MEI_final_gaussian.bed of a run with the rescue, else None'''
    p=os.path.join(args.outdir, ACTIONS_FILE)
    if getattr(args, 'no_sva_rescue', True) is True or not os.path.exists(p) or \
            os.path.abspath(args.ins_bed) != os.path.abspath(filenames.bp_final_g):
        return None
    out={}
    with open(p) as infile:
        for line in infile:
            if not line.startswith('#'):
                f=line.split('\t')
                out[f[0]]=f[1]
    return out


def apply_to_record(rule, svtype, filt, cn):
    '''one record of a run with the rescue -> (svtype, filt, cn, INFO suffix); rule is None for records the
    rescue did not select; filt is the ';'-joined FILTER, cn the CN value'''
    info=''
    keep=[x for x in filt.split(';') if x == 'Y']  # chrY in a female stays filtered
    if rule == 'R0':
        if filt == 'PASS':
            filt='RefSVA'
        else:
            rule=None  # already filtered: unchanged, so no RESCUE tag
    elif rule == 'R1':
        svtype=SVA
        filt=';'.join(keep) if keep else 'PASS'
    elif rule is not None:  # R2 and added calls
        filt=';'.join(keep) if keep else 'PASS'
    if rule is not None:
        info += ';RESCUE=%s' % rule
    if filt == 'PASS' and svtype == SVA and str(cn) == '1.5':
        cn=2
        info += ';CN_UNDECIDED=hom'
    return svtype, filt, cn, info


HEADER=['##FILTER=<ID=RefSVA,Description="SVA call inside or within 1 kb of a reference SVA (SVA rescue rule R0)">\n',
        '##INFO=<ID=RESCUE,Number=1,Type=String,Description="SVA rescue rule that changed or added this record (R0-R5)">\n',
        '##INFO=<ID=CN_UNDECIDED,Number=1,Type=String,Description="Genotyper undecided (CN 1.5); hom = SVA called homozygous">\n']
