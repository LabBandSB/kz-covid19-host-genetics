#!/usr/bin/env python3
"""Helpers for the analysis scripts (standard library only).
  covar     <eigenvec> <pheno_covar.tsv> <out_covar> <out_pheno>   join PCs with clinical covariates (unrelated samples only)
  hgi       <gw.pvar> <hgi.txt.gz> <out.tsv>                       match HGI variants to our variant IDs (b37)
  rsids     <hgi.txt.gz> <gw.pvar> <rsid list> <out ids>           find our variant IDs for rsIDs via the HGI file
  gwas      <glm file> <out prefix>                                lambda, top hits, thinned plotting file
"""
import gzip, math, random, sys


def opn(p):
    return gzip.open(p, 'rt') if p.endswith('.gz') else open(p)


def covar(eig, pc_file, out_c, out_p):
    pcs = {}
    with open(eig) as f:
        h = f.readline().rstrip('\n').split('\t')
        iid = h.index('IID') if 'IID' in h else h.index('#IID')
        for ln in f:
            x = ln.rstrip('\n').split('\t')
            pcs[x[iid]] = x[iid + 1:iid + 6]                        # PC1-PC5
    with open(pc_file) as f, open(out_c, 'w') as oc, open(out_p, 'w') as op:
        h = f.readline().rstrip('\n').split('\t')
        oc.write('#IID\tage\tsex_clin\tbmi\tPC1\tPC2\tPC3\tPC4\tPC5\n')
        op.write('#IID\tcrit\tsev\tlongcovid\n')
        n = 0
        for ln in f:
            r = dict(zip(h, ln.rstrip('\n').split('\t')))
            s = r['#IID']
            if s not in pcs:
                continue
            n += 1
            oc.write('\t'.join([s, r['age'], r['sex_clin'], r['bmi']] + pcs[s]) + '\n')
            op.write('\t'.join([s, r['crit'], r['sev'], r['longcovid']]) + '\n')
    print(f'covariates written for {n} unrelated samples with clinical data')


def load_pvar(p):
    """(chrom, pos) -> list of (id, ref, alt); several records at one position are all kept"""
    d = {}
    with opn(p) as f:
        for ln in f:
            if ln[0] == '#':
                continue
            c, pos, vid, ref, alt = ln.split('\t')[:5]
            d.setdefault((c.replace('chr', ''), pos), []).append((vid, ref, alt.strip()))
    return d


def match(d, c, pos, ref, alt):
    """our record with exactly these two alleles (either orientation), or None"""
    hits = [r for r in d.get((c.replace('chr', ''), pos), ()) if {r[1], r[2]} == {ref, alt}]
    return hits[0] if len(hits) == 1 else ('DUP' if hits else None)


def hgi(pvar, hg, out):
    d = load_pvar(pvar)
    comp = str.maketrans('ACGT', 'TGCA')
    n = m = pal = 0
    with opn(hg) as f, open(out, 'w') as o:
        h = f.readline().lstrip('#').rstrip('\n').split('\t')
        ix = {k: h.index(k) for k in ['CHR', 'POS', 'REF', 'ALT', 'all_inv_var_meta_beta', 'all_inv_var_meta_p',
                                      'all_meta_AF', 'rsid']}
        o.write('ID\tA1\tBETA\tP\trsid\n')
        for ln in f:
            x = ln.rstrip('\n').split('\t')
            n += 1
            ref, alt = x[ix['REF']], x[ix['ALT']]
            if len(ref) != 1 or len(alt) != 1:
                continue
            hit = match(d, x[ix['CHR']], x[ix['POS']], ref, alt)
            if not hit or hit == 'DUP':
                continue
            try:
                af = float(x[ix['all_meta_AF']]); b = float(x[ix['all_inv_var_meta_beta']]); p = float(x[ix['all_inv_var_meta_p']])
            except ValueError:
                continue
            if ref.translate(comp) == alt and 0.4 <= af <= 0.6:        # ambiguous palindromic SNP
                pal += 1
                continue
            m += 1
            o.write(f'{hit[0]}\t{alt}\t{b}\t{p}\t{x[ix["rsid"]]}\n')
    print(f'HGI {hg}: {n:,} variants, {m:,} matched to our SNVs ({pal:,} palindromic AF 0.4-0.6 skipped)')


def rsids(hg, pvar, lst, out):
    want = {ln.split()[0] for ln in open(lst) if ln.strip() and not ln.startswith('#')}
    pos = {}
    with opn(hg) as f:
        h = f.readline().lstrip('#').rstrip('\n').split('\t')
        ci, pi, ri = h.index('CHR'), h.index('POS'), h.index('rsid')
        fi, ai = h.index('REF'), h.index('ALT')
        for ln in f:
            x = ln.rstrip('\n').split('\t')
            if x[ri] in want:
                pos.setdefault(x[ri], []).append((x[ci], x[pi], x[fi], x[ai]))
    d = load_pvar(pvar)
    with open(out, 'w') as o, open(out + '.map', 'w') as om:
        om.write('rsid\thgi_b37\tour_id\tstatus\n')
        for r in sorted(want):
            recs = pos.get(r, [])
            ms = [match(d, *x) for x in recs]
            hits = {m[0] for m in ms if m and m != 'DUP'}
            loc = ';'.join(':'.join(x) for x in recs) or 'NA'
            st = ('ok' if len(hits) == 1 else 'ambiguous' if hits else
                  'not_in_HGI' if not recs else 'duplicate_cohort_match' if 'DUP' in ms else
                  'not_in_our_SNVs_or_allele_mismatch')
            om.write(f'{r}\t{loc}\t{",".join(sorted(hits)) or "NA"}\t{st}\n')
            if len(hits) == 1:
                o.write(hits.pop() + '\n')
    print(open(out + '.map').read())


def gwas(fn, pre):
    rows, chis = [], []
    with open(fn) as f:
        h = f.readline().lstrip('#').rstrip('\n').split('\t')
        pi = h.index('P')
        for ln in f:
            x = ln.rstrip('\n').split('\t')
            if x[pi] in ('NA', ''):
                continue
            p = float(x[pi])
            rows.append((p, x))
            if p > 0:
                # chi-square (1 df) from p via inverse survival of normal
                chis.append(p)
    chis.sort()
    med = chis[len(chis) // 2]
    # median chi2 for 1 df corresponding to the median p
    z = normal_isf(med / 2)
    lam = z * z / 0.4549
    rows.sort(key=lambda r: r[0])
    with open(pre + '.summary.txt', 'w') as o:
        o.write(f'{fn}\nvariants tested: {len(rows):,}\nlambda (genomic inflation): {lam:.3f}\n'
                f'p < 5e-8: {sum(1 for p, _ in rows if p < 5e-8)}\np < 1e-6: {sum(1 for p, _ in rows if p < 1e-6)}\n'
                f'p < 1e-5: {sum(1 for p, _ in rows if p < 1e-5)}\n')
    with open(pre + '.top.tsv', 'w') as o:
        o.write('\t'.join(h) + '\n')
        for p, x in rows[:200]:
            o.write('\t'.join(x) + '\n')
    random.seed(1)
    ci, bi = h.index('CHROM'), h.index('POS')
    with gzip.open(pre + '.plot.tsv.gz', 'wt') as o:
        o.write('CHROM\tPOS\tP\n')
        for p, x in rows:
            if p < 0.01 or random.random() < 0.02:
                o.write(f'{x[ci]}\t{x[bi]}\t{p}\n')
    print(open(pre + '.summary.txt').read())


def normal_isf(q):
    lo, hi = 0.0, 40.0
    for _ in range(200):
        mid = (lo + hi) / 2
        if 0.5 * math.erfc(mid / math.sqrt(2)) > q:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


if __name__ == '__main__':
    cmd = sys.argv[1]
    {'covar': covar, 'hgi': hgi, 'rsids': rsids, 'gwas': gwas}[cmd](*sys.argv[2:])
