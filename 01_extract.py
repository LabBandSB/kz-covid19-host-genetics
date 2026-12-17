#!/usr/bin/env python3
"""Per-sample QC tables and extraction from the merged call set. Standard library only.
Writes sample_qc.tsv, candidates.tsv, gene_variants.tsv and pca_sites.tsv.gz.
A missing genotype in the merged file means no variant was called in that person.
"""
import argparse, glob, gzip, os, subprocess, sys
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor

CHROMS = [f'chr{i}' for i in range(1, 23)] + ['chrX']
PAR = [(60001, 2699520), (154931044, 155260560)]          # hg19 chrX pseudo-autosomal regions
TS = {('A', 'G'), ('G', 'A'), ('C', 'T'), ('T', 'C')}


def opener(p):
    if p.endswith('.gz'):
        pr = subprocess.Popen(['zcat', p], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
        return pr.stdout
    return open(p)


def hist_median(h):
    n = sum(h.values())
    if not n:
        return ''
    c = 0
    for k in sorted(h):
        c += h[k]
        if c >= n / 2:
            return k


def sample_qc(path):
    s = os.path.basename(path).split('.')[0]
    c = Counter()
    dp, gq = Counter(), Counter()
    for ln in opener(path):
        if ln[0] == '#':
            continue
        f = ln.rstrip('\n').split('\t')
        if f[0] not in CHROMS:
            continue
        c['records'] += 1
        if f[6] != 'PASS':
            continue
        fmt = f[8].split(':')
        v = dict(zip(fmt, f[9].split(':')))
        gt = v.get('GT', './.').replace('|', '/')
        if gt in ('./.', '0/0', '.'):
            continue
        c['pass'] += 1
        alts = f[4].split(',')
        snv = len(f[3]) == 1 and all(len(a) == 1 for a in alts)
        a = gt.split('/')
        het = a[0] != a[1]
        if not snv:
            c['indel'] += 1
            continue
        c['snv'] += 1
        c['het' if het else 'hom'] += 1
        if len(alts) == 1:
            c['ts' if (f[3], alts[0]) in TS else 'tv'] += 1
        if f[0] == 'chrX' and not any(x <= int(f[1]) <= y for x, y in PAR):
            c['x_het' if het else 'x_hom'] += 1
        if v.get('DP', '.').isdigit():
            dp[min(int(v['DP']), 200)] += 1
        if v.get('GQ', '.').isdigit():
            gq[min(int(v['GQ']), 99)] += 1
    return s, c, hist_median(dp), hist_median(gq)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--dir', required=True, help='folder with <id>.vcf.gz per-sample VCFs')
    ap.add_argument('--merged', required=True)
    ap.add_argument('--snps', required=True, help='rsIDs, one per line (first column), # comments allowed')
    ap.add_argument('--genes', required=True, help='gene symbols, one per line')
    ap.add_argument('--gtf', required=True, help='hg19 GTF (GENCODE v19)')
    ap.add_argument('--out', required=True)
    ap.add_argument('--threads', type=int, default=12)
    ap.add_argument('--step-kb', type=int, default=100)
    ap.add_argument('--skip-qc', action='store_true')
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    # ---------- A. per-sample QC
    if not a.skip_qc:
        files = sorted(p for p in glob.glob(os.path.join(a.dir, '*.vcf.gz')))
        print(f'A. per-sample QC on {len(files)} VCFs', flush=True)
        with open(os.path.join(a.out, 'sample_qc.tsv'), 'w') as o, ProcessPoolExecutor(a.threads) as ex:
            o.write('sample\trecords\tpass_variants\tsnv\tindel\thet\thom_alt\thet_hom\ttitv\tx_het_frac\t'
                    'median_dp\tmedian_gq\n')
            for k, (s, c, mdp, mgq) in enumerate(ex.map(sample_qc, files), 1):
                hh = c['het'] / c['hom'] if c['hom'] else 0
                tt = c['ts'] / c['tv'] if c['tv'] else 0
                xh = c['x_het'] / (c['x_het'] + c['x_hom']) if c['x_het'] + c['x_hom'] else 0
                o.write(f"{s}\t{c['records']}\t{c['pass']}\t{c['snv']}\t{c['indel']}\t{c['het']}\t{c['hom']}\t"
                        f"{hh:.2f}\t{tt:.3f}\t{xh:.3f}\t{mdp}\t{mgq}\n")
                if k % 25 == 0:
                    print(f'  {k}/{len(files)}', flush=True)

    # ---------- B. merged VCF
    rs = {ln.split()[0] for ln in open(a.snps) if ln.strip() and not ln.startswith('#')}
    genes = {ln.split()[0] for ln in open(a.genes) if ln.strip() and not ln.startswith('#')}
    spans = defaultdict(list)
    found = set()
    for ln in opener(a.gtf):
        if ln[0] == '#':
            continue
        f = ln.split('\t')
        if len(f) < 9 or f[2] != 'gene':
            continue
        g = f[8].split('gene_name "')[1].split('"')[0] if 'gene_name "' in f[8] else ''
        if g in genes:
            spans[f[0]].append((int(f[3]) - 2000, int(f[4]) + 2000, g))
            found.add(g)
    print(f'B. genes placed: {len(found)} of {len(genes)}; missing: {sorted(genes - found) or "none"}', flush=True)
    print(f'   candidate rsIDs: {len(rs)}', flush=True)
    step = a.step_kb * 1000
    cand = open(os.path.join(a.out, 'candidates.tsv'), 'w')
    genev = open(os.path.join(a.out, 'gene_variants.tsv'), 'w')
    pca = gzip.open(os.path.join(a.out, 'pca_sites.tsv.gz'), 'wt')
    samples, last_bin, n, seen_rs = None, {}, 0, set()
    for ln in opener(a.merged):
        if ln[0] == '#':
            if ln.startswith('#CHROM'):
                samples = ln.rstrip('\n').split('\t')[9:]
                hdr = 'chrom\tpos\tid\tref\talt\tfilter\t' + '\t'.join(samples) + '\n'
                cand.write(hdr)
                pca.write(hdr)
                genev.write('chrom\tpos\tid\tref\talt\tfilter\tgene\tn_carriers\tcarriers(sample:GT:AD:DP:GQ)\n')
            continue
        n += 1
        if n % 5_000_000 == 0:
            print(f'  {n:,} records', flush=True)
        head = ln.split('\t', 9)
        ch, pos, vid, ref, alt, flt = head[0], int(head[1]), head[2], head[3], head[4], head[6]
        if ch not in CHROMS:
            continue
        is_c = vid in rs or any(x in rs for x in vid.split(';'))
        g_hit = [g for x, y, g in spans.get(ch, ()) if x <= pos <= y]
        b = pos // step
        want_pca = (flt == 'PASS' and len(ref) == 1 and len(alt) == 1 and last_bin.get(ch) != b)
        if want_pca:
            info = head[7]
            ac = next((int(x[3:]) for x in info.split(';') if x.startswith('AC=')), 0)
            want_pca = 0.05 * 2 * len(samples) <= ac <= 0.5 * 2 * len(samples)   # AF 5-50% if './.' = reference
        if not (is_c or g_hit or want_pca):
            continue
        fs = ln.rstrip('\n').split('\t')
        gts = fs[9:]
        if is_c:
            seen_rs.update(x for x in vid.split(';') if x in rs)
            cand.write('\t'.join(fs[:5] + [flt]) + '\t' + '\t'.join(
                ':'.join(x.split(':')[:4]) for x in gts) + '\n')
        if g_hit:
            car = [f'{s}:{":".join(x.split(":")[:4])}' for s, x in zip(samples, gts)
                   if not x.startswith('./.') and not x.startswith('0/0')]
            genev.write('\t'.join(fs[:5] + [flt, ','.join(sorted(set(g_hit))), str(len(car)), ','.join(car)]) + '\n')
        if want_pca:
            last_bin[ch] = b
            row = []
            for x in gts:
                gt = x.split(':')[0].replace('|', '/')
                row.append('.' if gt in ('./.', '.') else str(gt.count('1')))
            pca.write('\t'.join(fs[:5] + [flt]) + '\t' + '\t'.join(row) + '\n')
    for fh in (cand, genev, pca):
        fh.close()
    with open(os.path.join(a.out, 'extract_summary.txt'), 'w') as o:
        o.write(f'merged records read: {n:,}\nsamples: {len(samples)}\n'
                f'candidate rsIDs found: {len(seen_rs)} of {len(rs)}\nnot found: {" ".join(sorted(rs - seen_rs))}\n'
                f'genes placed: {len(found)} of {len(genes)}\n')
    print(open(os.path.join(a.out, 'extract_summary.txt')).read(), flush=True)
    print(f'done -> {a.out}', flush=True)


if __name__ == '__main__':
    main()
