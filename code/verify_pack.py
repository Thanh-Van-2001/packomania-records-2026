"""Exact-decimal (50 digits) check of equal-circle packings against the Packomania record radius.
Containers:  crt  triangle x>=0, y>=0, x+y<=1          (files crt<N>_best.txt, radius file crt_web/radius.txt)
             ccq  quarter disc x>=0, y>=0, |c|<=1       (files ccq<N>_best.txt, radius file ccq_web/radius.txt)
             crc  rectangle [-1/2,1/2]x[-a/2,a/2]       (files crc<N>_<a>_best.txt, radius file crc_web/radius_<a*1000>.txt)
r = min(half the least centre distance, least distance of a centre to the boundary).
usage: verify_pack.py CONT dir_with_best_files [mingain] [pck_outdir]   (prints one line per file, NEW if gain > mingain;
with pck_outdir, writes each NEW packing as a Packomania submission file: radius (rounded down, 30 digits), author, x y)"""
import sys, os, re
from decimal import Decimal, getcontext
getcontext().prec = 50
HERE = os.path.dirname(os.path.abspath(__file__))
cont, d = sys.argv[1], sys.argv[2]; mingain = Decimal(sys.argv[3]) if len(sys.argv) > 3 else Decimal('1e-9')
S2 = Decimal(2).sqrt(); recs = {}
POLY = {'cpt': 5, 'chx': 6, 'chp': 7, 'coc': 8, 'cno': 9, 'cdc': 10, 'chd': 11, 'cdd': 12, 'ctd': 13, 'crd': 14, 'cpd': 15, 'cxd': 16, 'ced': 17}
if cont in POLY:   # regular K-gon, circumradius 1, flat side at the bottom: normals at -pi/2 + 2 pi j / K, apothem cos(pi/K)
    import mpmath; mpmath.mp.dps = 60; K = POLY[cont]
    PN = [(Decimal(mpmath.nstr(mpmath.cos(-mpmath.pi / 2 + 2 * mpmath.pi * j / K), 55)), Decimal(mpmath.nstr(mpmath.sin(-mpmath.pi / 2 + 2 * mpmath.pi * j / K), 55))) for j in range(K)]
    APO = Decimal(mpmath.nstr(mpmath.cos(mpmath.pi / K), 55))
def record(N, a):
    key = os.path.join(HERE, '%s_web' % cont, 'radius.txt' if cont != 'crc' else 'radius_%d.txt' % round(float(a) * 1000))
    if key not in recs: recs[key] = {int(l.split()[0]): Decimal(l.split()[1]) for l in open(key) if l.strip()}
    return recs[key].get(N)
def bound(x, y, a):
    if cont == 'crt': return min(x, y, (1 - x - y) / S2)
    if cont == 'ccq': return min(x, y, 1 - (x * x + y * y).sqrt())
    if cont in POLY: return min(APO - (u * x + v * y) for u, v in PN)
    return min(x + Decimal('0.5'), Decimal('0.5') - x, y + a / 2, a / 2 - y)
pat = {'crt': r'crt(\d+)_best\.txt', 'ccq': r'ccq(\d+)_best\.txt', 'crc': r'crc(\d+)_(\d\.\d+)_best\.txt'}.get(cont, cont + r'(\d+)_best\.txt')
rows = []; pdir = sys.argv[4] if len(sys.argv) > 4 else None; AUTHOR = 'Thanh Van Nguyen'
from decimal import ROUND_FLOOR
for f in sorted(os.listdir(d)):
    m = re.fullmatch(pat, f)
    if not m: continue
    N = int(m.group(1)); a = Decimal(m.group(2)) if cont == 'crc' else None
    C = [(Decimal(p), Decimal(q)) for _, p, q in (l.split() for l in open(os.path.join(d, f)) if l.strip())]
    assert len(C) == N, f
    md2 = min((C[i][0] - C[j][0]) ** 2 + (C[i][1] - C[j][1]) ** 2 for i in range(N) for j in range(i))
    r = min(md2.sqrt() / 2, min(bound(x, y, a) for x, y in C)); rec = record(N, a)
    if rec is None: print('%s: no record' % f); continue
    g = r - rec; rows.append((f, g))
    if pdir and g > mingain:
        name = f.replace('_best.txt', '.pck')
        with open(os.path.join(pdir, name), 'w', newline='\n') as o:
            o.write('%s\n%s\n' % (r.quantize(Decimal('1e-30'), rounding=ROUND_FLOOR), AUTHOR))
            for x, y in C: o.write('%s %s\n' % (x, y))
    print('%-34s N=%3d  r=%s  record=%s  gain=%.3e  %s' % (f, N, str(r)[:22], str(rec)[:22], g, 'NEW' if g > mingain else '-'))
print('improved (gain > %s): %d of %d' % (mingain, sum(1 for _, g in rows if g > mingain), len(rows)))
