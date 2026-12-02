"""Check every packing in packings/ with 50-digit decimal arithmetic.

For each .pck file (line 1: radius, line 2: author, then one "x y" centre per line) the script computes
    r = min( half the least distance between two centres,  least distance from a centre to the boundary )
and checks that (1) r is at least the radius written in line 1, and (2) that radius beats the previous Packomania
record listed in summary.csv.

Containers (the conventions of the Packomania coordinate files):
    crt        isosceles right triangle  x >= 0, y >= 0, x + y <= 1
    ccq        circular quadrant         x >= 0, y >= 0, x^2 + y^2 <= 1
    crc        rectangle                 [-1/2, 1/2] x [-a/2, a/2], a in the file name (crc<N>_<a>.pck)
    cpt ... ced  regular K-gon (K = 5..17), circumradius 1, centred at 0, one side horizontal at the bottom

usage: python verify_pck.py            (needs mpmath for the polygon normals)"""
import os, re, csv, sys
from decimal import Decimal, getcontext
import mpmath
getcontext().prec = 50; mpmath.mp.dps = 60
HERE = os.path.dirname(os.path.abspath(__file__))
POLY = {'cpt': 5, 'chx': 6, 'chp': 7, 'coc': 8, 'cno': 9, 'cdc': 10, 'chd': 11, 'cdd': 12, 'ctd': 13, 'crd': 14, 'cpd': 15, 'cxd': 16, 'ced': 17}
D = lambda v: Decimal(mpmath.nstr(v, 55))
def polygon(K):
    ang = [-mpmath.pi / 2 + 2 * mpmath.pi * j / K for j in range(K)]
    return [(D(mpmath.cos(a)), D(mpmath.sin(a))) for a in ang], D(mpmath.cos(mpmath.pi / K))
S2 = Decimal(2).sqrt(); HALF = Decimal('0.5'); polys = {}
def boundary(table, x, y, a):
    if table == 'crt': return min(x, y, (1 - x - y) / S2)
    if table == 'ccq': return min(x, y, 1 - (x * x + y * y).sqrt())
    if table == 'crc': return min(x + HALF, HALF - x, y + a / 2, a / 2 - y)
    if table not in polys: polys[table] = polygon(POLY[table])
    normals, apothem = polys[table]
    return min(apothem - (u * x + v * y) for u, v in normals)
old = {row['packing']: Decimal(row['old_record_radius']) for row in csv.DictReader(open(os.path.join(HERE, 'summary.csv')))}
bad = 0; count = 0; worst = None
for table in sorted(os.listdir(os.path.join(HERE, 'packings'))):
    for f in sorted(os.listdir(os.path.join(HERE, 'packings', table))):
        lines = [l.split() for l in open(os.path.join(HERE, 'packings', table, f)) if l.strip()]
        stated = Decimal(lines[0][0]); C = [(Decimal(p), Decimal(q)) for p, q in lines[2:]]
        N = int(re.match(r'[a-z]+(\d+)', f).group(1)); a = Decimal(f.split('_')[1][:-4]) if table == 'crc' else None
        assert len(C) == N, f
        md2 = min((C[i][0] - C[j][0]) ** 2 + (C[i][1] - C[j][1]) ** 2 for i in range(N) for j in range(i))
        r = min(md2.sqrt() / 2, min(boundary(table, x, y, a) for x, y in C))
        name = f[:-4]; ok = r >= stated and stated > old[name]
        count += 1; bad += not ok
        if not ok: print('FAIL', f, r, stated, old[name])
        gain = stated - old[name]
        if worst is None or gain < worst[0]: worst = (gain, f)
    print('%-4s checked' % table, flush=True)
print('%d packings checked, %d failures; smallest gain %.3e (%s)' % (count, bad, worst[0], worst[1]))
sys.exit(1 if bad else 0)
