"""Merge result files from several machines (best radius per table and N), verify each in exact decimal against the
Packomania record, and write the submission: one .pck per new record in <out>/<table>/, a summary CSV, and a zip.
usage: build_submission.py OUT TABLE=dir1,dir2,... [TABLE=...]
  TABLE is crt, ccq, crc (all aspect ratios) or a polygon prefix (cpt, cxd, ...).  Result files are <tag>_best.txt."""
import sys, os, re, shutil, subprocess, csv, zipfile, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
out = sys.argv[1]; os.makedirs(out, exist_ok=True)
import pack2
def radius(table, f):
    C = np.loadtxt(f).reshape(-1, 3)[:, 1:3]
    pack2.CONT = table
    if table == 'crc': pack2.A = float(re.search(r'_(\d\.\d+)_best', f).group(1))
    if table in pack2.POLY:
        K = pack2.POLY[table]; ang = -np.pi / 2 + 2 * np.pi * np.arange(K) / K; pack2.PN = np.c_[np.cos(ang), np.sin(ang)]
    return pack2.feas_r(C)
rows = []
for spec in sys.argv[2:]:
    table, dirs = spec.split('='); best = {}
    for d in dirs.split(','):
        for f in os.listdir(d):
            if not (f.startswith(table) and f.endswith('_best.txt')) or not re.fullmatch(r'[a-z]+\d+(_\d\.\d+)?_best\.txt', f): continue
            if table != 'crc' and '_0.' in f: continue
            r = radius(table, os.path.join(d, f))
            if f not in best or r > best[f][0]: best[f] = (r, os.path.join(d, f))
    merged = os.path.join(out, '_merged_' + table); os.makedirs(merged, exist_ok=True)
    for f, (r, src) in best.items(): shutil.copy(src, os.path.join(merged, f))
    pdir = os.path.join(out, table); os.makedirs(pdir, exist_ok=True)
    res = subprocess.run([sys.executable, os.path.join(HERE, 'verify_pack.py'), table, merged, '1e-9', pdir], capture_output=True, text=True).stdout
    for l in res.splitlines():
        m = re.match(r'(\S+)\s+N=\s*(\d+)\s+r=(\S+)\s+record=(\S+)\s+gain=(\S+)\s+(NEW|-)', l)
        if m and m.group(6) == 'NEW': rows.append((table, m.group(1).replace('_best.txt', ''), int(m.group(2)), m.group(4), m.group(3), m.group(5)))
    print(table, 'candidates', len(best), '->', res.strip().splitlines()[-1])
with open(os.path.join(out, 'summary.csv'), 'w', newline='') as fh:
    w = csv.writer(fh); w.writerow(['table', 'packing', 'N', 'old_record_radius', 'new_radius', 'gain']); w.writerows(sorted(rows))
zp = os.path.join(out, 'packomania_submission.zip')
with zipfile.ZipFile(zp, 'w', zipfile.ZIP_DEFLATED) as z:
    for table in sorted({r[0] for r in rows}):
        for f in sorted(os.listdir(os.path.join(out, table))): z.write(os.path.join(out, table, f), os.path.join(table, f))
    z.write(os.path.join(out, 'summary.csv'), 'summary.csv')
print('new records:', len(rows), ' zip:', zp, os.path.getsize(zp) // 1024, 'KB')
