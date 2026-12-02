"""Basin hopping for N equal circles in a container, maximising the radius r (Packomania conventions).
Containers (each side is a function g(c) >= r with gradient):
  crt          isosceles right triangle x >= 0, y >= 0, x + y <= 1
  ccq          circular quadrant x >= 0, y >= 0, |c| <= 1
  crc<a>       rectangle [-1/2, 1/2] x [-a/2, a/2], e.g. crc0.5
  cpt chx ... cxd ced   regular K-gon (K = 5..17), circumradius 1, centred at 0, one side horizontal at the bottom
Local step: sequential LP on (centres, r), accepted only if the true radius rises (the linearised distance never exceeds
the true one).  Perturbations: re-insert a few circles into the largest holes or jitter, relax overlaps (L-BFGS-B), SLP.
usage: pack2.py CONT N seconds seed coordsdir outdir"""
import sys, time, os, numpy as np
from scipy.optimize import linprog, minimize
from scipy.sparse import csr_matrix
S2 = np.sqrt(2.0); CONT = 'crt'; A = 1.0; DEADLINE = [float('inf')]
POLY = {'cpt': 5, 'chx': 6, 'chp': 7, 'coc': 8, 'cno': 9, 'cdc': 10, 'chd': 11, 'cdd': 12, 'ctd': 13, 'crd': 14, 'cpd': 15, 'cxd': 16, 'ced': 17}
PN = None   # (K, 2) outward unit normals of the regular K-gon (circumradius 1, flat side at the bottom)
def sides(C):
    """list of (g values (N,), gradient (N,2)) for every boundary side"""
    x, y = C[:, 0], C[:, 1]; one = np.ones_like(x); zero = np.zeros_like(x)
    if CONT == 'crt':
        return [(x, np.c_[one, zero]), (y, np.c_[zero, one]), ((1 - x - y) / S2, np.c_[-one, -one] / S2)]
    if CONT in POLY:
        h = np.cos(np.pi / len(PN)); return [(h - C @ n, np.tile(-n, (len(C), 1))) for n in PN]
    if CONT == 'csc':   # semicircle y >= 0, |c| <= 1
        nc = np.sqrt(x * x + y * y) + 1e-300
        return [(y, np.c_[zero, one]), (1 - nc, -C / nc[:, None])]
    if CONT == 'ccq':
        nc = np.sqrt(x * x + y * y) + 1e-300
        return [(x, np.c_[one, zero]), (y, np.c_[zero, one]), (1 - nc, -C / nc[:, None])]
    return [(x + 0.5, np.c_[one, zero]), (0.5 - x, np.c_[-one, zero]), (y + A / 2, np.c_[zero, one]), (A / 2 - y, np.c_[zero, -one])]
def sample(n, rng):
    if CONT == 'crc': return np.c_[rng.random(n) - 0.5, (rng.random(n) - 0.5) * A]
    Q = rng.random((n, 2)) * (2 if CONT in POLY else 1) - (1 if CONT in POLY else 0)
    if CONT == 'csc': Q[:, 0] = 2 * Q[:, 0] - 1
    return Q[np.min([g for g, _ in sides(Q)], axis=0) >= 0]
def feas_r(C):
    d = np.sqrt(((C[:, None, :] - C[None, :, :]) ** 2).sum(-1)); np.fill_diagonal(d, np.inf)
    return min(d.min() / 2, min(g.min() for g, _ in sides(C)))
def slp(C, r=None, iters=400, tol=1e-15):
    N = len(C); r = feas_r(C) if r is None else r; rho = max(0.05 * r, 1e-6); nv = 2 * N + 1; idx = np.arange(N)
    for it in range(iters):
        if time.time() > DEADLINE[0]: break
        D = C[:, None, :] - C[None, :, :]; d = np.sqrt((D ** 2).sum(-1))
        I, J = np.nonzero(np.triu(d < 2 * r + 6 * rho, 1)); u = D[I, J] / d[I, J][:, None]; m = len(I); k = np.arange(m)
        rows = [k, k, k, k, k]; cols = [2 * I, 2 * J, 2 * I + 1, 2 * J + 1, np.full(m, nv - 1)]
        vals = [-u[:, 0], u[:, 0], -u[:, 1], u[:, 1], np.full(m, 2.0)]; b = [d[I, J] - 2 * r]; base = m
        for g, G in sides(C):                      # -G.dc + dr <= g - r
            rr = base + idx; rows += [rr, rr, rr]; cols += [2 * idx, 2 * idx + 1, np.full(N, nv - 1)]
            vals += [-G[:, 0], -G[:, 1], np.ones(N)]; b.append(g - r); base += N
        Am = csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(base, nv))
        c = np.zeros(nv); c[-1] = -1
        tl = min(60.0, max(1.0, DEADLINE[0] - time.time()))   # HiGHS can stall inside one call: cap every LP
        res = linprog(c, A_ub=Am, b_ub=np.concatenate(b), bounds=[(-rho, rho)] * nv, method='highs', options={'time_limit': tl})
        if res.status != 0: rho *= 0.5; continue
        Cn = C + res.x[:-1].reshape(N, 2); rn = feas_r(Cn)
        if rn > r + tol: gain = rn - r; C, r = Cn, rn
        else: gain = 0
        if gain < 0.25 * rho * 1e-3: rho *= 0.5
        if rho < 1e-13: break
    return C, r
def relax(C, r, steps=300):
    N = len(C)
    def f(z):
        P = z.reshape(N, 2); D = P[:, None, :] - P[None, :, :]; d = np.sqrt((D ** 2).sum(-1)) + np.eye(N)
        o = np.maximum(0, 2 * r - d); np.fill_diagonal(o, 0)
        G = -((2 * o / d)[:, :, None] * D).sum(1); E = (o ** 2).sum() / 2
        for g, Gr in sides(P):
            v = np.maximum(0, r - g); E += (v ** 2).sum(); G += -2 * v[:, None] * Gr
        return E, G.ravel()
    res = minimize(f, C.ravel(), jac=True, method='L-BFGS-B', options={'maxiter': steps})
    return res.x.reshape(N, 2)
def holes(C, r, k, rng):
    Q = sample(4000, rng)
    dc = np.sqrt(((Q[:, None, :] - C[None, :, :]) ** 2).sum(-1)).min(1) - r
    db = np.min([g for g, _ in sides(Q)], axis=0)
    return Q[np.argsort(-np.minimum(dc, db))[:k * 5]]
def coordfile(cdir, N):
    return os.path.join(cdir, 'crc%d_%.12f.txt' % (N, A) if CONT == 'crc' else '%s%d.txt' % (CONT, N))
if __name__ == '__main__':
    CONT = sys.argv[1]
    if CONT.startswith('crc'): A = float(CONT[3:]); CONT = 'crc'
    if CONT in POLY:
        K = POLY[CONT]; ang = -np.pi / 2 + 2 * np.pi * np.arange(K) / K; PN = np.c_[np.cos(ang), np.sin(ang)]
    N, secs, seed = int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]); cdir, odir = sys.argv[5], sys.argv[6]
    rng = np.random.default_rng(seed); DEADLINE[0] = time.time() + secs
    C0 = np.loadtxt(coordfile(cdir, N)).reshape(-1, 3)[:, 1:3]; rrec = feas_r(C0)
    tag = os.path.basename(coordfile(cdir, N)).replace('.txt', '')
    Cb, rb = slp(C0.copy()); print('N=%d record r=%.15f  slp(record)=%.15f' % (N, rrec, rb), flush=True)
    Cc, rc = Cb.copy(), rb; t0 = time.time(); tries = 0
    while time.time() < DEADLINE[0]:
        tries += 1; C = Cc.copy(); mv = rng.random()
        if mv < 0.6:
            k = int(rng.integers(1, 5)); out = rng.choice(N, min(k, N), replace=False)
            keep = np.delete(C, out, 0); H = holes(keep, rc, k, rng); C = np.vstack([keep, H[rng.choice(len(H), len(out), replace=False)]])
        elif mv < 0.9: C = C + rng.normal(0, rng.choice([0.05, 0.2, 0.5]) * rc, C.shape)
        else: i = rng.integers(N); C[i] = sample(50, rng)[0]
        C = relax(C, rc * 0.999)
        if feas_r(C) <= 0: continue
        C, r = slp(C)
        if r > rb + 1e-14:
            rb, Cb = r, C.copy(); np.savetxt(os.path.join(odir, tag + '_best.txt'), np.column_stack([np.arange(1, N + 1), Cb]), fmt=['%d', '%.18f', '%.18f'])
            print('IMPROVED N=%d r=%.15f (record %.15f, +%.3e) try %d t=%.0fs' % (N, rb, rrec, rb - rrec, tries, time.time() - t0), flush=True)
        if r > rc - 1e-4 * rc * rng.random(): Cc, rc = C, r
    print('DONE N=%d tries=%d best=%.15f record=%.15f diff=%.3e' % (N, tries, rb, rrec, rb - rrec), flush=True)
