#!/usr/bin/env python3
"""Exact verifier for gamma_{2}(G box H) >= c0 gamma(G) gamma(H).      usage: verify_bhk2_upgrade.py cert.json [nproc] [part/parts]
No floating point is used in any accept decision.  Linear conditions: fractions.Fraction.
Row inequality: interval arithmetic on int64 fixed point (unit 2^-24), every operation rounded outward, overflow flagged and never accepted."""
import sys, json
from fractions import Fraction as Q
from math import factorial
import numpy as np
if not __debug__: raise RuntimeError("assertions required")
SH = 24; ONE = 1 << SH; LIM = (1 << 31) - 1; SMIN = 3*ONE//16
fl = lambda q: (Q(q) * ONE).__floor__()
ce = lambda q: (Q(q) * ONE).__ceil__()
# ---------- interval primitives: pairs (lo,hi) of int64 arrays ----------
OVF = [None]                                     # per-box flag: an operand left the safe range; such a box is never accepted
def _g(v):
    if v.size and (v.max() > LIM or v.min() < -LIM):
        assert OVF[0] is not None and v.shape == OVF[0].shape, "overflow"; OVF[0] |= (v > LIM) | (v < -LIM); return np.clip(v, -LIM, LIM)
    return v
def imul(a, b):
    a = (_g(a[0]), _g(a[1])); b = (_g(b[0]), _g(b[1])); p = (a[0]*b[0], a[0]*b[1], a[1]*b[0], a[1]*b[1])
    lo = np.minimum(np.minimum(p[0], p[1]), np.minimum(p[2], p[3])); hi = np.maximum(np.maximum(p[0], p[1]), np.maximum(p[2], p[3]))
    return lo >> SH, -((-hi) >> SH)
iadd = lambda a, b: (a[0]+b[0], a[1]+b[1])
ineg = lambda a: (-a[1], -a[0])
def _exptab():
    # e^{-n/64}, n<=1024, by rational Taylor enclosure of e^{-1/64} and outward rounded powers at 2^-60
    t = Q(1, 64); lo = sum((-t)**k / factorial(k) for k in range(8)); hi = lo + t**8 / factorial(8); S = 1 << 60
    L, H = [S], [S]; a, b = (lo*S).__floor__(), (hi*S).__ceil__()
    for _ in range(1024): L.append((L[-1]*a) >> 60); H.append(-((-H[-1]*b) >> 60))
    return np.array([v >> (60-SH) for v in L]), np.array([-((-v) >> (60-SH)) for v in H])
ELO, EHI = _exptab()
def exp_pt(t):                                   # enclosure of e^{-t}, t>=0 fixed-point array; t>16 is clamped for lo=0
    big = t >= 16*ONE; u = np.where(big, 0, t); n = u >> (SH-6); r = u - (n << (SH-6))      # 0<=r<1/64
    r2l, r2h = (r*r) >> SH, -((-(r*r)) >> SH); r3l, r3h = (r2l*r) >> SH, -((-(r2h*r)) >> SH)
    lo = ONE - r + (r2l >> 1) - (r3h // 6 + 1); hi = ONE - r + ((r2h + 1) >> 1) - r3l // 6 + 2     # r^4/24 < one unit
    lo = (ELO[n]*lo) >> SH; hi = -((-(EHI[n]*hi)) >> SH)
    return np.where(big, 0, lo), np.where(big, EHI[1024], np.minimum(hi, ONE))
def iexp(t): return exp_pt(np.maximum(t[1], 0))[0], exp_pt(np.maximum(t[0], 0))[1]      # callers guarantee true t>=0
DEG = 16
C1 = [(fl(Q((-2)**k, factorial(k+1))), ce(Q((-2)**k, factorial(k+1)))) for k in range(DEG)]          # (1-e^-t)/t
C2 = [(fl(Q((-2)**k*(k+1), factorial(k+2))), ce(Q((-2)**k*(k+1), factorial(k+2)))) for k in range(DEG)]   # (1-(1+t)e^-t)/t^2
def poly(c, t):                                  # coefficients are for the variable t/2 in [0,1]; alternating tail below 2^16*17/18! < one unit
    assert t.size == 0 or (t.min() >= 0 and t.max() <= 2*ONE); lo = np.full_like(t, c[-1][0]); hi = np.full_like(t, c[-1][1])
    for a, b in c[-2::-1]:
        lo = ((lo*t) >> (SH+1)) + a; hi = -((-(hi*t)) >> (SH+1)) + b          # t>=0
    return lo - 1, hi + 1
def imono(c, t): return poly(c, t[1])[0], poly(c, t[0])[1]                # both functions decrease on t>=0
# ---------- value+gradient enclosures (variables K,s,b) ----------
class V:
    def __init__(s, v, d): s.v = v; s.d = d
    def __add__(s, o): return V(iadd(s.v, o.v), [iadd(a, b) for a, b in zip(s.d, o.d)])
    def __neg__(s): return V(ineg(s.v), [ineg(a) for a in s.d])
    def __sub__(s, o): return s + (-o)
    def __mul__(s, o): return V(imul(s.v, o.v), [iadd(imul(s.v, b), imul(a, o.v)) for a, b in zip(s.d, o.d)])
def const(lo, hi, n):
    z = np.zeros(n, np.int64); return V((np.broadcast_to(np.asarray(lo, np.int64), n)+0, np.broadcast_to(np.asarray(hi, np.int64), n)+0), [(z, z)]*3)
def inv(a):
    lo, hi = a.v; assert lo.size == 0 or lo.min() >= ONE//32
    N = 1 << (2*SH); v = (N // hi, -((-N) // lo)); m = ineg(imul(v, v)); return V(v, [imul(m, g) for g in a.d])
def lines(p, q, c0):
    """miss lines M(s)>=j-ks of the column factor; p,q upper ends of the packing ratios of column/row factor. Rounded down."""
    L = [(1, Q(1)), (2, 2-p), (3, 3-(c0+(3-2*q)*p)/(2-q)), (4, 4-(Q(8, 3)*p+(7*c0-4*p)/(3*(2-q))))]; out = []
    for k, j in L:
        j = Q(fl(j), ONE)
        if not out or j > out[-1][1]: out.append((k, j))
    return out
def Mq(L, s): return max([Q(0)]+[j-k*s for k, j in L])
def phi(L, J):
    """lines (slope,intercept); their minimum is concave, vanishes at 0 and is >= J-M(s)."""
    if J <= 1: return [(Q(1), Q(0))]
    out = [(Q(k), J-j) for k, j in L if j <= J]
    if any(j > J for k, j in L):
        ss = [(b[1]-a[1])/(b[0]-a[0]) for i, a in enumerate(L) for b in L[i+1:]]+[j/k for k, j in L]+[Q(1)]
        kap = max(Q(0), max((J-Mq(L, s))/s for s in ss if s > 0)); out.append((Q(ce(kap), ONE), Q(0)))
    assert any(b == 0 for k, b in out); return out
def F_terms(X, p, L, W, be, r, opt=None):
    """Enclose F=sum_j w_j[(J'-th K)(1-e^{-ls})/s+(1-b)e^{-ls}+[c_j]_+e^{-lY_j}]-be+r b on boxes X=(K0,K1,s0,s1,b0,b1).
    opt: per-term option indices (any choice is valid); chosen here by evaluation at the midpoint when absent."""
    n = X.shape[1]; OVF[0] = np.zeros(n, bool); o = np.full(n, ONE); z = np.zeros(n, np.int64); u = lambda i: [(o, o) if j == i else (z, z) for j in range(3)]
    K = V((X[0], X[1]), u(0)); s = V((X[2], X[3]), u(1)); b = V((X[4], X[5]), u(2)); one = const(ONE, ONE, n); nb = one-b; pf = ce(p)
    Km, sm, bm = (X[0]+X[1])//2, (X[2]+X[3])//2, (X[4]+X[5])//2; bs = b*s; hbs = const(ONE//2, ONE//2, n)*bs
    LL = [(k, fl(j)) for k, j in L]+[(0, 0)]; new = []
    big = X[2] >= SMIN
    sb = np.where(big, X[2], SMIN); si = inv(V((sb, np.maximum(X[3], sb)), u(1)))
    # open mass: two clipped miss counts
    if opt is None:
        hb = (bm*sm) >> (SH+1); bases = ((sm+Km, Km), (sm, z)); ys = []
        for st, ad in bases:
            e = np.array([j-k*st-pf+ad+hb for k, j in LL]+[z]); ys.append(e.argmax(0))
    else: ys = opt[0]
    Yo = s
    for i, w_ in enumerate(ys):
        kk = np.array([k for k, j in LL]+[0])[w_]; jj = np.array([j-pf for k, j in LL]+[0])[w_]; on = (w_ < len(LL)).astype(np.int64)
        P = V((jj, jj), [(z, z)]*3)-V((kk*s.v[0], kk*s.v[1]), [(kk*a, kk*c) for a, c in s.d])+V((on*hbs.v[0], on*hbs.v[1]), [(on*a, on*c) for a, c in hbs.d])
        if i == 0: g = on-kk; P = P+V((np.minimum(g*K.v[0], g*K.v[1]), np.maximum(g*K.v[0], g*K.v[1])), [(g*ONE, g*ONE), (z, z), (z, z)])
        Yo = Yo+P
    # the clipped sum is >= s; affine minorants may dip below 0 only where they are not the maximum, so exp(-lY) uses max(Y,0)
    tot = const(-fl(be), -fl(be), n)+const(fl(r), ce(r), n)*b; new_c = []
    for i, (J, l, th, w) in enumerate(W):
        Jp = J-(1-th)*p; Jl, Jh = fl(Jp), ce(Jp); lf = fl(l); assert Q(lf, ONE) == l and Q(fl(w), ONE) == w and th in (0, 1)
        wV = const(fl(w), fl(w), n); lV = const(lf, lf, n)
        t = imul((lV.v), s.v); E0 = iexp(t); E = V(E0, [(z, z), ineg(imul(lV.v, E0)), (z, z)])
        a0 = imul(lV.v, imono(C1, t)); a1 = ineg(imul(imul(lV.v, lV.v), imono(C2, t))); A = V(a0, [(z, z), a1, (z, z)])
        JK = const(Jl, Jh, n)-K if th else const(Jl, Jh, n)
        T = JK*A+nb*E
        PL = phi(L, J); g_ = nb*s; HK = g_+K if th else g_          # H = th K + (1-b)s
        cands = []; vals = []; oks = []
        for k, bk in PL:
            kf = ce(k); bf = ce(bk)
            keep = OVF[0]; OVF[0] = np.zeros(n, bool)
            m = const(fl(Jp-bk), ce(Jp-bk), n)-const(kf, kf, n)*s
            c = const(kf, kf, n)
            if not th: m = m+hbs; c = c-const(ONE//2, ONE//2, n)*b
            Qd = m+g_; mlow = fl(Jp-bk)-(-((-kf*X[3]) >> SH))
            if not th: mlow = mlow+((X[4]*X[2]) >> (SH+1))
            ok = (mlow >= 0) & (Qd.v[0] >= SMIN)
            if bk > 0: ok &= big; c = c+const(bf, bf, n)*si
            sq = np.maximum(Qd.v[0], SMIN); Qs = V((sq, np.maximum(Qd.v[1], sq)), Qd.d)
            c = c-(nb*HK)*inv(Qs); ok = ok & ~OVF[0] & (np.max([np.abs(v) for g in [c.v]+c.d for v in g], axis=0) <= LIM); OVF[0] = keep; cands.append(c); oks.append(ok); vals.append(np.where(ok, c.v[0]+c.v[1], 1 << 60))
        for k, bk in PL:                                             # eta=0 is always allowed; used only if nothing better is admissible
            if bk == 0:
                c = const(fl(k), ce(k), n)
                if not th: c = c-const(ONE//2, ONE//2, n)*b
                cands.append(c); oks.append(np.ones(n, bool)); vals.append(c.v[0]+c.v[1])
        c = JK*si-nb; cands.append(c); oks.append(big); vals.append(np.where(big, c.v[0]+c.v[1], 1 << 60))
        ch = np.array(vals).argmin(0) if opt is None else opt[1][i]
        okc = np.choose(ch, oks); new_c.append(ch)
        pick = lambda f: np.choose(ch, [f(c) for c in cands])
        lo, hi = pick(lambda c: c.v[0]), pick(lambda c: c.v[1]); dl = [(pick(lambda c: c.d[j][0]), pick(lambda c: c.d[j][1])) for j in range(3)]
        neg = hi <= 0; pos = lo >= 0
        cp = V((np.maximum(lo, 0), np.maximum(hi, 0)), [(np.where(neg, 0, np.where(pos, a, np.minimum(a, 0))), np.where(neg, 0, np.where(pos, b_, np.maximum(b_, 0)))) for a, b_ in dl])
        bad = ~okc; cp.v = (np.where(bad, 0, cp.v[0]), np.where(bad, 2*ONE, cp.v[1]))       # no admissible option: force subdivision
        yt = (np.maximum(Yo.v[0], 0), np.maximum(Yo.v[1], 0)); e0 = iexp(imul(lV.v, yt)); le = ineg(imul(lV.v, e0))
        EY = V(e0, [imul(le, (np.minimum(a, 0)*(Yo.v[0] < 0)+a*(Yo.v[0] >= 0), np.maximum(a2, 0)*(Yo.v[0] < 0)+a2*(Yo.v[0] >= 0))) for a, a2 in Yo.d])
        tot = tot+wV*(T+cp*EY); new.append(bad)
    return tot, (ys, new_c), np.any(new, axis=0) | OVF[0]
def row_check(p, L, W, al, be, r, cap=300000, chunk=60000):
    """prove sum_j w_j cost_j <= al K + be D - r B for all 0<=K<=p, D>=0, 0<=B<=min(D,2p).  Returns (ok, boxes, bad points)."""
    assert al >= sum(w*th for J, l, th, w in W) and be >= r+sum(w*(1+(J-(1-th)*p)*l) for J, l, th, w in W) and min(al, be, r) >= 0
    if not W: return True, 0, None            # zero cost, and be D - r B >= 0 since be >= r, B <= D
    # tail D>=S: cost_j<=max(J',th K+D-B); difference is convex, and nonincreasing along D, so four vertices suffice
    S = Q(1)
    def tail(S): return S >= 2*p and all(sum(w*max(J-(1-th)*p, th*K+S-B) for J, l, th, w in W) <= al*K+be*S-r*B for K in (Q(0), p) for B in (Q(0), 2*p))
    while not tail(S): S += Q(1, 16); assert S < 12
    lm = max(l for J, l, th, w in W)
    if lm*S > 2: return False, 0, None
    pf = ce(p); Sf = ce(S); e = lambda a, m: [(a*i)//m for i in range(m+1)]
    Ks, ss, bs = e(pf, 2), e(Sf, 12), e(ONE, 4)
    X = np.array([(K0, K1, s0, s1, b0, b1) for K0, K1 in zip(Ks, Ks[1:]) for s0, s1 in zip(ss, ss[1:]) for b0, b1 in zip(bs, bs[1:])], np.int64).T
    n = 0
    while X.shape[1]:
        X = X[:, ((X[2]*X[4]) >> SH) <= 2*pf]
        if n > cap: return False, n, None
        Z, X = X[:, :chunk], X[:, chunk:]
        if Z.shape[1] == 0: continue
        n += Z.shape[1]; T, opt, bad = F_terms(Z, p, L, W, be, r); P = np.empty_like(Z); err = np.zeros(Z.shape[1], np.int64); score = []
        for i in range(3):
            lo, hi = T.d[i]; a, b = Z[2*i], Z[2*i+1]; mid = (a+b)//2; h = b-mid
            v = np.where(lo >= 0, b, np.where(hi <= 0, a, mid)); P[2*i] = P[2*i+1] = v; ind = (lo < 0) & (hi > 0)
            g = np.maximum(-lo, hi); ei = -((-(np.where(ind, g, 0)*h)) >> SH); err = err+ei; score.append(ei+(((np.minimum(hi-lo, LIM))*h) >> (SH+3))+np.where(bad, h, 0))
        PT, _, badp = F_terms(P, p, L, W, be, r, opt); ok = ~bad & ~badp & (PT.v[1]+err <= 0)
        if not ok.all():
            C = Z[:, ~ok]; mx = np.array(score)[:, ~ok]; w = np.array([C[1]-C[0], C[3]-C[2], C[5]-C[4]]); mx = np.where(w <= 1, -1, mx); ax = mx.argmax(0)
            if w.max(0).min() < ONE >> 11:
                j = (w.max(0) < ONE >> 11); return False, n, [(C[2*i][j]+C[2*i+1][j])/2/ONE for i in range(3)]
            TT = PT.v[0][~ok] > 0
            if TT.any() and n > 2000:
                q = P[:, ~ok][:, TT][:, :200]; T2, _, bd = F_terms(q, p, L, W, be, r); viol = (T2.v[0] > 0) & ~bd
                if viol.any(): return False, n, [q[2*i][viol]/ONE for i in range(3)]
            A = C.copy(); B = C.copy(); ix = np.arange(C.shape[1]); md = (C[2*ax, ix]+C[2*ax+1, ix])//2; A[2*ax+1, ix] = md; B[2*ax, ix] = md; X = np.concatenate([A, B, X], axis=1)
    return True, n, None
# ---------- cells pp pb pw bp bb bw wp wb ww E E' A A' ----------
TR = [0, 3, 6, 1, 4, 7, 2, 5, 8, 10, 9, 12, 11]; h_ = Q(1, 2)
CUTS = {'c1': ([1, 1, 1, 1, h_, h_, 1, h_, 0, -1, -1, -1, -1], lambda x, y: x+y-x*y),
        'c5': ([1, 1, 1, 1, 0, h_, 1, h_, 0, -1, -1, -1, -1], lambda x, y: x+y-2*x*y),
        'c2': ([3, 2, 2, 2, 1, h_, 2, h_, 0, 0, 0, 0, 0], lambda x, y: 2*(x+y)-3*x*y),
        'c3': ([0, 0, 0, 0, 0, 1, 0, 1, 2, 0, 0, 0, 0], lambda x, y: (1-x)*(1-y)),
        'c4': ([1, 1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0], lambda x, y: 2*x*y)}
for s_ in (0, 1):
    for nm, v_, f_ in (('E', [1, 0, 0, 1, 0, 0, 1, h_, 0, -1, 0, -1, 0], lambda a, b: b*(1-a)), ('Z', [0]*7+[-1, 0, 4, 0, 0, 0], lambda a, b: -2*a*b), ('A', [0]*6+[1, 0, 0, 0, 0, -1, 0], lambda a, b: Q(0))):
        CUTS[nm+str(s_)] = ([v_[t] for t in TR] if s_ else v_, (lambda x, y, f=f_: f(y, x)) if s_ else f_)
def lin_check(box, c0, C):
    """cells: sum of multipliers*cuts <= (1^9,0^4) coefficientwise, constants >= c0 at the corners (bilinear in x,y)."""
    x0, x1, y0, y1 = box; cell = [Q(0)]*13; cons = {(x, y): Q(0) for x in (x0, x1) for y in (y0, y1)}
    for nm, mu in C['mu'].items():
        assert mu >= 0; v, f = CUTS[nm]; cell = [a+mu*b for a, b in zip(cell, v)]
        for k in cons: cons[k] += mu*f(*k)
    for s in (0, 1):
        p = (y1, x1)[s]; W = C['w'][s]; al, be, r = C['abr'][s]; assert all(w >= 0 and l > 0 for J, l, th, w in W)
        Jw = sum(w*(J-(1-th)*p) for J, l, th, w in W); S = sum(w*(1+(J-(1-th)*p)*l) for J, l, th, w in W); tw = sum(w*th for J, l, th, w in W)
        v = [0, 0, 0, tw, S, S, al, be-r, be, 4*r, 0, be-al, 0]; cell = [a+(v[TR[i]] if s else v[i]) for i, a in enumerate(cell)]
        for (x, y) in cons: cons[x, y] += Jw*(1-(x if s == 0 else y))
    return all(a <= t for a, t in zip(cell, [1]*9+[0]*4)) and min(cons.values()) >= c0
def box_check(box, c0, C):
    if not lin_check(box, c0, C): return False, 0, None, 0
    n = 0
    for s in (0, 1):
        p, q = (box[3], box[1]) if s == 0 else (box[1], box[3]); L = lines(p, q, c0)
        if not all(1 <= J <= L[-1][1] and J-(1-th)*p > 0 for J, l, th, w in C['w'][s]): return False, n, None, s
        ok, m, bad = row_check(p, L, C['w'][s], *C['abr'][s]); n += m
        if not ok: return False, n, bad, s
    return True, n, None, 0
def dec(C): return dict(mu={k: Q(v) for k, v in C['mu'].items()}, w=[[tuple(map(Q, t)) for t in W] for W in C['w']], abr=[tuple(map(Q, t)) for t in C['abr']])
def need(b, c0): return (1-b[0])*(1-b[2]) > 2*(1-c0) and b[3] > b[0]      # otherwise strip bound, or the transposed box
def _job(a): return box_check(tuple(map(Q, a[0])), a[2], dec(a[1]))[:2]
def cover_check(boxes, c0):
    S = set(boxes)
    def rec(b, d):
        if b in S or not need(b, c0): return True
        if d > 16: return False
        x0, x1, y0, y1 = b; xm, ym = (x0+x1)/2, (y0+y1)/2; return all([rec((a, b_, c, e), d+1) for a, b_ in ((x0, xm), (xm, x1)) for c, e in ((y0, ym), (ym, y1))])
    return rec((Q(0), Q(1), Q(0), Q(1)), 0)
if __name__ == '__main__':
    from multiprocessing import Pool; import time
    D = json.load(open(sys.argv[1])); c0 = Q(D['c0']); np_ = int(sys.argv[2]) if len(sys.argv) > 2 else 1; k, m = map(int, (sys.argv[3] if len(sys.argv) > 3 else '0/1').split('/'))
    t = time.time(); B = [tuple(map(Q, b)) for b, _ in D['boxes']]; cov = cover_check(B, c0)
    with Pool(np_) as P: R = P.map(_job, [(b, C, c0) for b, C in D['boxes'][k::m]], chunksize=2)
    good = cov and all(ok for ok, _ in R)
    print('RESULT', 'ACCEPT' if good else 'REJECT', 'c0 =', c0, 'part', f'{k}/{m}', 'cover', cov, 'xy-boxes', len(R), 'failed', sum(not ok for ok, _ in R), 'row boxes', sum(n for _, n in R), '%.0fs' % (time.time()-t)); sys.exit(not good)
