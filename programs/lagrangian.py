"""Exact check of the second-order Lagrangian (2) from the four-dimensional metric (sympy polynomials, no floating point).

Metric:  r(z)^2 [ -X dt^2 + dz^2/X + dy^2/(1-y^2) + (1-y^2)(dphi + eps V(y)(A_t dt + A_z dz))^2 ],   y = cos(theta),
X = X(z), r = r(z), A_t(t,z), A_z(t,z) arbitrary functions, V = P_l'(y) (the axial harmonic with m = 0) for l = 1, 2, 3.
The program computes the curvature tensor in coordinates up to eps^2, takes the second-order part of 2 sqrt(-g) R - sqrt(-g) C^2,
integrates over y, and compares its Euler-Lagrange equations for A_t and A_z with those of
      L = -Z^2 - n theta^2 - (1/2) c F^2 - n e A^2,     c = r^2 + 6 - 4q/3,  e = r^2 + 2 - q/3,  q = 2 - X''.
Used without a check: sqrt(-g) C^2 does not change if the metric is multiplied by a function, and sqrt(-g) R = r^2 R~ + 6 |dr|^2 + a divergence.
It also compares the Euler-Lagrange equations of L with the field equations that the text derives from L.
Controls: with c + 1 or e + 1 instead of c, e the equations differ (for l = 1 the term with e has the factor n = 0)."""
import sys
from sympy import QQ
from sympy.polys.rings import ring
MAX = 5
names = ['y', 'iv', 'iX'] + ['X%d' % k for k in range(8)] + ['r%d' % k for k in range(8)]
jets = [(c, i, j) for c in 'tz' for i in range(MAX) for j in range(MAX) if i + j < MAX]
names += ['A%s_%d%d' % s for s in jets]
Rg, *gens = ring(names, QQ)
G = dict(zip(names, gens)); IDX = {s: k for k, s in enumerate(names)}
y, iv, iX = G['y'], G['iv'], G['iX']; X = [G['X%d' % k] for k in range(8)]; r = [G['r%d' % k] for k in range(8)]
A = lambda c, i, j: G['A%s_%d%d' % (c, i, j)]
zero, one = Rg.zero, Rg.one

def d(p, a):
    """total derivative with respect to coordinate a = 0 (t), 1 (z), 2 (y), 3 (phi)"""
    out = zero
    if a == 3 or not p: return out
    used = [k for k in range(len(names)) if any(m[k] for m in p.keys())]
    for k in used:
        s = names[k]
        if s == 'y': im = one if a == 2 else zero
        elif s == 'iv': im = 2*y*iv**2 if a == 2 else zero
        elif s == 'iX': im = -iX**2*X[1] if a == 1 else zero
        elif s[0] in 'Xr': im = G[s[0] + str(int(s[1:]) + 1)] if a == 1 else zero
        else:
            c, i, j = s[1], int(s[3]), int(s[4]); im = A(c, i + 1, j) if a == 0 else A(c, i, j + 1) if a == 1 else zero
        if im: out += p.diff(gens[k])*im
    return out

def red(p):
    """normal form with X*iX = 1 and (1-y^2)*iv = 1"""
    kX, kI, kv, ky = IDX['X0'], IDX['iX'], IDX['iv'], IDX['y']
    while True:
        out = {}; again = False
        for m, co in p.items():
            m = list(m); t = min(m[kX], m[kI]); m[kX] -= t; m[kI] -= t
            if m[kv] and m[ky] >= 2:          # y^2 iv = iv - 1
                again = True; m1 = m[:]; m1[ky] -= 2; m2 = m1[:]; m2[kv] -= 1
                for mm, cc in ((m1, co), (m2, -co)): out[tuple(mm)] = out.get(tuple(mm), 0) + cc
            else: out[tuple(m)] = out.get(tuple(m), 0) + co
        p = Rg.from_dict({m: c for m, c in out.items() if c})
        if not again: return p

# truncated series in eps: triples
T0 = (zero, zero, zero)
add = lambda *s: tuple(sum((x[k] for x in s), zero) for k in range(3))
neg = lambda a: tuple(-x for x in a)
def mul(a, b): return (a[0]*b[0], a[0]*b[1] + a[1]*b[0], a[0]*b[2] + a[1]*b[1] + a[2]*b[0])
D = lambda a, k: tuple(d(x, k) for x in a)
RD = lambda a: tuple(red(x) for x in a)
half = QQ(1, 2)

def second_order(V):
    """second-order parts of the scalar curvature and of C^2 of the metric with r = 1 (its volume density is 1)"""
    w = 1 - y**2; At, Az = A('t', 0, 0), A('z', 0, 0)
    g = [[T0]*4 for _ in range(4)]
    a = [(zero, V*At, zero), (zero, V*Az, zero), T0, (one, zero, zero)]          # dphi + eps V A
    for i in range(4):
        for j in range(4): g[i][j] = mul((w, zero, zero), mul(a[i], a[j]))
    for i, v in ((0, -X[0]), (1, iX), (2, iv)): g[i][i] = add(g[i][i], (v, zero, zero))
    g = [[RD(x) for x in row] for row in g]
    # frame E_i (columns) with  g(E_i, E_j) = diag(-X, 1/X, 1/(1-y^2), 1-y^2)
    Fr = [[(one if i == j else zero, zero, zero) for j in range(4)] for i in range(4)]
    Fr[0][3] = (zero, -V*At, zero); Fr[1][3] = (zero, -V*Az, zero)
    inv = [-iX, X[0], w, iv]
    dg = [[[RD(D(g[i][j], k)) for k in range(4)] for j in range(4)] for i in range(4)]
    G1 = [[[tuple(half*x for x in add(dg[e][b][c], dg[e][c][b], neg(dg[b][c][e]))) for c in range(4)] for b in range(4)] for e in range(4)]
    GF = [[[RD(add(*[mul(Fr[i][e], G1[e][b][c]) for e in range(4) if any(Fr[i][e])])) for c in range(4)] for b in range(4)] for i in range(4)]
    ddg = {}
    def dd(i, j, k, l):
        key = (min(i, j), max(i, j), min(k, l), max(k, l))
        if key not in ddg: ddg[key] = D(dg[i][j][key[2]], key[3])
        return ddg[key]
    def riem(p, q, s, t):
        out = add(dd(p, t, q, s), dd(q, s, p, t), neg(dd(p, s, q, t)), neg(dd(q, t, p, s))); out = tuple(half*x for x in out)
        for i in range(4):
            v = add(mul(GF[i][q][s], GF[i][p][t]), neg(mul(GF[i][q][t], GF[i][p][s]))); out = add(out, tuple(inv[i]*x for x in v))
        return RD(out)
    pairs = [(p, q) for p in range(4) for q in range(p + 1, 4)]
    Rc = {}
    for ia, (p, q) in enumerate(pairs):
        for (s, t) in pairs[ia:]: Rc[p, q, s, t] = Rc[s, t, p, q] = riem(p, q, s, t)
    def full(p, q, s, t):
        if p == q or s == t: return T0
        sg = 1
        if p > q: p, q, sg = q, p, -sg
        if s > t: s, t, sg = t, s, -sg
        x = Rc[p, q, s, t]; return x if sg == 1 else neg(x)
    def trans(f):                                    # one index after the other to the frame E_i
        for pos in range(4):
            h = {}
            for ix in idx4:
                i = ix[pos]; terms = [mul(Fr[i][e], f[ix[:pos] + (e,) + ix[pos+1:]]) for e in range(4) if any(Fr[i][e])]; h[ix] = RD(add(*terms))
            f = h
        return f
    idx4 = [(p, q, s, t) for p in range(4) for q in range(4) for s in range(4) for t in range(4)]
    F = trans({ix: full(*ix) for ix in idx4})
    Ric = [[RD(add(*[tuple(inv[i]*x for x in F[i, b, i, c]) for i in range(4)])) for c in range(4)] for b in range(4)]
    R = RD(add(*[tuple(inv[i]*x for x in Ric[i][i]) for i in range(4)]))
    K2 = zero; S2 = zero
    for (p, q) in pairs:
        for (s, t) in pairs: K2 += 4*red(inv[p]*inv[q]*inv[s]*inv[t]*mul(F[p, q, s, t], F[p, q, s, t])[2])
    for b in range(4):
        for c in range(4): S2 += red(inv[b]*inv[c]*mul(Ric[b][c], Ric[b][c])[2])
    return R[2], red(K2 - 2*S2 + QQ(1, 3)*mul(R, R)[2])

def int_y(p):
    p = red(p); ky, kv = IDX['y'], IDX['iv']; out = {}
    for m, co in p.items():
        if m[kv]: raise ValueError('the integrand is not a polynomial in y')
        if m[ky] % 2 == 0:
            mm = list(m); mm[ky] = 0; mm = tuple(mm); out[mm] = out.get(mm, 0) + co*QQ(2, m[ky] + 1)
    return Rg.from_dict({m: c for m, c in out.items() if c})

def EL(L, c):
    out = zero
    for i in range(3):
        for j in range(3 - i):
            q = L.diff(A(c, i, j))
            for _ in range(i): q = -d(q, 0)
            for _ in range(j): q = -d(q, 1)
            out += q
    return red(out)

def reduced(l, dc=0, de=0):
    n = l*(l + 1) - 2; at, az = A('t', 0, 0), A('z', 0, 0); q = 2 - X[2]
    Fzt = A('t', 0, 1) - A('z', 1, 0)                                            # F_zt = d_z A_t - d_t A_z ; F^{zt} = -F_zt
    c = r[0]**2 + 6 - QQ(4, 3)*q + dc; e = r[0]**2 + 2 - QQ(1, 3)*q + de
    # Z^a = D_b F^{ba} - n A^a : Z^t = d_z F^{zt} - n A^t, Z^z = d_t F^{tz} - n A^z
    Zt = -d(Fzt, 1) + n*iX*at; Zz = d(Fzt, 0) - n*X[0]*az
    th = -iX*A('t', 1, 0) + d(X[0]*az, 1)
    return -(-X[0]*Zt**2 + iX*Zz**2) - n*th**2 + c*Fzt**2 - n*e*(-iX*at**2 + X[0]*az**2)      # F^2 = -2 F_zt^2

def field(l):
    """twice the left side of the field equation of the text: eps^{ba} D_b(n Omega) + n D^a theta - n E A^a, for a = t, z (eps_{tz} = 1)"""
    n = l*(l + 1) - 2; at, az = A('t', 0, 0), A('z', 0, 0); q = 2 - X[2]
    F = A('z', 1, 0) - A('t', 0, 1); c = r[0]**2 + 6 - QQ(4, 3)*q; E = r[0]**2 + l*(l + 1) - QQ(1, 3)*q
    nOm = (c + 2*n)*F - (-iX*d(d(F, 0), 0) + d(X[0]*d(F, 1), 1)); th = -iX*A('t', 1, 0) + d(X[0]*az, 1)
    return [red(2*(d(nOm, 1) - n*iX*d(th, 0) + n*E*iX*at)), red(2*(-d(nOm, 0) + n*X[0]*d(th, 1) - n*E*X[0]*az))]

fails = 0
def ok(name, val):
    global fails; fails += 0 if val else 1; print(('OK      ' if val else 'NOT OK  ') + name, flush=True)
for l, V in ((1, one), (2, y), (3, 5*y**2 - 1)):
    norm = int_y((1 - y**2)*V**2).coeff(1); R2, C2 = second_order(V)
    L4 = int_y(2*r[0]**2*R2 - C2)*(1/norm)
    diff = lambda **kw: [EL(L4 - reduced(l, **kw), c) for c in 'tz']
    ok('l = %d: the equations of A_t and A_z agree' % l, diff() == [zero, zero])
    ok('l = %d: control, c + 1 is rejected' % l, diff(dc=1) != [zero, zero])
    if l > 1: ok('l = %d: control, e + 1 is rejected' % l, diff(de=1) != [zero, zero])
for l in (1, 2, 3, 7): ok('l = %d: Euler-Lagrange equations of L = 2 (field equations of the text)' % l, [EL(reduced(l), c) for c in 'tz'] == field(l))
print('RESULT ALL CHECKS PASSED' if not fails else 'RESULT CHECKS FAILED'); sys.exit(1 if fails else 0)
