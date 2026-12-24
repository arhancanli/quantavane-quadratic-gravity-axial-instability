"""Exact checks (sympy, rational functions) of formulas for axial waves. No floating point. d/dr_* acts on symbols as a derivation.
Units m = 1, time dependence e^{-iwt}, J = l(l+1), n = J - 2. Each control is a changed formula that has to be rejected."""
import sys, random
import sympy as sp
random.seed(7); I = sp.I; fails = 0
def ok(name, val):
    global fails; fails += 0 if val else 1; print(('OK      ' if val else 'NOT OK  ') + name, flush=True)
z = lambda e: sp.cancel(sp.together(sp.expand(e))) == 0
def der(rules): return lambda e: sum((sp.diff(e, s)*v for s, v in rules.items()), sp.Integer(0))

# ---- 1. the current for two solutions of (4) with frequencies w1, w2, any functions X, E, K = r^2 + 2J + 2 - 4q/3
n, w1, w2, X, E, E1, K = sp.symbols('n w1 w2 X E E1 K'); S = sp.symbols('f1 f1p o1 o1p t1 t1p f2 f2p o2 o2p t2 t2p')
def rhs(v, w):
    f, fp, o, op, t, tp = v
    return [fp, -w*w*f + X*(K*f - n*o), op, -w*w*o + X*E*f + E1/E*(op + I*w*t), tp, -w*w*t + X*E*t + E1/E*(tp + I*w*o)]
A, B = S[:6], S[6:]
W = B[0]*A[1] - A[0]*B[1] - n/E*(B[2]*A[3] - A[2]*B[3]) + n/E*(B[4]*A[5] - A[4]*B[5])
dW = der({**dict(zip(A + B, rhs(A, w1) + rhs(B, w2))), E: E1})(W)
claim = -(w1 + w2)*((w1 - w2)*(A[0]*B[0] + n/E*(A[4]*B[4] - A[2]*B[2])) + I*n*E1/E**2*(A[4]*B[2] - A[2]*B[4]))
ok('current: derivative of W(1,2) for two frequencies', z(dW - claim))
ok('control: the same with the sign of the theta part changed is rejected', not z(dW - claim.subs(A[4], -A[4])))

# ---- 2. Green's formula for arbitrary one-forms A = a dt + b dr_* of frequencies -w (index k) and w (index u), any X, q, r
w = sp.symbols('w'); N = 6
ja, jb, ka, kb, jX, jq, jr = [sp.symbols('%s0:%d' % (s, N)) for s in ('a', 'b', 'k', 'l', 'x', 'q', 'r')]
D = der({s[i]: s[i+1] for s in (ja, jb, ka, kb, jX, jq, jr) for i in range(N - 1)})
def fields(a, b, w, X, r, q, D):
    c2 = r**2 + 2*n + 6 - 4*q/3; F = -(D(a) + I*w*b)/X; th = (I*w*a + D(b))/X
    return F, (c2*F - (D(D(F)) + w**2*F)/X)/n, th                                # calF, Omega, theta
def eom(a, b, w, X, r, q, D):                                                     # upper components t and r_* of the field equation
    F, Om, th = fields(a, b, w, X, r, q, D); En = r**2 + n + 2 - q/3
    return n*(D(Om) + I*w*th + En*a)/X, n*(I*w*Om + D(th) - En*b)/X
def WW(k, u, wu, X, r, q, D):                                                     # k has frequency -wu
    Fk, Ok, tk = fields(*k, -wu, X, r, q, D); Fu, Ou, tu = fields(*u, wu, X, r, q, D)
    return Fu*D(Fk) - Fk*D(Fu) - n*(tk*u[1] - tu*k[1] + Ok*u[0] - Ou*k[0])
arg = (jX[0], jr[0], jq[0], D); k, u = (ka[0], kb[0]), (ja[0], jb[0])
Ek, Eu = eom(*k, -w, *arg), eom(*u, w, *arg)
res = D(WW(k, u, w, *arg)) + jX[0]*(u[0]*Ek[0] + u[1]*Ek[1] - k[0]*Eu[0] - k[1]*Eu[1])
val = {s: sp.Rational(random.randint(1, 30), random.randint(1, 30)) for t in (ja, jb, ka, kb, jX, jq, jr) for s in t}
ok("Green's formula, general one-forms and background (four random rational points)", all(sp.expand(sp.nsimplify(res.subs({**{s: v*random.randint(1, 9) for s, v in val.items()}, w: sp.Rational(3, 7), n: 10}))) == 0 for _ in range(4)))

# ---- 3. the Schwarzschild end, f = 1 - 2M/r, any real M
M, r = sp.symbols('M r'); J = n + 2; f = 1 - 2*M/r; Xs = f/r**2; qs = 12*M/r
F0, F1, G0, G1, Q0, Q1, Z0, Z1 = sp.symbols('F0 F1 G0 G1 Q0 Q1 Z0 Z1'); V0 = f*(J/r**2 - 6*M/r**3)
D = der({r: f, F0: F1, F1: (V0 - w**2)*F0, G0: G1, G1: (V0 - w**2)*G0, Q0: Q1, Z0: Z1,
         Q1: -w**2*Q0 + f*((1 + (J + 4)/r**2 - 16*M/r**3)*Q0 - 2*n/r**2*(1 - 3*M/r)*Z0),
         Z1: -w**2*Z0 + f*((1 + n/r**2 + 2*M/r**3)*Z0 - 2/r**2*Q0)})
kf = lambda p, w: (-D(r*p)/r**2, I*w*r*p/r**2)
P = (n*f*Z0/r - D(r**2*Q0)/r**2)/(I*w); um = (P/r**2 + I*w*Z0/r, Q0/r**2 - D(Z0/r)); arg = (Xs, r, qs, D)
ok('massless part k[phi] solves the field equations', all(z(e) for e in eom(*kf(F0, w), w, *arg)))
ok('massive part (Q, Z) solves the field equations', all(z(e) for e in eom(*um, w, *arg)))
bad = (P/r**2 + I*w*Z0/r, Q0/r**2 + D(Z0/r)); ok('control: a changed sign in the massive part is rejected', not all(z(e) for e in eom(*bad, w, *arg)))
Fk, Ok_, tk = fields(*kf(F0, w), w, *arg); Fm, Om, tm = fields(*um, w, *arg)
ok('calF of k[phi] is n phi/r', z(Fk - n*F0/r))
rd = lambda F, b, th, a: (I*w*F - n*b, -(th/r + 2*b), -D(r**2*F)/r**2 - n*a)
ok('Q, Z, P are read off from the fields', all(z(x - y) for x, y in zip(rd(Fm, um[1], tm, um[0]), (Q0, Z0, P))))
ok('they vanish on k[phi]', all(z(x) for x in rd(Fk, kf(F0, w)[1], tk, kf(F0, w)[0])))
ok('equation for P', z(D(D(P)) + w**2*P - f*(1 + J/r**2)*P - 2*M/r**2*(D(P) - 2*f/r*P + I*w*Q0)))
ok('calF of the massive part without a division by w', z(Fm + (D(P) - 2*f*P/r + I*w*Q0)/f))
ok('W(k, massive) = 0 for all data', z(WW(kf(F0, -w), um, w, *arg)))
ok('W(k1, k2) = -n (phi2 phi1_* - phi1 phi2_*)', z(WW(kf(F0, -w), kf(G0, w), w, *arg) + n*(G0*F1 - F0*G1)))
ok('fields of the massive part: i w calF and theta', z(I*w*Fm - (1 + n/r**2)*Q0 + n*D(Z0/r)) and z(tm + r*Z0 + 2*Q0/r - 2*r*D(Z0/r)))
lim = sp.limit(sp.cancel((I*w*Om).subs({Q1: 0, Z1: 0, w: 1})), r, sp.oo); ok('i w Omega -> Q + 2 Z for w = 1 at infinity (data Q_* = Z_* = 0)', z(lim - Q0 - 2*Z0))

# ---- 4. source of a massless field on every static background with R = 0, that is (X r')' = q r/6 (prime = d/dz)
R0, R1, X0, X1, q0, p0, s0, s1 = sp.symbols('R0 R1 X0 X1 q0 p0 s0 s1')
R2 = (q0*R0/6 - X1*R1)/X0
D = der({R0: X0*R1, R1: X0*R2, X0: X0*X1, X1: X0*(2 - q0), q0: X0*p0, p0: X0*6*(R0*R2 - 2*R1**2), s0: s1, s1: n*X0*s0 - w**2*s0 + 2*X0*R1/R0*s1})
Et, Es = eom(-s1/R0**2, I*w*s0/R0**2, w, X0, R0, q0, D)
fr = X0*R1**2/R0**2; xi = (R1/R0**2)*R0*(2*R0*R1*X0 + R0**2*X1)/R0**2; QQ = q0 - 6*xi; BB = 1 - fr - xi
Rt, Rr, Sth = (QQ/3 - BB)/R0**2, -BB/R0**2, (BB - QQ/6)/R0**2
St = n/X0*((Rt - Rr + 4*Sth)*s1 + 6*s0*D(Sth)); Ss = -n/X0*(Rr - Rt + 4*Sth)*(-I*w)*s0
ok('source of a massless field, both components', z(Et - St) and z(Es - Ss))
ok('control: 5 S instead of 4 S is rejected', not z(Et - St - n/X0*Sth*s1))
ok('trace: R^t_t + R^r_r + 2 S = 0', z(Rt + Rr + 2*Sth))

# ---- 5. l = 1 and the comparison function r^(-2)
c = R0**2 + 6 - 4*q0/3
ok('Box r^(-2) = (6f - q/3) r^(-2)', z(D(D(R0**-2))/X0 - (6*fr - q0/3)*R0**-2))
ok('c - (6f - q/3) = r^2 (1 + 6 S)', z(c - (6*fr - q0/3) - R0**2*(1 + 6*Sth)))

# ---- 6. large l
l, x = sp.symbols('l x', positive=True); sn = sp.symbols('sn'); nl = (l - 1)*(l + 2)
NN = lambda v: (sp.expand((l*(l + 1) + 4)*v[0] - 2*sn*v[1]), sp.expand(-2*sn*v[0] + nl*v[1])); fix = lambda e: z(sp.expand(e).subs(sn**2, nl))
ok('eigenvectors (l-1, sqrt n), (-(l+2), sqrt n) with L(L+1), L = l-1, l+1', all(fix(a - lam*b) for v, lam in (((l - 1, sn), l*(l - 1)), ((-(l + 2), sn), (l + 1)*(l + 2))) for a, b in zip(NN(v), v)))
ok('N_0 = diag(l, l+2)/r solves N_0\' + N_0^2 = diag(L(L+1))/r^2', z(sp.diff(l/r, r) + (l/r)**2 - l*(l - 1)/r**2) and z(sp.diff((l + 2)/r, r) + ((l + 2)/r)**2 - (l + 1)*(l + 2)/r**2))
Jl = l*(l + 1); h = sp.symbols('h', positive=True); g = lambda r: 1 - 2*M/r
p1 = (g(r)*(Jl/r**2 - 6*M/r**3) - 1)/g(r)**2 + sp.diff(g(r), r, 2)/(2*g(r)) - sp.diff(g(r), r)**2/(4*g(r)**2)
p2 = Jl/(r + M)**2 - 1; dl = sp.cancel(sp.together((p1 - p2 - 4*M/r*(Jl/r**2 - 1)).subs({r: x/h, l: 1/h})))
ok('p_1 - p_2 = (4M/r)(J/r^2 - 1) + O(l^-2) for r = x l', sp.cancel(dl/h**2).subs(h, 0).is_finite is not False and sp.cancel(dl/h).subs(h, 0) == 0)
bad = sp.cancel(sp.together((p1 - Jl/r**2 + 1 - 4*M/r*(Jl/r**2 - 1)).subs({r: x/h, l: 1/h}))); ok('control: without the shift by M the difference is of order 1/l', sp.cancel(bad/h).subs(h, 0) != 0)

# ---- 7. Integral_0^oo rho^l e^(-rho) rho j_l(rho) d rho = l!/2, exactly: rho^(l+1) j_l = Re, Im of polynomials times e^(i rho)
def integral(l, s=0):
    tot = 0                       # rho j_l(rho) = Re[ (-i)^(l+1) e^(i rho) Sum_k (i^k/(k! (2 rho)^k)) (l+k)!/(l-k)! ]
    for k in range(l + 1):
        co = sp.expand((-I)**(l + 1)*I**k*sp.factorial(l + k)/(sp.factorial(k)*sp.factorial(l - k)*2**k)); m = l + s - k
        tot += co*sp.factorial(m)*sp.expand(((1 + I)/2)**(m + 1), complex=True)    # Integral rho^m e^(-(1-i) rho) = m!/(1-i)^(m+1)
    return sp.re(sp.expand(tot))
ok('the integral is l!/2 for l = 0, ..., 14', all(integral(l) == sp.factorial(l)/2 for l in range(15)))
ok('control: with rho^(l+1) instead of rho^l it is not l!/2', integral(3, 1) != 3)
print('RESULT ALL CHECKS PASSED' if not fails else 'RESULT CHECKS FAILED'); sys.exit(1 if fails else 0)
