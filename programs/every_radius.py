"""Exact checks (sympy, rational functions, rational numbers) of the formulas in the section "Every radius" of the paper. No floating point.
Units m = 1; ' = d/dz; k = r_h f'(r_h), mu = r_h^2, d = k - 1. Each control is a changed formula that has to be rejected.
What is not checked by a program: the inequalities between functions, the limits at the ends, and the arguments that use them."""
import sys
from fractions import Fraction as Fr
import sympy as sp
fails = 0
def ok(name, val):
    global fails; fails += 0 if val else 1; print(('OK      ' if val else 'NOT OK  ') + name, flush=True)
zero = lambda e: sp.cancel(sp.together(sp.expand(e))) == 0
R = sp.Rational

# ---- 1. degree one: curvature of the metric  -X dt^2 + dz^2/X + dy^2/(1-y^2) + (1-y^2)(dphi + al dt)^2,  X = X(z), al = al(t,z), y = cos(theta)
# (every one-form A on the (t,z) surface has this form after a change of coordinates phi -> phi + chi(t,z))
t, z, y, ph = co = sp.symbols('t z y phi'); X = sp.Function('X')(z); al = sp.Function('al')(t, z); w = 1 - y**2
g = sp.Matrix([[-X + w*al**2, 0, 0, w*al], [0, 1/X, 0, 0], [0, 0, 1/w, 0], [w*al, 0, 0, w]])
gi = sp.Matrix([[-1/X, 0, 0, al/X], [0, X, 0, 0], [0, 0, w, 0], [al/X, 0, 0, 1/w - al**2/X]])
ok('degree one: the inverse metric', all(zero(e) for e in (g*gi - sp.eye(4))))
G = [[[sp.expand(sum(gi[i, a]*(sp.diff(g[a, b], co[c]) + sp.diff(g[a, c], co[b]) - sp.diff(g[b, c], co[a])) for a in range(4))/2) for c in range(4)] for b in range(4)] for i in range(4)]
Ric = sp.Matrix(4, 4, lambda b, c: sp.cancel(sp.together(sum(sp.diff(G[i][b][c], co[i]) - sp.diff(G[i][b][i], co[c]) + sum(G[i][i][a]*G[a][b][c] - G[i][c][a]*G[a][b][i] for a in range(4)) for i in range(4)))))
mix = (gi*Ric).applyfunc(lambda e: sp.cancel(sp.together(e))); Rs = mix.trace(); R2 = sum(mix[i, j]*mix[j, i] for i in range(4) for j in range(4))
F = -sp.diff(al, z); q = 2 - sp.diff(X, z, 2); DF = -sp.diff(F, t)**2/X + X*sp.diff(F, z)**2
ok('degree one: scalar curvature = q + s^2 F^2/2', zero(Rs - q - w*F**2/2))
Rq = 2*((q - 2 + w*F**2)/2)**2 + 1 + (1 - w*F**2/2)**2
ok('degree one: square of the Ricci tensor', zero(R2 - Rq + w*DF/2))
ok('control: with the opposite sign of the last term it is rejected', not zero(R2 - Rq - w*DF/2))
e, f0, qq, dd, rr, w0 = sp.symbols('e f0 qq dd rr w0')                              # F -> e F; second-order part of 2 sqrt(-g) R - sqrt(-g) C^2
sc = qq + w0*e**2*f0**2/2; r2 = 2*((qq - 2 + w0*e**2*f0**2)/2)**2 + 1 + (1 - w0*e**2*f0**2/2)**2 - w0*e**2*dd/2
L2 = sp.expand(2*rr**2*sc - 2*(r2 - sc**2/3)).coeff(e, 2)
ok('degree one: the Lagrangian is s^2 [(DF)^2 + (r^2 + 6 - 4q/3) F^2]', zero(L2 - w0*(dd + (rr**2 + 6 - R(4, 3)*qq)*f0**2)))
ok('control: with 5 instead of 6 it is rejected', not zero(L2 - w0*(dd + (rr**2 + 5 - R(4, 3)*qq)*f0**2)))

# ---- 2. the equations for the mass. State (r, r', X, X', q, q') with the constraint (the field equation without second derivatives)
r, r1, X0, X1, q0, q1, mu, k = sp.symbols('r r1 X0 X1 q0 q1 mu k', positive=True)
r2_ = (q0*r/6 - X1*r1)/X0                                                           # (X r')' = q r/6
D = lambda e: sum(sp.diff(e, s)*v for s, v in ((r, r1), (r1, r2_), (X0, X1), (X1, 2 - q0), (q0, q1), (q1, 6*(r*r2_ - 2*r1**2))))
con = 6*(r**2 - X1*r*r1 - 3*X0*r1**2) + X1*q1 + q0**2/2 - 2*q0; sol = sp.solve(con, q1)[0]; red = lambda e: zero(e.subs(q1, sol))
h = r**2*X0; s = r1/r**2; f = h*s**2; xi = 2*f + s*r*X1; B = 1 - f - xi; Q = q0 - 6*xi; b = -B; sr = s*r
dot = lambda e: D(e)/sr; P = 6*r*r1 - q1; a1 = -q1/sr; Up = a1 - q0; T = P/sr; g0 = Q/f
ok('the constraint is preserved', zero(D(con)))
ok("s' = r Q/(6h)", red(D(s) - r*Q/(6*h))); ok("q'' = r^4 Q/h", red(6*(r*r2_ - 2*r1**2) - r**4*Q/h)); ok("P' = 18 r'^2", zero(D(P) - 18*r1**2))
ok('T = 6 r^2 + a_1', zero(T - 6*r**2 - a1))
ok('d[x(1-f)]/dx = -b - Q/3', red((1 - f) - dot(f) + b + Q/3))
ok('d[x xi]/dx = g0 xi/6 - 2b - 2Q/3', red(xi + dot(xi) - g0*xi/6 + 2*b + 2*Q/3))
ok('d Upsilon/dx = -g0 T/(6x)', red(dot(Up) + g0*T/6)); ok('d[x a_1]/dx = -g0 T/6', red(a1 + dot(a1) + g0*T/6)); ok('dq/dx = -a_1/x', zero(dot(q0) + a1))
ok('control: d[x xi]/dx with Q/3 instead of 2Q/3 is rejected', not red(xi + dot(xi) - g0*xi/6 + 2*b + Q/3))
p0 = 6*(mu*(k - 1) - 3*k**2 + 2*k); yy = (k - 1)*(2 - mu/k)
ok('values at the horizon: a_1 = 6(k + y), P = 6[mu + k(3k - 2)]', zero(-p0/k - 6*(k + yy)) and zero(6*mu*k - p0 - 6*(mu + k*(3*k - 2))))
ok('the condition of Theorem F(ii): (c_1 + 6y)^3 against (12 y/(2-k))^3', zero(27*54*mu*(k + yy)**2*(2 - k)**3 - 1728*yy**3 - 1458*(mu*(k + yy)**2*(2 - k)**3 - R(32, 27)*yy**3)))
y_, m_ = sp.symbols('y_ m_', positive=True)
ok('derivative of mu (k+y)^2 with respect to mu', zero(sp.diff(mu*(k + yy)**2, mu) - (k + yy)*(k + yy - 2*mu*(k - 1)/k)))

# ---- 3. moments, k > mu
Z, K = sp.symbols('Z K', positive=True); c0, c1, c2, c3 = sp.symbols('c0:4'); I = lambda e: sp.integrate(sp.expand(e), (z, 0, Z))
cub = c0 + c1*z + c2*z**2 + c3*z**3; cub = cub.subs(c3, sp.solve(cub.subs(z, Z), c3)[0]); c_2 = sp.diff(cub, z, 2)          # integrations by parts, tested on every cubic q with q(Z) = 0
ok('moment m_0', zero(I((Z - z)*c_2) + Z*c1 + c0)); ok('moment m_1', zero(I((Z - z)*z*c_2) - c0*Z + 2*I(cub))); ok('moment m_2', zero(I((Z - z)*z**2*c_2) - 2*Z*I(cub) + 6*I(z*cub)))
pol = (3 + 6*Z)*K**2 - (3 + 12*Z + 3*Z**2)*K + (1 + 2*Z)**2
ok('difference of the two sides', zero((3*K - 1 - 2*Z)**2 - 3*K*(1 - Z)*(2*K - Z - 1) - pol)); ok('discriminant = -3(1-Z)^3(1+3Z)', zero(sp.discriminant(pol, K) + 3*(1 - Z)**3*(1 + 3*Z)))
ok('remark after k > mu: 4 mu <= 3k + 1', zero((6*k + (6*k*Z - 2 - 4*Z)**2/(2*Z*(1 - Z)))/Z - R(3, 2)*(3*k - 1)**2 - ((3*k - 1)*Z - 2)**2*(1 + 3*Z)/(2*Z**2*(1 - Z))) and zero(-p0 - R(3, 2)*(3*k - 1)**2 - R(3, 2)*(k - 1)*(3*k + 1 - 4*mu)) and Fr(1205, 1000)**2 > Fr(29, 20) and Fr(419, 100)**2 > Fr(35, 2))
ok('Z m_0 for mu = k', zero((-Z**2*p0 - 6*k*Z).subs(mu, k) - 6*k*Z*(2*k*Z - Z - 1)))

# ---- 4. trial functions
a = 3*k - 1; J = lambda e: sp.integrate(sp.expand(e), (z, 0, 1/a)); u = 1 - a*z; et, si = sp.symbols('eta sigma', positive=True)
ok("Integral X u'^2", zero(J((z - a*z**2 - p0*z**3/6)*a**2) - R(1, 6) + p0/(24*a**2)))
ok('Integral (6 - 4q/3) u^2', zero(J((6 - R(4, 3)*(6*k + p0*z))*u**2) - (6 - 8*k)/(3*a) + p0/(9*a**2)))
Phi = lambda et, si: R(1, 6) + et/(7 - 3*si) - (8 - 6*si)/(9 - 3*si) - R(11, 12)*(et*(1 - si) - 3 + 2*si)/(3 - si)**2
ok('the sum is Phi(eta, sigma)', zero(R(1, 6) + mu/(7*k - 3) - (8*k - 6)/(3*a) - R(11, 72)*p0/a**2 - Phi(mu/k, 1/k)) and zero(3*a - 2*k - 7*k + 3))
ok('derivative of Phi in sigma', zero(sp.diff(Phi(et, si), si) - (3*et/(7 - 3*si)**2 + 30/(9 - 3*si)**2 + R(11, 12)*(et*(1 + si) - 2*si)/(3 - si)**3)))
ok('bounds of the derivatives: 1/7 > 11/108 and 30/81 > 11/48', R(1, 7) > R(11, 108) and R(30, 81) > R(11, 48))
ok('Phi(eta, 1) = 1/16 + eta/4: no mode from this trial function on Schwarzschild', zero(Phi(et, 1) - R(1, 16) - et/4))
v = sp.symbols('v'); J1 = lambda e: sp.integrate(sp.expand(e), (v, 0, 1))
ok('second trial function: 1/16, 19/120, 17/240, 1/2', J1((1 - v)*(1 - 3*v)**2/4) == R(1, 16) and J1(v**2*(1 - 3*v)**2/4) == R(19, 120) and R(19, 720) + R(4, 3)*J1(v**2*(1 - v)**2) == R(17, 240) and J1(1 - v) == R(1, 2) and J1(v*(1 - v)**2) == R(1, 12))
ok('the coefficient of mu', zero(17*(k - 1)*(7*k - 3)*(10*k - 4) - 40*a**3 - (110*k**3 - 1096*k**2 + 830*k - 164)) and all(c > 0 for c in sp.Poly((110*k**3 - 1096*k**2 + 830*k - 164).subs(k, k + 10), k).all_coeffs()))
am = sp.symbols('am', positive=True); km = (am + 1)/3; rest = R(1, 16) - (4*km - 3)/(6*am) - R(17, 40)*(-3*km**2 + 2*km)/am**2
ok('the rest is -13/720 + 5/(18a) - 17/(120 a^2)', zero(rest + R(13, 720) - R(5, 18)/am + R(17, 120)/am**2)); ok('13/360 - 5/(9a) = 1/36 for a = 200/3, and k = 23 gives a = 68', R(13, 360) - R(5, 9)/R(200, 3) == R(1, 36) and 3*23 - 1 == 68)

# ---- 5. the numbers in the two tables and the covering, in fractions
def phi(mu, k): a = 3*k - 1; return Fr(1, 6) + mu/(7*k - 3) - (8*k - 6)/(3*a) - Fr(11, 12)*(mu*(k - 1) - 3*k*k + 2*k)/(a*a)
def rat(mu, k): y = (k - 1)*(2 - mu/k); return Fr(32, 27)*y**3/(mu*(k + y)**2*(2 - k)**3)
T1 = {(Fr(4, 5), Fr(7, 5)): Fr(-179, 17408), (Fr(6, 5), Fr(3, 2)): Fr(-19, 2100), (Fr(27, 20), Fr(31, 20)): Fr(-35897, 2509959), (Fr(8, 5), Fr(8, 5)): Fr(-333, 29602)}
T2 = {(Fr(765, 1000), Fr(7, 5)): '0.3591', (Fr(4, 5), Fr(3, 2)): '0.9371', (Fr(6, 5), Fr(31, 20)): '0.6714', (Fr(27, 20), Fr(8, 5)): '0.8706'}
ok('the four values of Phi, all negative', all(phi(*x) == v and v < 0 for x, v in T1.items()))
ok('the four values of the quotient of Theorem F(ii), rounded up, all below 1', all(Fr(v) - Fr(1, 10000) < rat(*x) <= Fr(v) < 1 for x, v in T2.items()))
left = 0; count = 0
for i in range(1, 121):                                                              # test of the covering on a grid with k <= 1.6, corners and edges included
    k_ = 1 + Fr(i, 200)
    for j in range(0, 61):
        m = Fr(765, 1000) + (k_ - Fr(765, 1000))*Fr(j, 60); count += 1
        left += not (any(m >= x[0] and k_ <= x[1] for x in T2) or any(m <= x[0] and k_ >= x[1] for x in T1))
ok('the covering: none of %d grid points is left' % count, left == 0)
ok('p_*^2 >= 6319/8256 > 0.765, 1.265^2 > 8/5, 4.8^2 > 23', Fr(6319, 8256) > Fr(765, 1000) and Fr(1265, 1000)**2 > Fr(8, 5) and Fr(48, 10)**2 > 23)
print('RESULT ALL CHECKS PASSED' if not fails else 'RESULT CHECKS FAILED'); sys.exit(1 if fails else 0)
