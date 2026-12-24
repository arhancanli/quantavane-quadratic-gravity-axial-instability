/* Fast axial modes of the second black hole: degree l = 1 (real rate) and l = 2, 3 (complex frequency), in floating point. No error bounds.
   Compile: cc -O2 -o fast_modes fast_modes.c -lm
   Units m = 1, p = m r_h, time dependence e^{-iwt}: Im w > 0 means growth.
   This program shares no code with modes.c: another form of the background equations, another first-order system for the waves, another matching radius.
   1. Background. Unknowns X, X', r, r_*, q, q_* as functions of the tortoise coordinate, with X = z, X' = 1 at the horizon z = 0 (surface gravity 1/2):
        X_* = X X',  X'_* = X (2 - q),  r_** = X q r/6,  q_** = X [ r^2 (q - 6 + 6 f) + 2 q - q^2/2 ],  f = r_*^2/(X r^2).
      The number k = r_h f'(r_h) = q(0)/6 is found by bisection: D = q - 6 + 6 f must tend to 0 at infinity. From the radius r = RB on, where |D|
      is smallest, the metric is replaced by the Schwarzschild metric with the same mass M (M can be negative).
      N is the factor between the time at infinity and the time used inside: a frequency w at infinity is w N inside, the surface gravity is 1/(2N).
   2. l = 1. One equation: F_** = (L^2 + X c) F, c = r^2 + 6 - 4q/3, F ~ e^{L r_*} at the horizon, L = rate. The number of rates larger than L is
      the number of zeros of F (Sturm). So the rates are found by bisection, and their total number is the number of zeros for L -> 0.
   3. l >= 2. The field equations as a first-order system for (F, G, O, T, a, b), G = F_*, O = Omega, T = theta, A = a dt + b dr_*:
        F_* = G,  G_* = X [(r^2 + 2J + 2 - 4q/3) F - n O] - w^2 F,  O_* = -E a - i w T,  T_* = E b - i w O,  a_* = -X F - i w b,  b_* = X T - i w a,
      E = r^2 + J - q/3, J = l(l+1), n = J - 2. Nothing is divided by E, so a zero of E does no harm. Three solutions are regular at the future
      horizon; at r = RB they are matched to the three solutions that decay at infinity: one massless wave and two massive waves (Q, Z).
      The modes are the zeros of a 6 x 6 determinant; each is found from a starting value. This says nothing about the number of modes.
   Controls: Schwarzschild (no growing mode with l = 1; the known frequency 0.747343 - 0.177925 i of general relativity for l = 2, in units of 1/r_h);
   a changed potential for l = 1 and a changed field equation for l = 2 must give other numbers; smaller steps must give the same ones. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>
typedef double complex C;
static int fails = 0, tail, waves, l = 2; static C W;   /* W = w N */
static double M, N, RB, K, rh, J, n, ST = 0.005 /* step */, FAR = 60 /* distance of the starting radius of the massless wave */, L2 /* (rate*N)^2 */, cshift = 0, oshift = 0 /* used in the controls only */;
static double R0, R1;   /* starting radii of the massless and of the massive waves; the same for all determinants of one search */
#define ZH 1e-5                                                                     /* the solutions start at z = ZH next to the horizon */
#define NB 6
#define NMAX (6 + 36)

static void background(const double *y, double *d, double *X, double *r, double *q) {
  if (tail) { double f = 1 - 2*M/y[2]; for (int i = 0; i < NB; i++) d[i] = 0; d[2] = N*f; *r = y[2]; *X = N*N*f/(*r**r); *q = 12*M/ *r; return; }
  double f = y[3]*y[3]/(y[0]*y[2]*y[2]); d[0] = y[0]*y[1]; d[1] = y[0]*(2 - y[4]); d[2] = y[3]; d[3] = y[0]*y[4]*y[2]/6; d[4] = y[5];
  d[5] = y[0]*(y[2]*y[2]*(y[4] - 6 + 6*f) + 2*y[4] - y[4]*y[4]/2); *X = y[0]; *r = y[2]; *q = y[4]; }
static void rhs(const double *y, double *d) {
  double X, r, q; background(y, d, &X, &r, &q);
  if (waves == 1) { d[6] = y[7]; d[7] = (L2 + X*(r*r + 6 - 4*q/3 + cshift))*y[6]; }
  if (waves == 3) { double E = r*r + J - q/3, c2 = r*r + 2*J + 2 - 4*q/3; const C *u = (const C*)(y + 6); C *e = (C*)(d + 6);
    for (int i = 0; i < 3; i++, u += 6, e += 6) { e[0] = u[1]; e[1] = X*(c2*u[0] - (n + oshift)*u[2]) - W*W*u[0]; e[2] = -E*u[4] - I*W*u[3];
      e[3] = E*u[5] - I*W*u[2]; e[4] = -X*u[0] - I*W*u[5]; e[5] = X*u[3] - I*W*u[4]; } } }
static void step(double *y, double h) {
  double a[NMAX], b[NMAX], c[NMAX], d[NMAX], t[NMAX]; int m = waves == 0 ? 6 : waves == 1 ? 8 : NMAX;
  rhs(y, a); for (int i = 0; i < m; i++) t[i] = y[i] + h/2*a[i]; rhs(t, b); for (int i = 0; i < m; i++) t[i] = y[i] + h/2*b[i];
  rhs(t, c); for (int i = 0; i < m; i++) t[i] = y[i] + h*c[i]; rhs(t, d); for (int i = 0; i < m; i++) y[i] += h/6*(a[i] + 2*b[i] + 2*c[i] + d[i]); }
static double len(const double *y) { return ST/(1 + (tail ? N : y[3])); }
static void horizon(double k, double *y) {                                          /* Taylor polynomials in z at the horizon */
  double z = ZH, mu = rh*rh, q0 = 6*k, a = 1 - 3*k, q1 = 6*(mu*(k-1) - 3*k*k + 2*k), b = ((q1 + q0*k)/12 - a*k)/2, A1 = mu*(q1 + 6*k*k) + 2*mu*k*(q0-6) + 2*q1 - q0*q1;
  y[0] = z + a*z*z - q1*z*z*z/6; y[1] = 1 + 2*a*z - q1*z*z/2; y[2] = rh*(1 + k*z + b*z*z); y[3] = rh*(k*z + (2*b + a*k)*z*z); y[4] = q0 + q1*z + (A1/2 - q1*a)/2*z*z; y[5] = q1*z + A1*z*z/2; }
static int shoot(double k) {                                                        /* sign of D when the solution runs away; notes the mass where |D| is smallest */
  double y[NMAX], best = 1e300; tail = 0; waves = 0; horizon(k, y);
  for (long i = 0; i < 4000000; i++) { step(y, len(y)); double f = y[3]*y[3]/(y[0]*y[2]*y[2]), D = y[4] - 6 + 6*f; int far = y[2] > 1.8*rh + 1;
    if (far && fabs(D) < best) { best = fabs(D); M = y[2]*(1 - f)/2; N = sqrt(y[0]/f)*y[2]; RB = y[2]; }
    if (y[3] <= 0 || !isfinite(D) || (far && fabs(D) > 1e3*(1 + k)) || y[2] > 400) return D > 0 ? 1 : -1; }
  return 0; }
static int hole(double p, int schwarzschild) {
  rh = p; if (schwarzschild) { K = 1; M = p/2; N = p; RB = p + 3; return 1; }     /* k = 1: r = r_h/(1 - z), X = z(1 - z)^2, so N = r_h */
  double lo = p > 0.876 ? 1 + 0.02*(p > 0.95) + 1e-3 : 0.3, hi = p > 0.876 ? 1.75*p*p + 0.3 : 0.999; int s = shoot(lo); if (shoot(hi) == s) return 0;
  for (int i = 0; i < 70; i++) { double c = (lo + hi)/2; if (shoot(c) == s) lo = c; else hi = c; } K = (lo + hi)/2; shoot(K); return 1; }

/* ---- l = 1 ---- */
static int zeros(double rate) {                                                     /* number of zeros of the regular solution of the l = 1 equation */
  double y[NMAX], s = rate*N, g; tail = 0; waves = 1; L2 = s*s; horizon(K, y); g = (rh*rh + 6 - 8*K + cshift)/(1 + 2*s); y[6] = 1 + g*ZH; y[7] = s*y[6] + g*ZH; int c = 0; double sg = 1;
  while (y[2] < RB + 10) { if (!tail && y[2] >= RB) tail = 1; step(y, len(y)); if (y[6]*sg < 0) { c++; sg = -sg; } if (fabs(y[6]) > 1e80) { y[6] *= 1e-80; y[7] *= 1e-80; } }
  return c; }
static double rate1(void) { if (!zeros(1e-6)) return 0; double lo = 0, hi = 1.2*rh + 1; for (int i = 0; i < 40; i++) { double c = (lo + hi)/2; if (zeros(c)) lo = c; else hi = c; } return lo; }

/* ---- l >= 2 ---- */
static void massless(double r, const C *y, C *d, C w) { double f = 1 - 2*M/r; d[0] = y[1]/f; d[1] = (J/r/r - 6*M/r/r/r)*y[0] - w*w*y[0]/f; }
static void massive2(double r, const C *y, C *Q2, C *Z2, C w) {                       /* second derivatives in r_* of Q and Z on Schwarzschild */
  double f = 1 - 2*M/r; *Q2 = f*((1 + (J+4)/r/r - 16*M/r/r/r)*y[0] - 2*n/r/r*(1 - 3*M/r)*y[2]) - w*w*y[0]; *Z2 = f*((1 + n/r/r + 2*M/r/r/r)*y[2] - 2/r/r*y[0]) - w*w*y[2]; }
static void massive(double r, const C *y, C *d, C w) { double f = 1 - 2*M/r; d[0] = y[1]/f; d[2] = y[3]/f; massive2(r, y, d+1, d+3, w); d[1] /= f; d[3] /= f; }
static void inwards(void (*F)(double, const C*, C*, C), int m, double from, double to, C *y, C w) {
  double r = from; C a[4], b[4], c[4], d[4], t[4];
  while (r > to + 1e-12) { double h = fmin(0.02*r, 0.1)*ST/0.005; if (h > r - to) h = r - to; h = -h;
    F(r, y, a, w); for (int i = 0; i < m; i++) t[i] = y[i] + h/2*a[i]; F(r+h/2, t, b, w); for (int i = 0; i < m; i++) t[i] = y[i] + h/2*b[i];
    F(r+h/2, t, c, w); for (int i = 0; i < m; i++) t[i] = y[i] + h*c[i]; F(r+h, t, d, w); for (int i = 0; i < m; i++) y[i] += h/6*(a[i] + 2*b[i] + 2*c[i] + d[i]); r += h;
    double s = 0; for (int i = 0; i < m; i++) s += cabs(y[i]); if (s > 1e50) for (int i = 0; i < m; i++) y[i] /= s; } }                /* division by a positive number: no change of the phase */
static void separate(C *u, int k) {                                                 /* k solutions with 6 components: orthonormal combinations (determinant changes by a positive factor) */
  for (int a = 0; a < k; a++) { for (int b = 0; b < a; b++) { C g = 0; for (int j = 0; j < 6; j++) g += conj(u[6*b+j])*u[6*a+j]; for (int j = 0; j < 6; j++) u[6*a+j] -= g*u[6*b+j]; }
    double s = 0; for (int j = 0; j < 6; j++) s += creal(u[6*a+j]*conj(u[6*a+j])); s = sqrt(s); for (int j = 0; j < 6; j++) u[6*a+j] /= s; } }
static double tortoise(double r) { return r + 2*M*log(r - 2*M); }
static C determinant(C w) {                                                         /* an analytic function of w times a positive factor */
  double y[NMAX]; C *u = (C*)(y + 6), A[6][6]; W = w*N; tail = 0; waves = 3; horizon(K, y);
  { double k1 = 6*(rh*rh*(K-1) - 3*K*K + 2*K), E0 = rh*rh + J - 2*K, E1 = 2*rh*rh*K - k1/3, c2 = rh*rh + 2*J + 2 - 8*K, z = ZH; C iw = I*W, s = 1 - iw, D = 1 - 2*iw;
    C F0[3] = {1, 0, 0}, O0[3] = {0, 0.5, E0/2}, T0[3] = {0, 0.5, -E0/2}, a0[3] = {0, 0, iw};    /* e^{-iw r_*} (first term + z second term), a = b in the first term */
    for (int i = 0; i < 3; i++) { C F1 = (c2*F0[i] - (n + oshift)*O0[i])/D, b1 = (s*T0[i] + iw*F0[i])/D, a1 = (-F0[i] - iw*b1)/s, r1 = -E0*a1 - E1*a0[i], r2 = E0*b1 + E1*a0[i], T1 = (s*r2 - iw*r1)/D, O1 = (r1 - iw*T1)/s;
      C *v = u + 6*i; v[0] = F0[i] + z*F1; v[1] = -iw*F0[i] + s*z*F1; v[2] = O0[i] + z*O1; v[3] = T0[i] + z*T1; v[4] = a0[i] + z*a1; v[5] = a0[i] + z*b1; } }
  for (int i = 1; ; i++) { double h = len(y); if (y[2] + h*y[3] >= RB) { double q[NMAX]; for (int it = 0; it < 6; it++) { memcpy(q, y, sizeof q); step(q, h); h += (RB - q[2])/q[3]; } step(y, h); break; }
    step(y, h); if (i % 20 == 0) separate(u, 3); }
  separate(u, 3);
  double r = RB, f = 1 - 2*M/r, E = r*r + J - 4*M/r, sc[6] = {1, N, 1, 1, N, N};    /* data in the time at infinity, times sc = data in the time inside */
  for (int i = 0; i < 3; i++) for (int j = 0; j < 6; j++) A[j][i] = u[6*i+j];
  { C a[16], g[2] = {0, 0}, phase = cexp(I*creal(w)*(tortoise(R0) - tortoise(r))); a[0] = 1;   /* outgoing massless wave: e^{iw r_*} Sum a_k r^{-k} at r = R0 */
    for (int k = 0; k < 16; k++) { if (k) a[k] = ((k*(k-1.) - J)*a[k-1] + (k > 1 ? (6*M - 2*M*k*(k-2.))*a[k-2] : 0))/(2*I*w*(double)k); C t = a[k]*pow(R0, -k); g[0] += t; g[1] += I*w*t - (1 - 2*M/R0)*k*t/R0; }
    inwards(massless, 2, R0, r, g, w); C P = r*g[0], P1 = f*g[0] + r*g[1];
    C v[6] = {n*g[0]/r, n*g[1]/r - n*f*g[0]/r/r, E*P/r/r + 2*g[1], -2*I*w*P/r, -P1/r/r, I*w*P/r/r}; for (int j = 0; j < 6; j++) A[j][3] = v[j]*sc[j]*phase; }
  /* The massive waves start as e^{-ka r_*} at r = R1, r_* counted from RB. The size of this number is a positive factor and is left out, its phase is kept:
     without the phase the determinant would not be analytic up to a positive factor, and the search below would go astray. */
  C ka = csqrt(1 - w*w), phase = cexp(-I*cimag(ka)*(tortoise(R1) - tortoise(r)));
  for (int m = 0; m < 2; m++) { C g[4] = {m == 0, m == 0 ? -ka : 0, m == 1, m == 1 ? -ka : 0}, Q2, Z2; inwards(massive, 4, R1, r, g, w); massive2(r, g, &Q2, &Z2, w);
    C Q = g[0], Q1 = g[1], Z = g[2], Z1 = g[3], s1 = Z1/r - f*Z/r/r, s2 = Z2/r - 2*f*Z1/r/r - f*(2*M/pow(r,4) - 2*f/r/r/r)*Z;                 /* derivatives of Z/r */
    C P = (n*f*Z/r - Q1 - 2*f*Q/r)/(I*w), a = P/r/r + I*w*Z/r, b = Q/r/r - s1, F = ((1 + n/r/r)*Q - n*s1)/(I*w), G = ((1 + n/r/r)*Q1 - 2*n*f*Q/r/r/r - n*s2)/(I*w);
    C T = -r*Z - 2*Q/r + 2*r*s1, Td = -f*Z - r*Z1 - 2*Q1/r + 2*f*Q/r/r + 2*f*s1 + 2*r*s2, O = (E*b - Td)/(I*w), v[6] = {F, G, O, T, a, b}; for (int j = 0; j < 6; j++) A[j][4+m] = v[j]*sc[j]*phase; }
  for (int i = 0; i < 6; i++) { double s = 0; for (int j = 0; j < 6; j++) s += cabs(A[j][i]); for (int j = 0; j < 6; j++) A[j][i] /= s; }
  C D = 1; for (int k = 0; k < 6; k++) { int b = k; for (int i = k; i < 6; i++) if (cabs(A[i][k]) > cabs(A[b][k])) b = i;
    if (b != k) { for (int j = 0; j < 6; j++) { C t = A[b][j]; A[b][j] = A[k][j]; A[k][j] = t; } D = -D; } D *= A[k][k];
    for (int i = k+1; i < 6; i++) { C g = A[i][k]/A[k][k]; for (int j = k; j < 6; j++) A[i][j] -= g*A[k][j]; } }
  return D; }
static int solve(C *w) {                                                            /* secant method; if it does not converge, *w is set to NaN */
  R0 = RB + FAR*(1 + 0.3/cabs(*w)); R1 = RB + fmin(40/creal(csqrt(1 - *w**w)), 900); C a = *w, b = a*(1 + 1e-4) + 1e-4*I, fa = determinant(a), fb = determinant(b);
  for (int i = 0; i < 40; i++) { if (fb == fa) break; C s = -fb*(b - a)/(fb - fa); if (cabs(s) > 0.02) s *= 0.02/cabs(s); a = b; fa = fb; b += s; fb = determinant(b); if (cabs(s) < 1e-10) { *w = b; return 1; } } *w = NAN; return 0; }
static void degree(int L) { l = L; J = l*(l + 1.); n = J - 2; }

static void ok(const char *s, int v) { printf("%s%s\n", v ? "OK      " : "NOT OK  ", s); fflush(stdout); if (!v) fails++; }
int main(void) {
  struct { double p; int number; double rate, over; } A[] = {                       /* l = 1: number of rates, the rate in units of m and of the surface gravity */
    {0.95, 0, 0, 0}, {1.0, 1, 0.04643, 0.0627}, {1.1, 1, 0.22636, 0.2586}, {1.2, 1, 0.38296, 0.3800}, {1.5, 1, 0.78436, 0.5628}, {2, 1, 1.35287, 0.6738}, {3, 1, 2.35627, 0.7407}, {4.8, 1, 4.0257, 0.7702}, {10, 1, 8.6504, 0.7841} };
  int num = 1, val = 1; printf("l = 1\n  p      r_h f'(r_h)   mass M m     number  rate/m    rate/(surface gravity)  1/rate in r_h/c\n");
  for (int i = 0; i < 9; i++) { double p = A[i].p; if (!hole(p, 0)) { ok("the black hole was not found", 0); continue; } int z = zeros(1e-6); double L = rate1();
    printf("  %-5g  %11.5f  %11.5f  %d       %.5f   %.4f                  %.3g\n", p, K, M, z, L, 2*L*N, z ? 1/L/p : 0.); fflush(stdout);
    num &= z == A[i].number; val &= fabs(L - A[i].rate) < 1e-4*fmax(1, L) && fabs(2*L*N - A[i].over) < 2e-4; }
  ok("l = 1: no growing mode for p = 0.95, exactly one for the eight larger radii", num); ok("l = 1: the rates agree with the table", val);
  { int z0 = hole(0.976, 0) ? zeros(1e-6) : -1, z1 = hole(0.978, 0) ? zeros(1e-6) : -1; ok("l = 1: the mode begins between p = 0.976 and p = 0.978", z0 == 0 && z1 == 1); }
  { hole(1.1, 0); double L = rate1(); ST = 0.003; hole(1.1, 0); double L1 = rate1(); ST = 0.005; ok("l = 1, p = 1.1: smaller steps change the rate by less than 1e-5", fabs(L - L1) < 1e-5);
    hole(1.1, 0); cshift = 1; double L2_ = rate1(); cshift = 0; ok("control: with c + 1 instead of c the rate differs by more than 0.01", fabs(L - L2_) > 0.01); }
  { double q[] = {0.5, 0.9, 1.1, 1.5, 2, 4.8}; int none = 1; for (int i = 0; i < 6; i++) { hole(q[i], 1); none &= zeros(1e-6) == 0; } ok("control: Schwarzschild has no growing mode with l = 1 for p = 0.5, 0.9, 1.1, 1.5, 2, 4.8", none); }

  struct { double p; int l; C w; } B[] = { {1.05, 2, 0.98152 - 0.00786*I}, {1.1, 2, 0.98378 + 0.00961*I}, {1.2, 2, 0.98837 + 0.03836*I} }; int same = 1; C w11 = 0;
  printf("l = 2\n  p      mass M m     w/m\n");
  for (int i = 0; i < 3; i++) { hole(B[i].p, 0); degree(B[i].l); C w = B[i].w + 0.0005; int s = solve(&w); if (i == 1) w11 = w; same &= s && cabs(w - B[i].w) < 2e-5; printf("  %-5g  %+.5f     %.6f %+.6f i%s\n", B[i].p, M, creal(w), cimag(w), s ? "" : "  not converged"); }
  ok("l = 2: the frequencies agree with the table (and with modes.c)", same);
  { ST = 0.003; hole(1.1, 0); degree(2); C w = w11 + 0.0005; int s = solve(&w); ST = 0.005; ok("l = 2, p = 1.1: smaller steps change w by less than 1e-5", s && cabs(w - w11) < 1e-5);
    hole(1.1, 0); degree(2); oshift = 1; w = w11 + 0.0005; s = solve(&w); oshift = 0; ok("control: with n + 1 instead of n in one field equation this is not a mode", !(s && cabs(w - w11) < 1e-3)); }
  { hole(0.8, 0); degree(3); C w = 0.9843 + 1e-5*I; int s = solve(&w); printf("  p = 0.8, l = 3: w/m = %.6f %+.2e i\n", creal(w), cimag(w)); ok("the slow mode p = 0.8, l = 3 of modes.c: w = 0.98429 + 1.94e-7 i, up to 1e-5", s && fabs(creal(w) - 0.98429) < 1e-5 && fabs(cimag(w)) < 1e-5); }
  { hole(1, 1); RB = 3; FAR = 15; degree(2); C w = 0.747 - 0.178*I; int s = solve(&w); FAR = 60; printf("  Schwarzschild, p = 1, l = 2: w = %.6f %+.6f i\n", creal(w), cimag(w)); ok("control: on Schwarzschild the known frequency 0.747343 - 0.177925 i of general relativity is found up to 1e-5", s && cabs(w - (0.747343 - 0.177925*I)) < 1e-5); }
  puts(fails ? "RESULT CHECKS FAILED" : "RESULT ALL CHECKS PASSED"); return fails ? 1 : 0; }
