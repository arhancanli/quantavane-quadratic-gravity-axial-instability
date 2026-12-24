/* Axial bound waves on static holes with R = 0, in floating point (doubles). No error bounds.
   Compile: cc -O2 -o modes modes.c -lm      Units m = 1, p = m r_h, time dependence e^{-iwt}: Im w > 0 means growth.
   1. Background: (r, r', H, H', q, p) as functions of z with H = 0, H' = -1, r = r_h, q = 6(1+d) at the horizon z = 0; X = -H.
      The number d is found by bisection between the two ways in which the solution fails to be asymptotically flat.
   2. Perturbation: the three regular solutions of (4) are integrated in r_* from the horizon to r = RM; there they are matched to the
      three solutions that decay outwards on the Schwarzschild metric of the same mass (one massless wave k[phi], two massive waves).
      So the Ricci tensor is left out beyond r = RM = 13. A calculation with 60 digits and RM = 30 gives the same Im w up to 0.1 %.
      w is the zero of the 6 x 6 determinant of the data (calF, calF_*, Omega, Omega_*, theta, theta_*).
   3. Balance, computed from the wave itself:  2 Im w * Integral (|Q|^2/|w|^2 + n|Z|^2) dr_*  =  n |alpha|^2 - H,
      alpha = amplitude of the massless wave at infinity, H = |calF|^2 + (n/E)(|theta|^2 - |Omega|^2) at the horizon.
   Controls: on Schwarzschild alpha must vanish up to the error of the steps and Im w must be negative; the balance with the sign of n|alpha|^2 changed must fail. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>
typedef double complex C;
static int fails = 0; static double rh, d, M, scale, RM, HS, J, grow; static int l, n, waves; static C w, wc;   /* wc = w in the time coordinate with H' = -1 */
#define Z0 1e-7                     /* the solutions start at z = Z0 next to the horizon: the same number everywhere, else d does not fit */
#define NV 42                                                                       /* 6 background + 3 solutions x 6 complex numbers */

static void background(const double *b, double *D) {
  D[0] = b[1]; D[1] = -(b[4]*b[0]/6 + b[3]*b[1])/b[2]; D[2] = b[3]; D[3] = b[4] - 2; D[4] = b[5]; D[5] = 6*(b[0]*D[1] - 2*b[1]*b[1]); }
static void horizon(double z, double *b) {                                          /* Taylor polynomial at the horizon */
  double r1 = (1+d)*rh, q0 = 6*(1+d), p0 = 6*rh*rh*d - (1+d)*(6+18*d), h2 = (q0-2)/2, r2 = (2*h2*r1 + (q0*r1+p0*rh)/6)/4, p1 = 6*(2*rh*r2 - 2*r1*r1);
  b[0] = rh + r1*z + r2*z*z; b[1] = r1 + 2*r2*z; b[2] = -z + h2*z*z + p0/6*z*z*z; b[3] = -1 + 2*h2*z + p0/2*z*z; b[4] = q0 + p0*z + p1/2*z*z; b[5] = p0 + p1*z; }
static void ricci(const double *b, double *Q, double *B, double *f, double *s) {
  double r = b[0], h = -r*r*b[2], hz = -2*r*b[1]*b[2] - r*r*b[3]; *s = b[1]/(r*r); *f = h*(*s)*(*s); double xi = (*s)*hz/r; *Q = b[4] - 6*xi; *B = 1 - *f - xi; }
/* right side of (4) in r_*; the same for the inner region (time coordinate with H' = -1) and for the outer one */
static void fields(const C *y, C *D, double X, double E, double Er, double c2, C w) {
  D[0] = y[1]; D[2] = y[3]; D[4] = y[5]; D[1] = -w*w*y[0] + X*(c2*y[0] - n*y[2]);
  D[3] = -w*w*y[2] + X*E*y[0] + Er*(y[3] + I*w*y[4]); D[5] = -w*w*y[4] + X*E*y[4] + Er*(y[5] + I*w*y[2]); }
static void inner(const double *S, double *D) {
  double X = -S[2], r = S[0], q = S[4]; background(S, D); for (int i = 0; i < 6; i++) D[i] *= X; if (!waves) return;
  double E = r*r + J - q/3, Er = X*(2*r*S[1] - S[5]/3)/E, c2 = r*r + 2*J + 2 - 4*q/3;
  for (int i = 0; i < 3; i++) fields((const C*)(S+6) + 6*i, (C*)(D+6) + 6*i, X, E, Er, c2, wc); }
static void step_inner(double *S) {
  double a[NV], b[NV], c[NV], e[NV], t[NV], v = -S[2]*S[1], h = fmin(0.02*HS, 0.012*HS*fmin(S[0], 1.5)/fmax(v, 1e-30)); int N = waves ? NV : 6;
  inner(S, a); for (int i = 0; i < N; i++) t[i] = S[i] + h/2*a[i]; inner(t, b); for (int i = 0; i < N; i++) t[i] = S[i] + h/2*b[i];
  inner(t, c); for (int i = 0; i < N; i++) t[i] = S[i] + h*c[i]; inner(t, e); for (int i = 0; i < N; i++) S[i] += h/6*(a[i] + 2*b[i] + 2*c[i] + e[i]); }
static int side(double dd) {                                                        /* sign of the growing part of (r^2 B, r Q/3) */
  double S[NV], Q, B, f, s; waves = 0; d = dd; horizon(Z0, S);
  for (int k = 0; k < 400000; k++) { ricci(S, &Q, &B, &f, &s); double u = 0.5*(S[0]*B + Q/3); if (S[1] <= 0) return -1; if (S[0] > 4 && fabs(u) > 0.05) return u > 0 ? 1 : -1; if (S[0] > 45) return 0; step_inner(S); }
  return 0; }
/* outer region: Schwarzschild metric of mass M, variable r */
static void outer(double r, const C *y, C *D) { double f = 1-2*M/r, q = 12*M/r, E = r*r + J - q/3; fields(y, D, f/r/r, E, f*(2*r + 4*M/r/r)/E, r*r + 2*J + 2 - 4*q/3, w); for (int i = 0; i < 6; i++) D[i] /= f; }
static void massless(double r, const C *y, C *D) { double f = 1-2*M/r; D[0] = y[1]/f; D[1] = (J/r/r - 6*M/r/r/r)*y[0] - w*w*y[0]/f; }
static void go(void (*F)(double, const C*, C*), double a, double b, C *y, int N, double g) {   /* Runge-Kutta from a to b, |dr| <= g r and <= 0.05 HS */
  double x = a, dir = b > a ? 1 : -1; C k1[6], k2[6], k3[6], k4[6], t[6];
  while (dir*(b - x) > 1e-12) { double h = fmin(g*x, 0.05*HS); if (h > dir*(b-x)) h = dir*(b-x); h *= dir;
    F(x, y, k1); for (int i = 0; i < N; i++) t[i] = y[i] + h/2*k1[i]; F(x+h/2, t, k2); for (int i = 0; i < N; i++) t[i] = y[i] + h/2*k2[i];
    F(x+h/2, t, k3); for (int i = 0; i < N; i++) t[i] = y[i] + h*k3[i]; F(x+h, t, k4); for (int i = 0; i < N; i++) y[i] += h/6*(k1[i] + 2*k2[i] + 2*k3[i] + k4[i]); x += h; } }
static C determinant(C a[6][6], C *v) {                                             /* and the vector v of the kernel, v[5] = 1 */
  C D = 1; for (int k = 0; k < 6; k++) { int p = k; for (int i = k; i < 6; i++) if (cabs(a[i][k]) > cabs(a[p][k])) p = i;
    if (p != k) { for (int j = 0; j < 6; j++) { C x = a[p][j]; a[p][j] = a[k][j]; a[k][j] = x; } D = -D; } D *= a[k][k];
    for (int i = k+1; i < 6; i++) { C g = a[i][k]/a[k][k]; for (int j = k; j < 6; j++) a[i][j] -= g*a[k][j]; } }
  if (v) { v[5] = 1; for (int i = 4; i >= 0; i--) { C s = 0; for (int j = i+1; j < 6; j++) s += a[i][j]*v[j]; v[i] = -s/a[i][i]; } } return D; }
static double weight(double r, const C *U) {                                        /* |Q|^2/|w|^2 + n |Z|^2 */
  double E = r*r + J - 4*M/r; C b = (U[5] + I*w*U[2])/E, Q = I*w*U[0] - n*b, Z = -(U[4]/r + 2*b); return pow(cabs(Q)/cabs(w), 2) + n*pow(cabs(Z), 2); }
static void regular(double *S) {                                                    /* three solutions e^{-iw(t+r_*)} (analytic) near the horizon */
  double z = Z0, q0 = 6*(1+d), p0 = 6*rh*rh*d - (1+d)*(6+18*d), E = rh*rh + J - q0/3, E1 = (2*rh*(1+d)*rh - p0/3)/E, c2 = rh*rh + 2*J + 2 - 4*q0/3; C *y = (C*)(S+6), den = 1 - 2*I*wc;
  horizon(z, S); for (int i = 0; i < 3; i++) { C g[3] = {i==0, i==1, i==2}, e[3] = {(c2*g[0] - n*g[1])/den, (E*g[0] + E1*I*wc*(g[2]-g[1]))/den, (E*g[2] + E1*I*wc*(g[1]-g[2]))/den};
    for (int j = 0; j < 3; j++) { y[6*i+2*j] = g[j] + e[j]*z; y[6*i+2*j+1] = -I*wc*y[6*i+2*j] + e[j]*z; } } }
/* determinant at frequency o; if out is given, also out[0] = n|alpha|^2/(2 norm), out[1] = -H/(2 norm) */
static C match(C o, double *out) {
  double S[NV], na[6]; C A[6][6], v[6], *y = (C*)(S+6); w = o; wc = o/scale; regular(S); waves = 1; while (S[0] < RM) step_inner(S); double r = S[0], f = 1-2*M/r;
  { double Qr, Br, fr, sr; ricci(S, &Qr, &Br, &fr, &sr); grow = fabs(r*Br + Qr/3)/2/fabs(Qr); }                    /* growing part of the background, relative to calQ */
  for (int i = 0; i < 3; i++) { na[i] = 0; for (int j = 0; j < 6; j++) na[i] += cabs(y[6*i+j]); for (int j = 0; j < 6; j++) A[j][i] = y[6*i+j]*((j&1) ? scale : 1)/na[i]; }
  double R0 = 250; C a[14], ph[2] = {0, 0}; a[0] = 1;                               /* phi = e^{iw r_*} Sum a_k r^{-k} */
  for (int k = 0; k < 14; k++) { if (k) a[k] = (((k-1.)*k - J)*a[k-1] + (k > 1 ? (6*M - 2*M*k*(k-2.))*a[k-2] : 0))/(2*I*w*(double)k); C t = a[k]*pow(R0, -k); ph[0] += t; ph[1] += I*w*t - (1-2*M/R0)*k*t/R0; }
  go(massless, R0, r, ph, 2, 0.01*HS); C P = r*ph[0], P1 = f*ph[0] + r*ph[1], P2 = -w*w*P + n*f/r/r*P + 2*f/r*P1;
  C kv[6] = {n*P/r/r, n*(P1/r/r - 2*f*P/r/r/r), P*(1 + n/r/r) + 2*P1/r, P1*(1 + n/r/r) - 2*n*f*P/r/r/r + 2*P2/r - 2*f*P1/r/r, -2*I*w*P/r, -2*I*w*(P1/r - f*P/r/r)};
  na[3] = 0; for (int j = 0; j < 6; j++) na[3] += cabs(kv[j]); for (int j = 0; j < 6; j++) A[j][3] = kv[j]/na[3];
  C ka = csqrt(1 - w*w); if (creal(ka) < 0) ka = -ka; double R = fmin(48/creal(ka), 900); C u[2][6] = {{1, -ka, 0, 0, 0, 0}, {0, 0, 0, 0, 1, -ka}};
  for (int m = 0; m < 2; m++) { go(outer, R, r, u[m], 6, 0.01*HS); na[4+m] = 0; for (int j = 0; j < 6; j++) na[4+m] += cabs(u[m][j]); for (int j = 0; j < 6; j++) A[j][4+m] = u[m][j]/na[4+m]; }
  C D = determinant(A, out ? v : 0); if (!out) return D;
  C g[3]; for (int i = 0; i < 3; i++) g[i] = v[i]/na[i]; double q0 = 6*(1+d), Eh = rh*rh + J - q0/3, H = pow(cabs(g[0]), 2) + n/Eh*(pow(cabs(g[2]), 2) - pow(cabs(g[1]), 2)), N = 0;
  regular(S); while (S[0] < RM) { double x = S[0], s0 = S[1]/(x*x), h0 = -x*x*S[2]; C U[6]; for (int j = 0; j < 6; j++) { U[j] = 0; for (int i = 0; i < 3; i++) U[j] += g[i]*y[6*i+j]*((j&1) ? scale : 1); }
    step_inner(S); if (x > 1.05*rh) N += weight(x, U)*(S[0]-x)/(h0*s0)/scale; }    /* dr_* = dr/(h s) in the time with H' = -1 */
  C p[2][6] = {{1, -ka, 0, 0, 0, 0}, {0, 0, 0, 0, 1, -ka}}; int G = 4000; double x = R, W0 = 0; for (int i = 0; i <= G; i++) { double x1 = R*pow(r/R, (double)i/G); if (i) for (int m = 0; m < 2; m++) go(outer, x, x1, p[m], 6, 0.01);
    C U[6]; for (int j = 0; j < 6; j++) U[j] = v[4]*p[0][j]/na[4] + v[5]*p[1][j]/na[5]; double W1 = weight(x1, U)/(1-2*M/x1); if (i) N += 0.5*(W0+W1)*(x-x1); W0 = W1; x = x1; }
  out[0] = n*pow(cabs(v[3])/na[3], 2)/(2*N); out[1] = -H/(2*N); return D; }
static C first = 0;                                                                 /* starting value of w; 0: the hydrogen-like level given by start */
static C mode(double p, int L, double start, double lo, double hi, double hs, double *bal) {
  rh = p; l = L; J = l*(l+1.); n = l*(l+1) - 2; RM = 13; HS = hs; int s = side(lo); for (int i = 0; i < 60; i++) { double m = (lo+hi)/2; if (side(m) == s) lo = m; else hi = m; } d = (lo+hi)/2;
  double S[NV], Q, B, f; waves = 0; horizon(Z0, S); while (S[0] < RM) step_inner(S); ricci(S, &Q, &B, &f, &scale); M = S[0]*(1-f)/2;
  C o0 = first != 0 ? first : sqrt(1 - M*M/(start*start)), o1 = o0*(1-1e-5) + 1e-7*I, f0 = match(o0, 0), f1 = match(o1, 0); int it = 0;
  for (; it < 60 && cabs(o1-o0) > 1e-13; it++) { C o2 = o1 - f1*(o1-o0)/(f1-f0); o0 = o1; f0 = f1; o1 = o2; f1 = match(o1, 0); } if (cabs(o1-o0) > 1e-10) { printf("NOT OK  no convergence for p = %g, l = %d\n", p, l); fails++; }
  match(o1, bal); return o1; }
static void ok(const char *s, int v) { printf("%s%s\n", v ? "OK      " : "NOT OK  ", s); if (!v) fails++; }
int main(void) {
  struct { double p; int l; double start, re, im, tol; } T[] = {
    {1.1, 2, 2.00, 0.99890, 2.63e-6, 0.05}, {0.8, 3, 2.85, 0.98429, 1.94e-7, 0.02}, {1.0, 3, 2.95, 0.99568, 7.5e-9, 0.02}, {0.8, 4, 3.92, 0.99157, 5.2e-11, 0.02}, {1.0, 4, 3.98, 0.99760, 1.6e-12, 0.02}, {0.8, 5, 4.94, 0.99470, 2.4e-14, 0.02}, {0.9, 3, 2.93, 0.99003, -1.7e-9, 0.05} };
  int eq = 1, bl = 1, st = 1, sg = 1, gr = 1; double b[2]; printf("  p     l  M       w                            emission    horizon     sum         1/Im w in r_h/c\n");
  for (int i = 0; i < 7; i++) { double p = T[i].p, lo = p > 0.876 ? 1e-3 : -0.9, hi = p > 0.876 ? 2 : -1e-3; C o = mode(p, T[i].l, T[i].start, lo, hi, 1, b); double im = cimag(o), sum = b[0] + b[1];
    printf("  %.2f  %d  %.4f  %.6f %+.3e i     %.2e  %+.2e  %+.2e   %.2g%s\n", p, T[i].l, M, creal(o), im, b[0], b[1], sum, 1/fabs(im)/p, im < 0 ? " (damped)" : ""); fflush(stdout);
    eq &= fabs(creal(o) - T[i].re) < 1e-5 && fabs(im - T[i].im) < 0.02*fabs(T[i].im); bl &= fabs(sum - im) < T[i].tol*fabs(im); sg &= fabs(-b[0] + b[1] - im) > 0.2*fabs(im);
    gr &= grow < 0.05; if (i < 6) { double c[2]; C o2 = mode(p, T[i].l, T[i].start, lo, hi, 0.7, c); st &= cabs(o2 - o) < 1e-6 && fabs(cimag(o2) - im) < 0.005*fabs(im); } }
  ok("real parts to 1e-5 and imaginary parts to 2 % as in the table", eq); ok("balance: emission + horizon = Im w, within 2 % (5 % in the rows 1, 7)", bl);
  ok("the growing part of the background at r = 13 is below 5 % of calQ", gr); ok("smaller steps (factor 0.7) change w by less than 1e-6 and Im w by less than 0.5 % (rows 1 to 6)", st);
  ok("control: the balance with the sign of the emission changed is rejected in every row", sg);
  struct { double p, re, im; } F[] = { {1.02, 0.98368, -0.02044}, {1.05, 0.98152, -0.00786}, {1.07, 0.98198, -0.00067}, {1.075, 0.98223, 0.00107}, {1.1, 0.98378, 0.00961}, {1.2, 0.98837, 0.03836} }; int fa = 1;
  puts("  l = 2, another mode, which grows from p = 1.072 on (the balance does not apply to it, because it is not far from the hole)");
  for (int i = 0; i < 6; i++) { first = F[i].re + F[i].im*I + 1e-4; C o = mode(F[i].p, 2, 0, 1e-3, 2, 1, b); fa &= cabs(o - (F[i].re + F[i].im*I)) < 2e-5; printf("  %.3f  2  %+.4f  %.6f %+.6f i\n", F[i].p, M, creal(o), cimag(o)); fflush(stdout); } first = 0;
  ok("this mode agrees with the table up to 2e-5 (and with fast_modes.c)", fa);
  int dm = 1; for (int N = 2; N < 5; N++) { C o2 = mode(1.0, 2, N, 1e-3, 2, 1, b); dm &= cimag(o2) < -1e-4; printf("  p = 1.0, l = 2, start at level %d: w = %.5f %+.2e i\n", N, creal(o2), cimag(o2)); }
  ok("p = 1.0, l = 2: these three levels decay", dm);
  C o = mode(0.8, 3, 2.85, -1e-3, 1e-3, 1, b);                                       /* the root of the bisection next to d = 0 */
  printf("  Schwarzschild, p = 0.8, l = 3: d = %.1e, w = %.6f %+.3e i, horizon %+.3e, emission %.1e\n", d, creal(o), cimag(o), b[1], b[0]);
  ok("control: on Schwarzschild d = 0 up to 1e-8 (it is computed), the wave is damped, and -H gives the rate within 1 %", fabs(d) < 1e-8 && cimag(o) < 0 && fabs(b[1] - cimag(o)) < 0.01*fabs(cimag(o)));
  int zz = b[0] < 1e-6*2.4e-14; for (int L = 4; L < 6; L++) { o = mode(0.8, L, L == 4 ? 3.92 : 4.94, -1e-3, 1e-3, 1, b); zz &= b[0] < 1e-6*2.4e-14 && fabs(cimag(o) - b[1]) < 0.01*2.4e-14;
    printf("  Schwarzschild, p = 0.8, l = %d: w = %.6f %+.3e i, horizon %+.3e, emission %.1e\n", L, creal(o), cimag(o), b[1], b[0]); }
  ok("control: on Schwarzschild, l = 3, 4, 5, the emission is below 1e-6 of row 6, and for l = 4, 5 the error of Im w is below 1 % of row 6", zz);
  puts(fails ? "RESULT CHECKS FAILED" : "RESULT ALL CHECKS PASSED"); return fails ? 1 : 0; }
