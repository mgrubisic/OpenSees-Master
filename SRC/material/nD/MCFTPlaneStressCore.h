/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
**          Pacific Earthquake Engineering Research Center            **
**                                                                    **
** (C) Copyright 1999, The Regents of the University of California    **
** All Rights Reserved.                                               **
**                                                                    **
** Commercial use of this program without express permission of the   **
** University of California, Berkeley, is strictly prohibited.  See   **
** file 'COPYRIGHT'  in main directory for information on usage and   **
** redistribution,  and for a DISCLAIMER OF ALL WARRANTIES.           **
** ****************************************************************** */

// Description: constitutive kernel of nDMaterial MCFTBeamFiber2d. It has no
// OpenSees dependency, so it can be compiled and tested on its own.
//
// Reinforced concrete in plane stress with smeared steel, in the spirit of the
// Modified Compression Field Theory (Vecchio and Collins, 1986) and of the fiber
// model of Li, Zhong and Shi (Adv. Struct. Eng. 19(12), 2016):
//  - rotating crack: principal concrete stresses are coaxial with total strains;
//  - compression: rational parabola through (epsc0, fc) with initial slope Ec,
//    then linear softening to res*fc at epscu; reduced by the transverse tensile
//    strain, either beta = 1/(0.8 + 0.34 eps1/epsc0) <= 1 (Vecchio and Collins, 1986) or
//    beta = 1/(1 + 0.35*(r - 0.28)^0.8), r = eps1/|eps2| <= 400, which reduces strength and
//    peak strain (Vecchio and Collins, 1993). With crack slip the second term is multiplied
//    by Cs (0.55 in the Disturbed Stress Field Model, 1 without slip);
//  - tension: linear to ft, then ft*exp(-(eps - ft/Ec)/epsft);
//  - unloading along the secant to the origin (scalar damage, two histories);
//    concrete has no plastic strain, so residual deformations come from the steel;
//  - smeared steel in x and y: bilinear, kinematic hardening, WITH yielding;
//  - dowel action of the x bars (optional): elastic-plastic shear stress - shear strain, whose
//    strength may decay after cover splitting, r + (1 - r)*exp(-k/ks), k = accumulated plastic slip;
//  - crack slip (optional), constant rotation lag of the Disturbed Stress Field Model (Vecchio, 2000):
//    after cracking, the principal stress direction follows that of the total strains with a lag
//    of at most 'lag' (a play operator, continuous in contrast to the published expression).
//    The slip strain is the shear strain in the axes of the principal stresses, so the net concrete
//    strains are simply the normal components of the total strain in these axes.
// The stress-based slip of the DSFM and the crack check of the original MCFT are not included.
//
// The transverse strain eps_y follows from sigma_y = 0. After cracking, sigma_y(eps_y)
// is generally not monotonic, so Newton iteration may cycle or diverge. Here the
// root is bracketed by marching from the last committed eps_y in the direction of
// decreasing |sigma_y| (the first stable equilibrium on the path), then refined by a
// safeguarded secant/bisection method.

#ifndef MCFTPlaneStressCore_h
#define MCFTPlaneStressCore_h

#include <math.h>

namespace mcft {

struct Param {
  double fc, e0, Ec, ft;      // concrete, all positive
  double ecu, res, ef;        // softening
  double ry, Ey, fyy, by;     // transverse smeared steel
  double rx, Ex, fyx, bx;     // longitudinal smeared steel
  int    soft;                // compression softening: 0 none, 1 VC 1986, 2 VC 1993 (e1/e2 form)
  double Gd, td;              // dowel: stiffness and strength per unit fiber area
  int    dax;                 // 1: dowel strength reduced by sqrt(1 - (fsx/fyx)^2)
  double ks, rd;              // dowel softening: decay shear strain (0: none), residual ratio
  double lag, cs;             // crack slip: rotation lag [rad] (0: none), factor Cs in the 1993 softening
};

struct Hist {
  double kt, kc;              // largest principal tensile / compressive strain (>= 0)
  double epx, epy;            // plastic strains of the smeared steel
  double ey;                  // transverse strain
  double gp;                  // plastic shear strain of the dowel
  double gk;                  // accumulated plastic shear strain of the dowel
  double ts;                  // direction of the principal stresses
};

struct Point {                // extra output
  double e1, e2, s1, s2, theta, fsx, fsy, beta, tdw, thetas, gs;
};

inline double envC(const Param &p, double k)
{
  if (k <= 0.0) return 0.0;
  if (k <= p.e0) {
    double n = k / p.e0, K = p.Ec * p.e0 / p.fc;
    return p.fc * (K * n - n * n) / (1.0 + (K - 2.0) * n);
  }
  if (k >= p.ecu) return p.res * p.fc;
  return p.fc * (1.0 - (1.0 - p.res) * (k - p.e0) / (p.ecu - p.e0));
}

inline double envT(const Param &p, double k)
{
  double ecr = p.ft / p.Ec;
  if (k <= ecr) return p.Ec * k;
  return p.ft * exp(-(k - ecr) / p.ef);
}

inline double steel(double E, double fy, double b, double e, double &ep)
{
  if (E <= 0.0) return 0.0;
  double H = b * E / (1.0 - b);
  double xi = E * (e - ep) - H * ep;
  double f = fabs(xi) - fy;
  if (f > 0.0) ep += (xi > 0.0 ? f : -f) / (E + H);
  return E * (e - ep);
}

// s = (sx, sy, txy) for (ex, ey, gxy); hc committed, ht trial history
inline void stress(const Param &p, const Hist &hc, double ex, double ey, double g,
                   double s[3], Hist &ht, Point *q = 0)
{
  ht = hc;
  ht.ey = ey;
  double c = 0.5 * (ex + ey), d = 0.5 * (ex - ey), h = 0.5 * g;
  double R = sqrt(d * d + h * h);
  double c2 = R > 0.0 ? d / R : 1.0, sn = R > 0.0 ? h / R : 0.0;   // direction of s1 (double angle)
  double Rn = R, gs = 0.0, te = 0.5 * atan2(h, d);
  ht.ts = te;
  if (p.lag > 0.0 && hc.kt > p.ft / p.Ec) {
    const double pi = 3.14159265358979323846;
    double dt = te - hc.ts;                                // in (-pi/2, pi/2]
    dt -= pi * floor(dt / pi + 0.5);
    double lg = 0.5 * pi - fabs(dt);                       // at 90 degrees the principal axes swap:
    if (lg > p.lag) lg = p.lag;                            // the lag vanishes there, otherwise its
    if (fabs(dt) > lg) dt = dt > 0.0 ? lg : -lg;           // sign, and the stress, would jump
    ht.ts = te - dt;
    Rn = R * cos(2.0 * dt);
    gs = 2.0 * R * sin(2.0 * dt);
    c2 = cos(2.0 * ht.ts);
    sn = sin(2.0 * ht.ts);
  }
  double e1 = c + Rn, e2 = c - Rn;                         // net principal strains
  if (e1 > ht.kt) ht.kt = e1;
  if (-e2 > ht.kc) ht.kc = -e2;

  double Et = ht.kt > 0.0 ? envT(p, ht.kt) / ht.kt : p.Ec;
  if (ht.kc > p.e0) Et *= envC(p, ht.kc) / p.fc;      // crushed concrete loses tension
  double k = ht.kc, fk = envC(p, k), beta = 1.0;
  if (p.soft == 1 && e1 > 0.0) {
    double a = 0.8 + 0.34 * e1 / p.e0;
    if (a > 1.0) beta = 1.0 / a;
    fk *= beta;
  }
  else if (p.soft == 2 && e1 > 0.0) {
    double rr = e1 < 400.0 * k ? e1 / k : 400.0;
    if (rr > 0.28) beta = 1.0 / (1.0 + p.cs * 0.35 * pow(rr - 0.28, 0.8));
    if (k < beta * p.e0) fk = beta * envC(p, k / beta);   // peak at beta*e0,
    else if (k < p.e0) fk = beta * p.fc;                  // plateau up to e0,
    else fk *= beta;                                      // then the reduced base curve
  }
  double E1 = k > 1.0e-12 ? envC(p, k) / k : p.Ec, Es = k > 1.0e-12 ? fk / k : p.Ec;
  double s1 = e1 > 0.0 ? Et * e1 : E1 * e1;
  double s2 = e2 > 0.0 ? Et * e2 : Es * e2;

  double m = 0.5 * (s1 + s2), r = 0.5 * (s1 - s2);
  double fsx = p.rx > 0.0 ? steel(p.Ex, p.fyx, p.bx, ex, ht.epx) : 0.0;
  double fsy = p.ry > 0.0 ? steel(p.Ey, p.fyy, p.by, ey, ht.epy) : 0.0;
  s[0] = m + r * c2 + p.rx * fsx;
  s[1] = m - r * c2 + p.ry * fsy;
  s[2] = r * sn;
  double tdw = 0.0;
  if (p.Gd > 0.0) {
    double tu = p.td;
    if (p.dax && p.fyx > 0.0) {
      double w = fsx / p.fyx;
      tu *= w * w < 1.0 ? sqrt(1.0 - w * w) : 0.0;
    }
    tdw = p.Gd * (g - ht.gp);
    if (p.ks <= 0.0) {
      if (fabs(tdw) > tu) {
        tdw = tdw > 0.0 ? tu : -tu;
        ht.gk += fabs(g - tdw / p.Gd - ht.gp);
        ht.gp = g - tdw / p.Gd;
      }
    }
    else {
      // implicit return; the root is unique if Gd*ks > (1 - rd)*td, and Newton iteration
      // from the right end is monotonic
      double a = fabs(tdw), q0 = (1.0 - p.rd) * tu * exp(-ht.gk / p.ks);
      if (a > p.rd * tu + q0) {
        double x = a / p.Gd;
        for (int i = 0; i < 50; i++) {
          double q1 = q0 * exp(-x / p.ks);
          double dx = (a - p.Gd * x - p.rd * tu - q1) / (p.Gd - q1 / p.ks);
          x += dx;
          if (fabs(dx) <= 1.0e-14 * (1.0 + x)) break;
        }
        ht.gk += x;
        ht.gp += tdw > 0.0 ? x : -x;
        tdw = p.Gd * (g - ht.gp);
      }
    }
    s[2] += tdw;
  }
  if (q) {
    q->e1 = e1; q->e2 = e2; q->s1 = s1; q->s2 = s2;
    q->theta = te; q->thetas = ht.ts; q->gs = gs;
    q->fsx = fsx; q->fsy = fsy; q->beta = beta; q->tdw = tdw;
  }
}

// Solves sy(ey) = 0 for given ex, g. Returns the number of evaluations, or -1.
inline int condense(const Param &p, const Hist &hc, double ex, double g,
                    double s[3], Hist &ht, Point *q = 0)
{
  const double tol = 1.0e-9 * p.fc;
  double a = hc.ey;
  stress(p, hc, ex, a, g, s, ht, q);
  int n = 1;
  if (fabs(s[1]) <= tol) return n;
  double fa = s[1], b = a, fb = fa;
  const double dir = fa > 0.0 ? -1.0 : 1.0;
  double h = fabs(fa) / p.Ec;
  if (h < 1.0e-10) h = 1.0e-10;
  for (;;) {
    b = a + dir * h;
    stress(p, hc, ex, b, g, s, ht, q); n++;
    fb = s[1];
    if (fabs(fb) <= tol) return n;
    if (fa * fb < 0.0) break;
    a = b; fa = fb;
    h *= 1.5;
    if (n > 200 || !(fabs(b) < 1.0e3)) return -1;
  }
  // bracket [a, b]: Illinois false position, bisection whenever it is too slow
  int side = 0;
  for (int i = 0; i < 200; i++) {
    double w = fabs(b - a);
    double x = (i % 4 == 3) ? 0.5 * (a + b) : (a * fb - b * fa) / (fb - fa);
    if (!((x - a) * (x - b) < 0.0)) x = 0.5 * (a + b);
    stress(p, hc, ex, x, g, s, ht, q); n++;
    double fx = s[1];
    if (fabs(fx) <= tol || w <= 1.0e-15 * (1.0 + fabs(x))) return n;
    if (fx * fb < 0.0) { a = b; fa = fb; b = x; fb = fx; side = 0; }
    else { b = x; fb = fx; if (++side > 0) fa *= 0.5; }
  }
  return -1;
}

// Condensed algorithmic tangent d(sx, txy)/d(ex, g), column-wise central differences
inline void tangent(const Param &p, const Hist &hc, double ex, double ey, double g, double D[2][2])
{
  const double d = 1.0e-8;
  double C[3][3], e[3] = {ex, ey, g}, sp[3], sm[3];
  Hist h;
  for (int j = 0; j < 3; j++) {
    double x = e[j];
    e[j] = x + d; stress(p, hc, e[0], e[1], e[2], sp, h);
    e[j] = x - d; stress(p, hc, e[0], e[1], e[2], sm, h);
    e[j] = x;
    for (int i = 0; i < 3; i++) C[i][j] = (sp[i] - sm[i]) / (2.0 * d);
  }
  double y = C[1][1], ymin = 1.0e-6 * p.Ec;
  if (y < ymin) y = ymin;
  D[0][0] = C[0][0] - C[0][1] * C[1][0] / y;
  D[0][1] = C[0][2] - C[0][1] * C[1][2] / y;
  D[1][0] = C[2][0] - C[2][1] * C[1][0] / y;
  D[1][1] = C[2][2] - C[2][1] * C[1][2] / y;
}

} // namespace mcft

#endif
