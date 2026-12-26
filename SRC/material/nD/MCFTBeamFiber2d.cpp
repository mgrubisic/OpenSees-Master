/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
**          Pacific Earthquake Engineering Research Center            **
**                                                                    **
**                                                                    **
** (C) Copyright 1999, The Regents of the University of California    **
** All Rights Reserved.                                               **
**                                                                    **
** Commercial use of this program without express permission of the   **
** University of California, Berkeley, is strictly prohibited.  See   **
** file 'COPYRIGHT'  in main directory for information on usage and   **
** redistribution,  and for a DISCLAIMER OF ALL WARRANTIES.           **
**                                                                    **
** Developed by:                                                      **
**   Frank McKenna (fmckenna@ce.berkeley.edu)                         **
**   Gregory L. Fenves (fenves@ce.berkeley.edu)                       **
**   Filip C. Filippou (filippou@ce.berkeley.edu)                     **
**                                                                    **
** ****************************************************************** */

// Description: implementation of MCFTBeamFiber2d, see MCFTBeamFiber2d.h.

#include <MCFTBeamFiber2d.h>
#include <Channel.h>
#include <FEM_ObjectBroker.h>
#include <ID.h>
#include <Information.h>
#include <MaterialResponse.h>
#include <OPS_Globals.h>
#include <classTags.h>
#include <elementAPI.h>
#include <string.h>

Vector MCFTBeamFiber2d::stress(2);
Vector MCFTBeamFiber2d::strain(2);
Matrix MCFTBeamFiber2d::tangent(2,2);

static const mcft::Hist zeroHist = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};

// nDMaterial MCFTBeamFiber2d tag fc epsc0 Ec ft rhoy Ey fyy by
//   <-epscu epscu> <-fcres ratio> <-epsft epsft> <-rhox rhox Ex fyx bx>
//   <-softening type> <-dowel Gd taud> <-dowelAxial> <-dowelSoft gams ratio>
//   <-crackSlip lag Cs> <-rho rho>
// softening type: 0 none, 1 Vecchio-Collins 1986 (default), 2 Vecchio-Collins 1993 (e1/e2 form);
// -noSoftening is the same as -softening 0
// dowelSoft: strength taud*(ratio + (1 - ratio)*exp(-k/gams)), k = accumulated plastic shear strain
// crackSlip: rotation lag in degrees (0 < lag <= 22.5) and factor Cs of -softening 2 (DSFM: 0.55)
void *OPS_MCFTBeamFiber2d(void)
{
  if (OPS_GetNumRemainingInputArgs() < 9) {
    opserr << "WARNING insufficient arguments\n"
           << "Want: nDMaterial MCFTBeamFiber2d tag fc epsc0 Ec ft rhoy Ey fyy by "
           << "<-epscu epscu> <-fcres ratio> <-epsft epsft> <-rhox rhox Ex fyx bx> "
           << "<-softening type> <-dowel Gd taud> <-dowelAxial> "
           << "<-dowelSoft gams ratio> <-crackSlip lag Cs> <-rho rho>\n";
    return 0;
  }

  int tag, num = 1;
  if (OPS_GetIntInput(&num, &tag) < 0) {
    opserr << "WARNING invalid tag for nDMaterial MCFTBeamFiber2d\n";
    return 0;
  }
  double d[8];
  num = 8;
  if (OPS_GetDoubleInput(&num, d) < 0) {
    opserr << "WARNING invalid data for nDMaterial MCFTBeamFiber2d " << tag << endln;
    return 0;
  }

  mcft::Param p;
  p.fc = fabs(d[0]); p.e0 = fabs(d[1]); p.Ec = d[2]; p.ft = d[3];
  p.ry = d[4]; p.Ey = d[5]; p.fyy = d[6]; p.by = d[7];
  p.rx = 0.0; p.Ex = 0.0; p.fyx = 0.0; p.bx = 0.0;
  p.ecu = 2.5*p.e0; p.res = 0.1; p.soft = 1;
  p.Gd = 0.0; p.td = 0.0; p.dax = 0;
  p.ks = 0.0; p.rd = 1.0; p.lag = 0.0; p.cs = 1.0;
  bool soften = false, slip = false;
  p.ef = p.Ec > 0.0 ? 10.0*p.ft/p.Ec : 0.0;
  double rho = 0.0;

  while (OPS_GetNumRemainingInputArgs() > 0) {
    char name[32];                       // the string buffer may be reused by the interpreter
    strncpy(name, OPS_GetString(), 31);
    name[31] = '\0';
    const char *opt = name;
    double *v = 0;
    double x[4];
    num = 1;
    if (strcmp(opt, "-epscu") == 0) v = &p.ecu;
    else if (strcmp(opt, "-fcres") == 0) v = &p.res;
    else if (strcmp(opt, "-epsft") == 0) v = &p.ef;
    else if (strcmp(opt, "-rho") == 0) v = &rho;
    else if (strcmp(opt, "-rhox") == 0) { v = x; num = 4; }
    else if (strcmp(opt, "-dowel") == 0) { v = x; num = 2; }
    else if (strcmp(opt, "-dowelSoft") == 0) { v = x; num = 2; soften = true; }
    else if (strcmp(opt, "-crackSlip") == 0) { v = x; num = 2; slip = true; }
    else if (strcmp(opt, "-noSoftening") == 0) { p.soft = 0; continue; }
    else if (strcmp(opt, "-dowelAxial") == 0) { p.dax = 1; continue; }
    else if (strcmp(opt, "-softening") == 0) {
      if (OPS_GetNumRemainingInputArgs() < 1 || OPS_GetIntInput(&num, &p.soft) < 0 || p.soft < 0 || p.soft > 2) {
        opserr << "WARNING nDMaterial MCFTBeamFiber2d " << tag << ": -softening needs 0, 1 or 2\n";
        return 0;
      }
      continue;
    }
    else {
      opserr << "WARNING nDMaterial MCFTBeamFiber2d " << tag << ": unknown option " << opt << endln;
      return 0;
    }
    int nx = (v == x) ? num : 0;
    if (OPS_GetNumRemainingInputArgs() < num || OPS_GetDoubleInput(&num, v) < 0) {
      opserr << "WARNING nDMaterial MCFTBeamFiber2d " << tag << ": invalid value for " << opt << endln;
      return 0;
    }
    if (strcmp(name, "-dowel") == 0) { p.Gd = x[0]; p.td = x[1]; }
    if (strcmp(name, "-dowelSoft") == 0) { p.ks = x[0]; p.rd = x[1]; }
    if (strcmp(name, "-crackSlip") == 0) { p.lag = x[0]*3.14159265358979323846/180.0; p.cs = x[1]; }
    if (nx == 4) { p.rx = x[0]; p.Ex = x[1]; p.fyx = x[2]; p.bx = x[3]; }
  }
  p.ecu = fabs(p.ecu);
  if (p.dax && (p.Gd <= 0.0 || p.rx <= 0.0)) {
    opserr << "WARNING nDMaterial MCFTBeamFiber2d " << tag << ": -dowelAxial needs -dowel and -rhox\n";
    return 0;
  }

  if (soften && (p.Gd <= 0.0 || p.ks <= 0.0 || p.rd < 0.0 || p.rd > 1.0 || p.Gd*p.ks <= (1.0 - p.rd)*p.td)) {
    opserr << "WARNING nDMaterial MCFTBeamFiber2d " << tag << ": -dowelSoft needs -dowel, gams > 0, "
           << "0 <= ratio <= 1 and Gd*gams > (1 - ratio)*taud (no snap-back)\n";
    return 0;
  }
  if (slip && (p.lag <= 0.0 || p.lag > 0.3927 || p.cs <= 0.0 || p.cs > 1.0 || (p.cs < 1.0 && p.soft != 2))) {
    opserr << "WARNING nDMaterial MCFTBeamFiber2d " << tag << ": -crackSlip needs 0 < lag <= 22.5 degrees, "
           << "0 < Cs <= 1, and -softening 2 if Cs < 1\n";
    return 0;
  }

  if (p.fc <= 0.0 || p.e0 <= 0.0 || p.Ec*p.e0 < p.fc || p.ft <= 0.0 || p.ef <= 0.0 ||
      p.ecu <= p.e0 || p.res < 0.0 || p.res > 1.0 || p.ry < 0.0 || p.rx < 0.0 ||
      p.Gd < 0.0 || p.td < 0.0 || p.by < 0.0 || p.by >= 1.0 || p.bx < 0.0 || p.bx >= 1.0 ||
      (p.ry > 0.0 && (p.Ey <= 0.0 || p.fyy <= 0.0)) || (p.rx > 0.0 && (p.Ex <= 0.0 || p.fyx <= 0.0))) {
    opserr << "WARNING nDMaterial MCFTBeamFiber2d " << tag << ": inadmissible data; required: "
           << "fc, epsc0, ft, epsft > 0, Ec*epsc0 >= fc, epscu > epsc0, 0 <= fcres <= 1, "
           << "rho >= 0, 0 <= b < 1, E and fy > 0\n";
    return 0;
  }
  return new MCFTBeamFiber2d(tag, p, rho);
}

MCFTBeamFiber2d::MCFTBeamFiber2d(int tag, const mcft::Param &par, double r)
  :NDMaterial(tag, ND_TAG_MCFTBeamFiber2d), p(par), rho(r)
{
  this->revertToStart();
}

MCFTBeamFiber2d::MCFTBeamFiber2d(void)
  :NDMaterial(0, ND_TAG_MCFTBeamFiber2d), p(), rho(0.0)
{
  this->revertToStart();
}

MCFTBeamFiber2d::~MCFTBeamFiber2d(void)
{
}

int
MCFTBeamFiber2d::setTrialStrain(const Vector &e)
{
  eT[0] = e(0);
  eT[1] = e(1);
  if (mcft::condense(p, C, eT[0], eT[1], sT, T) < 0) {
    opserr << "WARNING MCFTBeamFiber2d::setTrialStrain - no transverse equilibrium, tag "
           << this->getTag() << ", e11 = " << eT[0] << ", g12 = " << eT[1] << endln;
    return -1;
  }
  return 0;
}

int
MCFTBeamFiber2d::setTrialStrain(const Vector &e, const Vector &rate)
{
  return this->setTrialStrain(e);
}

int
MCFTBeamFiber2d::setTrialStrainIncr(const Vector &de)
{
  static Vector e(2);
  e(0) = eT[0] + de(0);
  e(1) = eT[1] + de(1);
  return this->setTrialStrain(e);
}

int
MCFTBeamFiber2d::setTrialStrainIncr(const Vector &de, const Vector &rate)
{
  return this->setTrialStrainIncr(de);
}

const Vector &
MCFTBeamFiber2d::getStrain(void)
{
  strain(0) = eT[0];
  strain(1) = eT[1];
  return strain;
}

const Vector &
MCFTBeamFiber2d::getStress(void)
{
  stress(0) = sT[0];
  stress(1) = sT[2];
  return stress;
}

const Matrix &
MCFTBeamFiber2d::getTangent(void)
{
  double D[2][2];
  mcft::tangent(p, C, eT[0], T.ey, eT[1], D);
  for (int i = 0; i < 2; i++)
    for (int j = 0; j < 2; j++)
      tangent(i,j) = D[i][j];
  return tangent;
}

const Matrix &
MCFTBeamFiber2d::getInitialTangent(void)
{
  tangent.Zero();
  tangent(0,0) = p.Ec + p.rx*p.Ex;
  tangent(1,1) = 0.5*p.Ec;
  return tangent;
}

int
MCFTBeamFiber2d::commitState(void)
{
  C = T;
  eC[0] = eT[0];
  eC[1] = eT[1];
  return 0;
}

int
MCFTBeamFiber2d::revertToLastCommit(void)
{
  eT[0] = eC[0];
  eT[1] = eC[1];
  mcft::stress(p, C, eT[0], C.ey, eT[1], sT, T);
  return 0;
}

int
MCFTBeamFiber2d::revertToStart(void)
{
  C = zeroHist;
  T = zeroHist;
  eC[0] = eC[1] = eT[0] = eT[1] = 0.0;
  sT[0] = sT[1] = sT[2] = 0.0;
  return 0;
}

NDMaterial *
MCFTBeamFiber2d::getCopy(void)
{
  MCFTBeamFiber2d *m = new MCFTBeamFiber2d(this->getTag(), p, rho);
  m->C = C;
  m->T = T;
  for (int i = 0; i < 2; i++) { m->eC[i] = eC[i]; m->eT[i] = eT[i]; }
  for (int i = 0; i < 3; i++) m->sT[i] = sT[i];
  return m;
}

NDMaterial *
MCFTBeamFiber2d::getCopy(const char *type)
{
  if (strcmp(type, "BeamFiber2d") == 0)
    return this->getCopy();
  opserr << "MCFTBeamFiber2d::getCopy - only type BeamFiber2d is available, not " << type << endln;
  return 0;
}

void
MCFTBeamFiber2d::Print(OPS_Stream &s, int flag)
{
  s << "MCFTBeamFiber2d, tag: " << this->getTag() << endln;
  s << "  concrete: fc " << p.fc << ", epsc0 " << p.e0 << ", Ec " << p.Ec << ", ft " << p.ft
    << ", epscu " << p.ecu << ", residual " << p.res << ", epsft " << p.ef
    << ", compression softening " << p.soft << endln;
  s << "  steel y: rho " << p.ry << ", E " << p.Ey << ", fy " << p.fyy << ", b " << p.by << endln;
  s << "  steel x: rho " << p.rx << ", E " << p.Ex << ", fy " << p.fyx << ", b " << p.bx
    << "; dowel: G " << p.Gd << ", strength " << p.td << ", axial reduction " << p.dax
    << ", decay strain " << p.ks << ", residual ratio " << p.rd << endln;
  s << "  crack slip: lag " << p.lag << " rad, Cs " << p.cs << endln;
}

int
MCFTBeamFiber2d::sendSelf(int commitTag, Channel &theChannel)
{
  static Vector data(35);
  const double v[35] = {double(this->getTag()), rho, p.fc, p.e0, p.Ec, p.ft, p.ecu, p.res, p.ef,
                        p.ry, p.Ey, p.fyy, p.by, p.rx, p.Ex, p.fyx, p.bx, double(p.soft),
                        C.kt, C.kc, C.epx, C.epy, C.ey, eC[0], eC[1],
                        p.Gd, p.td, double(p.dax), C.gp,
                        p.ks, p.rd, p.lag, p.cs, C.gk, C.ts};
  for (int i = 0; i < 35; i++)
    data(i) = v[i];
  int res = theChannel.sendVector(this->getDbTag(), commitTag, data);
  if (res < 0)
    opserr << "MCFTBeamFiber2d::sendSelf - failed to send data\n";
  return res;
}

int
MCFTBeamFiber2d::recvSelf(int commitTag, Channel &theChannel, FEM_ObjectBroker &theBroker)
{
  static Vector data(35);
  int res = theChannel.recvVector(this->getDbTag(), commitTag, data);
  if (res < 0) {
    opserr << "MCFTBeamFiber2d::recvSelf - failed to receive data\n";
    return res;
  }
  this->setTag(int(data(0)));
  rho = data(1);
  p.fc = data(2); p.e0 = data(3); p.Ec = data(4); p.ft = data(5);
  p.ecu = data(6); p.res = data(7); p.ef = data(8);
  p.ry = data(9); p.Ey = data(10); p.fyy = data(11); p.by = data(12);
  p.rx = data(13); p.Ex = data(14); p.fyx = data(15); p.bx = data(16);
  p.soft = int(data(17));
  C.kt = data(18); C.kc = data(19); C.epx = data(20); C.epy = data(21); C.ey = data(22);
  eC[0] = data(23); eC[1] = data(24);
  p.Gd = data(25); p.td = data(26); p.dax = int(data(27)); C.gp = data(28);
  p.ks = data(29); p.rd = data(30); p.lag = data(31); p.cs = data(32); C.gk = data(33); C.ts = data(34);
  return this->revertToLastCommit();
}

Response *
MCFTBeamFiber2d::setResponse(const char **argv, int argc, OPS_Stream &s)
{
  // e11, e22, g12, e1, e2, s1, s2, theta, fsx, fsy, max tensile, max compressive principal strain,
  // softening factor beta, dowel shear stress, direction of the principal stresses, slip strain,
  // accumulated plastic shear strain of the dowel; e1 and e2 are net of crack slip
  if (argc > 0 && strcmp(argv[0], "state") == 0) {
    static Vector v(17);
    return new MaterialResponse(this, 101, v);
  }
  return NDMaterial::setResponse(argv, argc, s);
}

int
MCFTBeamFiber2d::getResponse(int responseID, Information &matInfo)
{
  if (responseID == 101) {
    static Vector v(17);
    double s[3];
    mcft::Hist h;
    mcft::Point q;
    mcft::stress(p, C, eT[0], T.ey, eT[1], s, h, &q);
    v(0) = eT[0]; v(1) = T.ey; v(2) = eT[1];
    v(3) = q.e1; v(4) = q.e2; v(5) = q.s1; v(6) = q.s2; v(7) = q.theta;
    v(8) = q.fsx; v(9) = q.fsy; v(10) = h.kt; v(11) = h.kc;
    v(12) = q.beta; v(13) = q.tdw;
    v(14) = q.thetas; v(15) = q.gs; v(16) = h.gk;
    return matInfo.setVector(v);
  }
  return NDMaterial::getResponse(responseID, matInfo);
}
