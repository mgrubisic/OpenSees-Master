//===----------------------------------------------------------------------===//
//
//                                   xara
//                              https://xara.so
//
//===----------------------------------------------------------------------===//
// Ported from OpenSees/xara with OPS_BoucWenMG parser, normalized stressY fix,
// and full sendSelf/recvSelf serialization.
//
#ifndef _USE_MATH_DEFINES
#define _USE_MATH_DEFINES
#endif
#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <numeric>
#include <string>

#include <Channel.h>
#include <FEM_ObjectBroker.h>
#include <ID.h>
#include <Vector.h>
#include <OPS_Globals.h>
#include <elementAPI.h>
#include <classTags.h>
#include "BoucWenMG.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

// Syntax (positional or keyword):
//   uniaxialMaterial('BoucWenMG', tag, eta, k0, sy0, sig, lam, mup, sigp,
//                    rsmax, n, alpha, alpha1, alpha2, betam1)
void *OPS_BoucWenMG()
{
  if (OPS_GetNumRemainingInputArgs() < 14) {
    opserr << "WARNING insufficient arguments for BoucWenMG\n"
           << "Want: uniaxialMaterial BoucWenMG tag? eta? k0? sy0? sig? lam? "
              "mup? sigp? rsmax? n? alpha? alpha1? alpha2? betam1?\n";
    return nullptr;
  }

  int tag = 0;
  int one = 1;
  if (OPS_GetIntInput(&one, &tag) < 0) {
    opserr << "WARNING BoucWenMG: invalid tag\n";
    return nullptr;
  }

  BoucWenMG::Params params{};
  bool set[13] = {false};
  double *ptrs[13] = {
    &params.eta, &params.k0, &params.sy0, &params.sig, &params.lam,
    &params.mup, &params.sigp, &params.rsmax, &params.n, &params.alpha,
    &params.alpha1, &params.alpha2, &params.betam1
  };
  const char *keys[13] = {
    "-eta", "-k0", "-sy0", "-sig", "-lam",
    "-mup", "-sigp", "-rsmax", "-n", "-alpha",
    "-alpha1", "-alpha2", "-betam1"
  };

  int posIdx = 0;
  while (OPS_GetNumRemainingInputArgs() > 0) {
    double val = 0.0;
    if (OPS_GetDoubleInput(&one, &val) == 0) {
      while (posIdx < 13 && set[posIdx])
        ++posIdx;
      if (posIdx >= 13) {
        opserr << "WARNING BoucWenMG: too many positional arguments\n";
        return nullptr;
      }
      *ptrs[posIdx] = val;
      set[posIdx] = true;
      ++posIdx;
    } else {
      OPS_ResetCurrentInputArg(-1);
      const char *opt = OPS_GetString();
      if (opt == nullptr)
        return nullptr;
      int found = -1;
      for (int k = 0; k < 13; ++k) {
        if (strcmp(opt, keys[k]) == 0) {
          found = k;
          break;
        }
      }
      if (found < 0) {
        opserr << "WARNING BoucWenMG: unknown option '" << opt << "'\n";
        return nullptr;
      }
      if (OPS_GetDoubleInput(&one, ptrs[found]) < 0) {
        opserr << "WARNING BoucWenMG: invalid value for " << opt << "\n";
        return nullptr;
      }
      set[found] = true;
    }
  }

  for (int k = 0; k < 13; ++k) {
    if (!set[k]) {
      opserr << "WARNING BoucWenMG: missing required parameter " << keys[k] << "\n";
      return nullptr;
    }
  }

  params.eta2 = 1.0 - params.eta;
  return new BoucWenMG(tag, params);
}

BoucWenMG::BoucWenMG(int tag, const Params &params_in)
  : UniaxialMaterial(tag, MAT_TAG_BoucWenMG), params(params_in)
{
  cState.stiffness = params.k0;
  tState.stiffness = params.k0;
  revertToStart();
}

BoucWenMG::BoucWenMG()
  : UniaxialMaterial(0, MAT_TAG_BoucWenMG), params{}
{
  revertToStart();
}

UniaxialMaterial *
BoucWenMG::getCopy()
{
  return new BoucWenMG(getTag(), params);
}

int
BoucWenMG::revertToStart()
{
  cState = State();
  tState = State();
  cState.stiffness = params.k0;
  tState.stiffness = params.k0;
  cState.stressY   = 1.0; // Normalized yield stress
  tState.stressY   = 1.0;
  convFlag = true;
  return 0;
}

int
BoucWenMG::revertToLastCommit()
{
  tState = cState;
  return 0;
}

int
BoucWenMG::commitState()
{
  cState = tState;
  return 0;
}

double BoucWenMG::getStrain()         { return tState.strain; }
double BoucWenMG::getInitialTangent() { return params.k0; }
double BoucWenMG::getStress()         { return tState.stress; }
double BoucWenMG::getTangent()        { return tState.stiffness; }

int
BoucWenMG::setTrialStrain(double tstrain)
{
  convFlag = true;

  // (1) Model Parameters
  double kTrue  = params.k0;
  double syTrue = params.sy0;
  double eyTrue = syTrue / kTrue;

  double k0  = 1.0; // Normalized stiffness
  double sy0 = 1.0; // Normalized yield stress

  double eta1  = params.eta;
  double eta2  = params.eta2;
  double n     = params.n;
  double alpha = params.alpha;

  double sig   = params.sig;
  double lam   = params.lam;
  double mup   = params.mup;
  double sigp  = params.sigp;
  double rsmax = params.rsmax;

  double alpha1 = params.alpha1;
  double alpha2 = params.alpha2;
  double betam1 = params.betam1;

  // (2) Load committed state variables
  double stressEl  = cState.stressEl;
  double stressSt  = cState.stressSt;
  double stressY   = cState.stressY;
  double stressSig = sig * stressY;
  double stressBar = lam * stressY;

  double kEl     = alpha * k0;
  double rk      = cState.rk;
  double rkmin   = cState.rkmin;
  double h       = cState.h;
  double emaxPos = cState.emaxPos;
  double emaxNeg = cState.emaxNeg;
  double emax    = cState.emax;
  double rs      = cState.rs;

  int regime = cState.regime;
  auto thetaMaxPos  = cState.thetaMaxPos;
  auto thetaMaxNeg  = cState.thetaMaxNeg;
  auto momentMaxPos = cState.momentMaxPos;
  auto momentMaxNeg = cState.momentMaxNeg;
  double k2 = cState.k2;

  // Normalize responses
  double cStress   = cState.stress / syTrue;
  double strainI   = cState.strain / eyTrue;
  double strainIp1 = tstrain / eyTrue;
  double dStrain   = strainIp1 - strainI;

  // Define regime
  if (cStress * dStrain < 0.0 && regime == 0) {
    regime = 1;
    if (cStress > 0.0) {
      thetaMaxPos  = {strainI, strainI};
      momentMaxPos = {cStress, cStress};
    } else {
      thetaMaxNeg  = {strainI, strainI};
      momentMaxNeg = {cStress, cStress};
    }
  }

  if (regime == 1 && cStress > 0.0 && dStrain > 0.0 && strainIp1 > 0.0) {
    regime = 2;
    thetaMaxPos[0]  = strainI;
    momentMaxPos[0] = cStress;
    k2 = (thetaMaxPos[1] - thetaMaxPos[0]) != 0.0
       ? (momentMaxPos[1] - momentMaxPos[0]) / (thetaMaxPos[1] - thetaMaxPos[0])
       : k0;
  } else if (regime == 1 && cStress < 0.0 && dStrain < 0.0 && strainIp1 < 0.0) {
    regime = 2;
    thetaMaxNeg[0]  = strainI;
    momentMaxNeg[0] = cStress;
    k2 = (thetaMaxNeg[1] - thetaMaxNeg[0]) != 0.0
       ? (momentMaxNeg[1] - momentMaxNeg[0]) / (thetaMaxNeg[1] - thetaMaxNeg[0])
       : k0;
  }

  double k;
  double Tz = stressSt;
  if (regime == 0 || regime == 1) {
    double TzOld = Tz;
    double TzNew = Tz + 0.01;
    int count = 0;
    const int maxIter = 500;
    double kh = (rk - alpha) * k0;
    double ks = 1000.0;

    while (std::fabs(TzOld - TzNew) > 1e-6 && count < maxIter) {
      double A = 1.0 - (eta1 * std::copysign(1.0, Tz * dStrain) + eta2) *
                 std::pow(std::fabs(Tz / stressY), n);
      kh = (rk - alpha) * k0 * A;
      double s = std::max(rs * (emaxPos - emaxNeg), 0.0001);
      double B = std::exp(-0.5 * std::pow((Tz - stressBar * std::copysign(1.0, dStrain)) / stressSig, 2));
      if (B < 1e-20)
        B = 1e-20;

      ks = std::min(std::pow((1.0 / std::sqrt(2.0 * M_PI)) * (s / stressSig) * B, -1.0), 1000.0);
      double kr = (kh * ks) / (kh + ks);
      double f  = kr * dStrain - Tz + stressSt;

      double A_z = -(eta1 * std::copysign(1.0, Tz * dStrain) + eta2) * n *
                   std::pow(std::fabs(Tz / stressY), n - 1.0) * std::copysign(1.0, Tz / stressY) / stressY;
      double B_z  = -(Tz - stressBar * std::copysign(1.0, dStrain)) * B / (stressSig * stressSig);
      double ks_z = -(std::sqrt(2.0 * M_PI) * stressSig / s) * (B * B) * B_z;
      double kh_z = (rk - alpha) * k0 * A_z;
      double kr_z = (kh_z * ks * ks + ks_z * kh * kh) / ((kh + ks) * (kh + ks));
      double f_z  = -1.0 + kr_z * dStrain;

      TzNew = Tz - f / f_z;
      TzOld = Tz;
      Tz    = TzNew;
      count++;

      if (std::isnan(Tz))
        Tz = 0.001;

      if (count == maxIter) {
        opserr << "Failed to converge in BoucWenMG::setTrialStrain()\n";
        convFlag = false;
      }
    }

    if (std::fabs(kh + ks) > std::numeric_limits<double>::epsilon()) {
      k = kEl + (kh * ks) / (kh + ks);
    } else {
      k = k0;
      opserr << "BoucWenMG: invalid stiffness calculation (division by zero)\n";
    }
  } else {
    k = k2;
  }

  double tStress = k * dStrain + cStress;
  stressEl = stressEl + kEl * dStrain;
  stressSt = tStress - stressEl;

  if (regime == 2) {
    if (tStress > 0.0 && dStrain > 0.0 && tStress > momentMaxPos[1]) {
      regime = 0;
      tStress = 0.1 * tStress + 0.9 * momentMaxPos[1];
    } else if (tStress > 0.0 && dStrain < 0.0 && tStress < momentMaxPos[0]) {
      regime = 1;
      momentMaxPos[0] = cStress;
    } else if (tStress < 0.0 && dStrain < 0.0 && tStress < momentMaxNeg[1]) {
      regime = 0;
      tStress = 0.1 * tStress + 0.9 * momentMaxNeg[1];
    } else if (tStress < 0.0 && dStrain > 0.0 && tStress > momentMaxNeg[0]) {
      regime = 1;
      momentMaxNeg[0] = cStress;
    }
  }

  if (tStress * strainIp1 < 0.0)
    regime = 0;

  // Stiffness degradation
  double rkTrial = (std::abs(tStress) + alpha1 * stressY) /
                   (k0 * std::abs(strainI) + alpha1 * stressY);
  rkmin = std::min(rkTrial, rkmin);
  rk = rkTrial + (1.0 - alpha2) * (rkmin - rkTrial);

  // Strength degradation
  double dh = tStress * dStrain;
  h = h + dh;
  stressY = sy0 / (1.0 + betam1 * std::max(0.0, h));
  emaxPos = std::max(emaxPos, strainI);
  emaxNeg = std::min(emaxNeg, strainI);

  if (std::abs(strainI) - emax > 0.0) {
    double drs = (1.0 / (std::sqrt(2.0 * M_PI) * sigp)) *
                 std::exp(-0.5 * std::pow((emax - mup) / sigp, 2)) *
                 (std::abs(strainI) - emax);
    rs = rs + drs * rsmax;
    emax = std::abs(strainI);
  }

  // De-normalize
  k = k * kTrue;
  tStress = tStress * syTrue;
  double tStrain = strainIp1 * eyTrue;

  tState.strain       = tStrain;
  tState.stress       = tStress;
  tState.stiffness    = k;
  tState.z            = Tz;
  tState.h            = h;
  tState.stressEl     = stressEl;
  tState.stressSt     = stressSt;
  tState.stressY      = stressY;
  tState.rs           = rs;
  tState.rk           = rk;
  tState.rkmin        = rkmin;
  tState.emaxPos      = emaxPos;
  tState.emaxNeg      = emaxNeg;
  tState.emax         = emax;
  tState.regime       = regime;
  tState.thetaMaxPos  = thetaMaxPos;
  tState.thetaMaxNeg  = thetaMaxNeg;
  tState.momentMaxPos = momentMaxPos;
  tState.momentMaxNeg = momentMaxNeg;
  tState.k2           = k2;

  return convFlag ? 0 : -1;
}

int
BoucWenMG::sendSelf(int cTag, Channel &theChannel)
{
  Vector data(39);
  int i = 0;
  data(i++) = this->getTag();
  data(i++) = params.eta;
  data(i++) = params.eta2;
  data(i++) = params.k0;
  data(i++) = params.sy0;
  data(i++) = params.sig;
  data(i++) = params.lam;
  data(i++) = params.mup;
  data(i++) = params.sigp;
  data(i++) = params.rsmax;
  data(i++) = params.n;
  data(i++) = params.alpha;
  data(i++) = params.alpha1;
  data(i++) = params.alpha2;
  data(i++) = params.betam1;

  data(i++) = cState.strain;
  data(i++) = cState.stress;
  data(i++) = cState.stiffness;
  data(i++) = cState.z;
  data(i++) = cState.h;
  data(i++) = cState.stressEl;
  data(i++) = cState.stressSt;
  data(i++) = cState.stressY;
  data(i++) = cState.rs;
  data(i++) = cState.rk;
  data(i++) = cState.rkmin;
  data(i++) = cState.emaxPos;
  data(i++) = cState.emaxNeg;
  data(i++) = cState.emax;
  data(i++) = static_cast<double>(cState.regime);
  data(i++) = cState.thetaMaxPos[0];
  data(i++) = cState.thetaMaxPos[1];
  data(i++) = cState.thetaMaxNeg[0];
  data(i++) = cState.thetaMaxNeg[1];
  data(i++) = cState.momentMaxPos[0];
  data(i++) = cState.momentMaxPos[1];
  data(i++) = cState.momentMaxNeg[0];
  data(i++) = cState.momentMaxNeg[1];
  data(i++) = cState.k2;

  return theChannel.sendVector(this->getDbTag(), cTag, data);
}

int
BoucWenMG::recvSelf(int cTag, Channel &theChannel, FEM_ObjectBroker &)
{
  Vector data(39);
  if (theChannel.recvVector(this->getDbTag(), cTag, data) < 0)
    return -1;

  int i = 0;
  this->setTag(static_cast<int>(data(i++)));
  params.eta    = data(i++);
  params.eta2   = data(i++);
  params.k0     = data(i++);
  params.sy0    = data(i++);
  params.sig    = data(i++);
  params.lam    = data(i++);
  params.mup    = data(i++);
  params.sigp   = data(i++);
  params.rsmax  = data(i++);
  params.n      = data(i++);
  params.alpha  = data(i++);
  params.alpha1 = data(i++);
  params.alpha2 = data(i++);
  params.betam1 = data(i++);

  cState.strain          = data(i++);
  cState.stress          = data(i++);
  cState.stiffness       = data(i++);
  cState.z               = data(i++);
  cState.h               = data(i++);
  cState.stressEl        = data(i++);
  cState.stressSt        = data(i++);
  cState.stressY         = data(i++);
  cState.rs              = data(i++);
  cState.rk              = data(i++);
  cState.rkmin           = data(i++);
  cState.emaxPos         = data(i++);
  cState.emaxNeg         = data(i++);
  cState.emax            = data(i++);
  cState.regime          = static_cast<int>(data(i++));
  cState.thetaMaxPos[0]  = data(i++);
  cState.thetaMaxPos[1]  = data(i++);
  cState.thetaMaxNeg[0]  = data(i++);
  cState.thetaMaxNeg[1]  = data(i++);
  cState.momentMaxPos[0] = data(i++);
  cState.momentMaxPos[1] = data(i++);
  cState.momentMaxNeg[0] = data(i++);
  cState.momentMaxNeg[1] = data(i++);
  cState.k2              = data(i++);

  tState = cState;
  return 0;
}

void
BoucWenMG::Print(OPS_Stream &s, int flag)
{
  if (flag == OPS_PRINT_PRINTMODEL_JSON) {
    s << "\t\t{";
    s << "\"name\": \"" << this->getTag() << "\", ";
    s << "\"type\": \"" << this->getClassType() << "\", ";
    s << "\"eta\": "    << params.eta << ", ";
    s << "\"eta2\": "   << params.eta2 << ", ";
    s << "\"k0\": "     << params.k0 << ", ";
    s << "\"sy0\": "    << params.sy0 << ", ";
    s << "\"sig\": "    << params.sig << ", ";
    s << "\"lam\": "    << params.lam << ", ";
    s << "\"mup\": "    << params.mup << ", ";
    s << "\"sigp\": "   << params.sigp << ", ";
    s << "\"rsmax\": "  << params.rsmax << ", ";
    s << "\"n\": "      << params.n << ", ";
    s << "\"alpha\": "  << params.alpha << ", ";
    s << "\"alpha1\": " << params.alpha1 << ", ";
    s << "\"alpha2\": " << params.alpha2 << ", ";
    s << "\"betam1\": " << params.betam1;
    s << "}";
  } else {
    s << "BoucWenMG, tag: " << this->getTag() << "\n"
      << "  k0: " << params.k0 << " sy0: " << params.sy0 << "\n";
  }
}
