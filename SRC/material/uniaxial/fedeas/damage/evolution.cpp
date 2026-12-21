/* ============================================================================
 * FEDEASLab - Release 5.1, July 2020
 * Matlab Finite Elements for Design, Evaluation and Analysis of Structures
 * Professor Filip C. Filippou (filippou@berkeley.edu)
 * Department of Civil and Environmental Engineering, UC Berkeley
 * Copyright(c) 1998-2021. The Regents of the University of California.
 * All Rights Reserved.
 * ============================================================================
 * Adapted from MATLAB source code by Claudio Perez                     07/2021
 */

#include "DegradingUniaxialWrapper.h"
#include "distributions.h"

struct DmgResp
dmglib_none(double x, struct DmgEvol dp, struct DmgFrac Frac)
{
  (void)x; (void)dp; (void)Frac;
  struct DmgResp resp = {0.0, 0.0};
  return resp;
}

struct DmgResp
dmglib_MBeta(double x, struct DmgEvol dp, struct DmgFrac Frac)
{
  double y, dydx;
  double a, b, psiF, psiU;

  if (dp.theParam[0] > 1.0) {
    a = dp.theParam[1];
    b = dp.theParam[0] * dp.theParam[1];
  } else {
    a = dp.theParam[1] / dp.theParam[0];
    b = dp.theParam[1];
  }

  if (Frac.Activ) {
    psiF = Frac.psiF;
    psiU = Frac.psiU;
    if (x <= psiF) {
      y = betacdf(x, a, b);
      dydx = betapdf(x, a, b);
    } else if (x <= psiU) {
      const double yF = betacdf(psiF, a, b);
      y = yF + (x - psiF) / (psiU - psiF) * (1.0 - yF);
      dydx = (1.0 - yF) / (psiU - psiF);
    } else {
      y = 1.0;
      dydx = 0.0;
    }
  } else {
    y = betacdf(x, a, b);
    dydx = betapdf(x, a, b);
  }

  struct DmgResp resp = {y, dydx};
  return resp;
}

struct DmgResp
dmglib_OBeta(double x, struct DmgEvol dp, struct DmgFrac Frac)
{
  (void)Frac;
  struct DmgResp resp = {
    betacdf(x, dp.theParam[0], dp.theParam[1]),
    betapdf(x, dp.theParam[0], dp.theParam[1])
  };
  return resp;
}

struct DmgResp
dmglib_Wbl(double x, struct DmgEvol dp, struct DmgFrac Frac)
{
  (void)Frac;
  struct DmgResp resp = {
    wblcdf(x, dp.theParam[0], dp.theParam[1]),
    wblpdf(x, dp.theParam[0], dp.theParam[1])
  };
  return resp;
}

struct DmgResp
dmglib_Logn(double x, struct DmgEvol dp, struct DmgFrac Frac)
{
  (void)Frac;
  struct DmgResp resp = {
    logncdf(x, dp.theParam[0], dp.theParam[1]),
    lognpdf(x, dp.theParam[0], dp.theParam[1])
  };
  return resp;
}

struct DmgResp
dmglib_Bilin(double x, struct DmgEvol dp, struct DmgFrac Frac)
{
  (void)Frac;
  double y, dydx;
  double ylim = (dp.nParam > 2) ? dp.theParam[2] : 1.0;

  if (x <= 0.0) {
    y = 0.0;
    dydx = 0.0;
  } else if (x <= dp.theParam[0]) {
    double slop = dp.theParam[1] / dp.theParam[0];
    y = x * slop;
    dydx = slop;
  } else if (x <= 1.0) {
    double slop = (ylim - dp.theParam[1]) / (1.0 - dp.theParam[0]);
    y = dp.theParam[1] + (x - dp.theParam[0]) * slop;
    dydx = slop;
  } else {
    y = ylim;
    dydx = 0.0;
  }

  struct DmgResp resp = {y, dydx};
  return resp;
}

struct DmgResp
dmglib_Trilin(double x, struct DmgEvol dp, struct DmgFrac Frac)
{
  (void)Frac;
  double y, dydx;
  double ylim = (dp.nParam > 4) ? dp.theParam[4] : 1.0;

  if (x <= 0.0) {
    y = 0.0;
    dydx = 0.0;
  } else if (x <= dp.theParam[0]) {
    double slop = dp.theParam[1] / dp.theParam[0];
    y = x * slop;
    dydx = slop;
  } else if (x <= dp.theParam[2]) {
    double slop = (dp.theParam[3] - dp.theParam[1]) / (dp.theParam[2] - dp.theParam[0]);
    y = dp.theParam[1] + (x - dp.theParam[0]) * slop;
    dydx = slop;
  } else if (x <= 1.0) {
    double slop = (ylim - dp.theParam[3]) / (1.0 - dp.theParam[2]);
    y = dp.theParam[3] + (x - dp.theParam[2]) * slop;
    dydx = slop;
  } else {
    y = ylim;
    dydx = 0.0;
  }

  struct DmgResp resp = {y, dydx};
  return resp;
}
