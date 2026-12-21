//===----------------------------------------------------------------------===//
//
//                                   xara
//                              https://xara.so
//
//===----------------------------------------------------------------------===//
// FEDEASLab - Release 5.1, July 2020
// Adapted from MATLAB source code by Claudio Perez                     07/2021
// Ported to OpenSees-Master with OPS_UniaxialDamage parser and send/recvSelf
//
#include <algorithm>
#include <cmath>
#include <cstring>
#include <string>

#include <ID.h>
#include <Vector.h>
#include <Channel.h>
#include <FEM_ObjectBroker.h>
#include <OPS_Globals.h>
#include <elementAPI.h>
#include <classTags.h>
#include <VectorND.h>

#include "DegradingUniaxialWrapper.h"

using namespace OpenSees;

#define WRAPPER_CMD "UniaxialDamage"

static bool parseEvolType(const char *typ, DamageIndex::Type &out)
{
  if (strcmp(typ, "none") == 0)            { out = DamageIndex::Type::None; return true; }
  if (strcmp(typ, "mbeta") == 0)           { out = DamageIndex::Type::mBeta; return true; }
  if (strcmp(typ, "obeta") == 0)           { out = DamageIndex::Type::oBeta; return true; }
  if (strcmp(typ, "lognormal") == 0)       { out = DamageIndex::Type::Log; return true; }
  if (strcmp(typ, "weibull") == 0)         { out = DamageIndex::Type::Weibull; return true; }
  if (strcmp(typ, "bilinear") == 0)        { out = DamageIndex::Type::Bilinear; return true; }
  if (strcmp(typ, "trilinear") == 0)       { out = DamageIndex::Type::Trilinear; return true; }
  return false;
}

static int expectedMinEvolParams(DamageIndex::Type t)
{
  switch (t) {
    case DamageIndex::Type::None:      return 0;
    case DamageIndex::Type::mBeta:
    case DamageIndex::Type::oBeta:
    case DamageIndex::Type::Log:
    case DamageIndex::Type::Weibull:
    case DamageIndex::Type::Bilinear:  return 2;
    case DamageIndex::Type::Trilinear: return 4;
  }
  return 0;
}

// Syntax (Python and Tcl):
//   uniaxialMaterial('UniaxialDamage', tag, wrapTag,
//       '-iso'|'-pos'|'-neg', evolType, p1, p2, ...,
//       ['-Cd0', v], ['-Cd1', v], ['-Psi_d0', v], ['-Psi_d1', v],
//       ['-Ccd', v], ['-Cwc', v], ['-E', v], ['-fy', v],
//       ['-frac', psiF, psiU], ['-tol', tol])
void *OPS_UniaxialDamage()
{
  if (OPS_GetNumRemainingInputArgs() < 2) {
    opserr << "WARNING invalid uniaxialMaterial " WRAPPER_CMD
           << " tag? wrapTag? <-iso|-pos|-neg evolType p1 p2 ...>\n";
    return nullptr;
  }

  int iData[2];
  int numData = 2;
  if (OPS_GetIntInput(&numData, iData) < 0) {
    opserr << "WARNING invalid integer tags for " WRAPPER_CMD "\n";
    return nullptr;
  }

  UniaxialMaterial *theWrappedMaterial = OPS_getUniaxialMaterial(iData[1]);
  if (theWrappedMaterial == nullptr) {
    opserr << "WARNING " WRAPPER_CMD ": uniaxialMaterial " << iData[1] << " not found\n";
    return nullptr;
  }

  DegradingUniaxialWrapper::Data data;
  int activeDir = 0;       // 0 = pos, 1 = neg
  bool activeIso = true;
  double E_dir[2] = {0.0, 0.0};
  double fy_dir[2] = {0.0, 0.0};

  auto applyToActive = [&](auto fn) {
    fn(data.idx[activeDir]);
    if (activeIso)
      fn(data.idx[1]);
  };

  int one = 1;
  while (OPS_GetNumRemainingInputArgs() > 0) {
    const char *opt = OPS_GetString();
    if (opt == nullptr)
      return nullptr;

    if (strcmp(opt, "-iso") == 0 || strcmp(opt, "iso") == 0 ||
        strcmp(opt, "-pos") == 0 || strcmp(opt, "pos") == 0 ||
        strcmp(opt, "-neg") == 0 || strcmp(opt, "neg") == 0) {
      if (strcmp(opt, "-neg") == 0 || strcmp(opt, "neg") == 0) {
        activeDir = 1;
        activeIso = false;
      } else if (strcmp(opt, "-pos") == 0 || strcmp(opt, "pos") == 0) {
        activeDir = 0;
        activeIso = false;
      } else {
        activeDir = 0;
        activeIso = true;
      }

      if (OPS_GetNumRemainingInputArgs() < 1) {
        opserr << "WARNING " WRAPPER_CMD ": missing evolution type after " << opt << "\n";
        return nullptr;
      }
      const char *typ = OPS_GetString();
      DamageIndex::Type etype = DamageIndex::Type::None;
      if (!parseEvolType(typ, etype)) {
        opserr << "WARNING " WRAPPER_CMD ": unknown evolution type '" << typ << "'\n";
        return nullptr;
      }

      DamageIndex &idx = data.idx[activeDir];
      idx.type = etype;
      idx.evol.nParam = 0;
      idx.valid = true;

      int minP = expectedMinEvolParams(etype);
      int maxP = (etype == DamageIndex::Type::Bilinear) ? 3
               : (etype == DamageIndex::Type::Trilinear) ? 5 : minP;
      for (int k = 0; k < maxP && OPS_GetNumRemainingInputArgs() > 0; ++k) {
        double val = 0.0;
        if (k < minP) {
          if (OPS_GetDoubleInput(&one, &val) < 0) {
            opserr << "WARNING " WRAPPER_CMD ": expected numeric parameter for " << typ << "\n";
            return nullptr;
          }
          idx.evol.theParam[idx.evol.nParam++] = val;
        } else {
          // Optional trailing parameter (ylim for bilinear/trilinear) if numeric
          // Stop if next token starts with '-'
          if (OPS_GetDoubleInput(&one, &val) == 0) {
            idx.evol.theParam[idx.evol.nParam++] = val;
          } else {
            OPS_ResetCurrentInputArg(-1);
            break;
          }
        }
      }
      if (activeIso)
        data.idx[1] = idx;

    } else if (strcmp(opt, "-tol") == 0) {
      if (OPS_GetDoubleInput(&one, &data.tol) < 0) return nullptr;
    } else if (strcmp(opt, "-Cd0") == 0) {
      double v; if (OPS_GetDoubleInput(&one, &v) < 0) return nullptr;
      applyToActive([v](DamageIndex &d) { d.Cd0 = v; });
    } else if (strcmp(opt, "-Cd1") == 0) {
      double v; if (OPS_GetDoubleInput(&one, &v) < 0) return nullptr;
      applyToActive([v](DamageIndex &d) { d.Cd1 = v; });
    } else if (strcmp(opt, "-Psi_d0") == 0 || strcmp(opt, "-psi_d0") == 0) {
      double v; if (OPS_GetDoubleInput(&one, &v) < 0) return nullptr;
      applyToActive([v](DamageIndex &d) { d.psi_d0 = v; });
    } else if (strcmp(opt, "-Psi_d1") == 0 || strcmp(opt, "-psi_d1") == 0) {
      double v; if (OPS_GetDoubleInput(&one, &v) < 0) return nullptr;
      applyToActive([v](DamageIndex &d) { d.psi_d1 = v; });
    } else if (strcmp(opt, "-Ccd") == 0 || strcmp(opt, "-ccd") == 0) {
      double v; if (OPS_GetDoubleInput(&one, &v) < 0) return nullptr;
      applyToActive([v](DamageIndex &d) { d.Ccd = v; });
    } else if (strcmp(opt, "-Cwc") == 0 || strcmp(opt, "-cwc") == 0) {
      double v; if (OPS_GetDoubleInput(&one, &v) < 0) return nullptr;
      applyToActive([v](DamageIndex &d) { d.Cwc = v; });
    } else if (strcmp(opt, "-E") == 0) {
      double v; if (OPS_GetDoubleInput(&one, &v) < 0) return nullptr;
      E_dir[activeDir] = v;
      if (activeIso) E_dir[1] = v;
    } else if (strcmp(opt, "-fy") == 0) {
      double v; if (OPS_GetDoubleInput(&one, &v) < 0) return nullptr;
      fy_dir[activeDir] = v;
      if (activeIso) fy_dir[1] = v;
    } else if (strcmp(opt, "-frac") == 0) {
      double fvals[2]; int two = 2;
      if (OPS_GetDoubleInput(&two, fvals) < 0) return nullptr;
      applyToActive([&](DamageIndex &d) {
        d.frac.Activ = true;
        d.frac.psiF = fvals[0];
        d.frac.psiU = fvals[1];
      });
    } else {
      opserr << "WARNING " WRAPPER_CMD ": unknown option '" << opt << "'\n";
      return nullptr;
    }
  }

  for (int m = 0; m < 2; ++m) {
    DamageIndex &idx = data.idx[m];
    if (idx.psi_d0 == 0.0 && idx.psi_d1 == 0.0 && E_dir[m] > 0.0 && fy_dir[m] > 0.0) {
      double yield_energy = 0.5 * fy_dir[m] * fy_dir[m] / E_dir[m];
      idx.psi_d0 = idx.Cd0 * yield_energy;
      idx.psi_d1 = idx.Cd1 * yield_energy;
    }
  }

  return new DegradingUniaxialWrapper(iData[0], *theWrappedMaterial, data);
}

DegradingUniaxialWrapper::DegradingUniaxialWrapper(int tag,
                                                   UniaxialMaterial &material,
                                                   Data data_in)
  : UniaxialMaterial(tag, MAT_TAG_DegradingUniaxialWrapper)
  , theMaterial(nullptr)
  , data(data_in)
  , m_stress(0.0)
  , m_tangent(0.0)
{
  theMaterial = material.getCopy();
  if (theMaterial != nullptr)
    m_tangent = theMaterial->getInitialTangent();
}

DegradingUniaxialWrapper::DegradingUniaxialWrapper()
  : UniaxialMaterial(0, MAT_TAG_DegradingUniaxialWrapper)
  , theMaterial(nullptr)
  , m_stress(0.0)
  , m_tangent(0.0)
{
}

DegradingUniaxialWrapper::~DegradingUniaxialWrapper()
{
  if (theMaterial != nullptr)
    delete theMaterial;
}

int
DegradingUniaxialWrapper::setTrialStrain(double strain, double temp, double strainRate)
{
  if (theMaterial == nullptr)
    return -1;

  int res = theMaterial->setTrialStrain(strain, temp, strainRate);
  if (res != 0)
    return res;

  double inputs[3] = {
    strain,
    theMaterial->getStress(),
    theMaterial->getTangent(),
  };

  double outputs[2] = {0.0, 0.0};
  this->applyDamage(data, dstate, inputs, outputs);

  this->m_stress  = outputs[0];
  this->m_tangent = outputs[1];
  return 0;
}

int
DegradingUniaxialWrapper::setTrialStrain(double trialStrain, double strainRate)
{
  return this->setTrialStrain(trialStrain, 0.0, strainRate);
}

double DegradingUniaxialWrapper::getTangent()        { return m_tangent; }
double DegradingUniaxialWrapper::getStress()         { return m_stress; }
double DegradingUniaxialWrapper::getInitialTangent() { return theMaterial ? theMaterial->getInitialTangent() : 0.0; }
double DegradingUniaxialWrapper::getDampTangent()    { return theMaterial ? theMaterial->getDampTangent() : 0.0; }
double DegradingUniaxialWrapper::getStrain()         { return theMaterial ? theMaterial->getStrain() : 0.0; }
double DegradingUniaxialWrapper::getStrainRate()     { return theMaterial ? theMaterial->getStrainRate() : 0.0; }

int
DegradingUniaxialWrapper::commitState()
{
  dstate.past = dstate.test;
  return theMaterial ? theMaterial->commitState() : -1;
}

int
DegradingUniaxialWrapper::revertToLastCommit()
{
  dstate.test = dstate.past;
  if (theMaterial == nullptr)
    return -1;
  int res = theMaterial->revertToLastCommit();
  m_stress = (1.0 - dstate.past.d[0]) * dstate.past.base_stress[0]
           + (1.0 - dstate.past.d[1]) * dstate.past.base_stress[1];
  m_tangent = theMaterial->getTangent();
  return res;
}

int
DegradingUniaxialWrapper::revertToStart()
{
  dstate = DamageState{};
  m_stress = 0.0;
  if (theMaterial == nullptr)
    return -1;
  int res = theMaterial->revertToStart();
  m_tangent = theMaterial->getInitialTangent();
  return res;
}

UniaxialMaterial *
DegradingUniaxialWrapper::getCopy()
{
  if (theMaterial == nullptr)
    return nullptr;
  return new DegradingUniaxialWrapper(this->getTag(), *theMaterial, data);
}

int
DegradingUniaxialWrapper::sendSelf(int cTag, Channel &theChannel)
{
  if (theMaterial == nullptr)
    return -1;

  int dbTag = this->getDbTag();
  ID idData(10);
  idData(0) = this->getTag();
  idData(1) = theMaterial->getClassTag();
  int matDbTag = theMaterial->getDbTag();
  if (matDbTag == 0) {
    matDbTag = theChannel.getDbTag();
    theMaterial->setDbTag(matDbTag);
  }
  idData(2) = matDbTag;
  idData(3) = data.idx[0].valid ? 1 : 0;
  idData(4) = static_cast<int>(data.idx[0].type);
  idData(5) = data.idx[0].evol.nParam;
  idData(6) = data.idx[0].frac.Activ ? 1 : 0;
  idData(7) = data.idx[1].valid ? 1 : 0;
  idData(8) = static_cast<int>(data.idx[1].type);
  idData(9) = data.idx[1].evol.nParam;

  if (theChannel.sendID(dbTag, cTag, idData) < 0)
    return -1;

  Vector dData(39);
  int k = 0;
  dData(k++) = data.tol;
  for (int m = 0; m < 2; ++m) {
    dData(k++) = data.idx[m].Cd0;
    dData(k++) = data.idx[m].Cd1;
    dData(k++) = data.idx[m].Cwc;
    dData(k++) = data.idx[m].Ccd;
    dData(k++) = data.idx[m].psi_d0;
    dData(k++) = data.idx[m].psi_d1;
    for (int p = 0; p < MAX_EVOL_PARAMS; ++p)
      dData(k++) = data.idx[m].evol.theParam[p];
    dData(k++) = data.idx[m].frac.psiF;
    dData(k++) = data.idx[m].frac.psiU;
  }
  dData(k++) = data.idx[1].frac.Activ ? 1.0 : 0.0;
  dData(k++) = dstate.past.strain;
  dData(k++) = dstate.past.base_stress[0];
  dData(k++) = dstate.past.base_stress[1];
  dData(k++) = dstate.past.d[0];
  dData(k++) = dstate.past.d[1];
  dData(k++) = dstate.past.vpEx[0];
  dData(k++) = dstate.past.vpEx[1];
  dData(k++) = dstate.past.psi[0];
  dData(k++) = dstate.past.psi[1];
  dData(k++) = dstate.past.psiEx[0];
  dData(k++) = dstate.past.psiEx[1];

  if (theChannel.sendVector(dbTag, cTag, dData) < 0)
    return -1;

  return theMaterial->sendSelf(cTag, theChannel);
}

int
DegradingUniaxialWrapper::recvSelf(int cTag, Channel &theChannel,
                                   FEM_ObjectBroker &theBroker)
{
  int dbTag = this->getDbTag();
  ID idData(10);
  if (theChannel.recvID(dbTag, cTag, idData) < 0)
    return -1;

  this->setTag(idData(0));
  int matClassTag = idData(1);
  int matDbTag    = idData(2);

  if (theMaterial == nullptr || theMaterial->getClassTag() != matClassTag) {
    if (theMaterial != nullptr)
      delete theMaterial;
    theMaterial = theBroker.getNewUniaxialMaterial(matClassTag);
    if (theMaterial == nullptr)
      return -1;
  }
  theMaterial->setDbTag(matDbTag);

  data.idx[0].valid       = (idData(3) != 0);
  data.idx[0].type        = static_cast<DamageIndex::Type>(idData(4));
  data.idx[0].evol.nParam = idData(5);
  data.idx[0].frac.Activ  = (idData(6) != 0);
  data.idx[1].valid       = (idData(7) != 0);
  data.idx[1].type        = static_cast<DamageIndex::Type>(idData(8));
  data.idx[1].evol.nParam = idData(9);

  Vector dData(39);
  if (theChannel.recvVector(dbTag, cTag, dData) < 0)
    return -1;

  int k = 0;
  data.tol = dData(k++);
  for (int m = 0; m < 2; ++m) {
    data.idx[m].Cd0    = dData(k++);
    data.idx[m].Cd1    = dData(k++);
    data.idx[m].Cwc    = dData(k++);
    data.idx[m].Ccd    = dData(k++);
    data.idx[m].psi_d0 = dData(k++);
    data.idx[m].psi_d1 = dData(k++);
    for (int p = 0; p < MAX_EVOL_PARAMS; ++p)
      data.idx[m].evol.theParam[p] = dData(k++);
    data.idx[m].frac.psiF = dData(k++);
    data.idx[m].frac.psiU = dData(k++);
  }
  data.idx[1].frac.Activ    = (dData(k++) != 0.0);
  dstate.past.strain         = dData(k++);
  dstate.past.base_stress[0] = dData(k++);
  dstate.past.base_stress[1] = dData(k++);
  dstate.past.d[0]           = dData(k++);
  dstate.past.d[1]           = dData(k++);
  dstate.past.vpEx[0]        = dData(k++);
  dstate.past.vpEx[1]        = dData(k++);
  dstate.past.psi[0]         = dData(k++);
  dstate.past.psi[1]         = dData(k++);
  dstate.past.psiEx[0]       = dData(k++);
  dstate.past.psiEx[1]       = dData(k++);
  dstate.test = dstate.past;

  if (theMaterial->recvSelf(cTag, theChannel, theBroker) < 0)
    return -1;

  m_stress = (1.0 - dstate.past.d[0]) * dstate.past.base_stress[0]
           + (1.0 - dstate.past.d[1]) * dstate.past.base_stress[1];
  m_tangent = theMaterial->getTangent();
  return 0;
}

void
DegradingUniaxialWrapper::Print(OPS_Stream &s, int flag)
{
  if (flag == OPS_PRINT_PRINTMODEL_MATERIAL) {
    s << WRAPPER_CMD ", tag: " << this->getTag() << "\n";
    if (theMaterial != nullptr)
      s << "  material: " << theMaterial->getTag() << "\n";
  }

  if (flag == OPS_PRINT_PRINTMODEL_JSON) {
    s << "\t\t{";
    s << "\"name\": \"" << this->getTag() << "\", ";
    s << "\"type\": \"" << this->getClassType() << "\", ";
    if (theMaterial != nullptr)
      s << "\"material\": " << theMaterial->getTag() << ", ";
    for (int i = 0; i < 2; ++i) {
      s << (i == 0 ? "\"pos\": {" : "\"neg\": {");
      s << "\"Cwc\": " << data.idx[i].Cwc << ", ";
      s << "\"Ccd\": " << data.idx[i].Ccd << "}";
      if (i == 0)
        s << ", ";
    }
    s << "}";
  }
}

int DegradingUniaxialWrapper::setParameter(const char **argv, int argc, Parameter &param)
{ return theMaterial ? theMaterial->setParameter(argv, argc, param) : -1; }

int DegradingUniaxialWrapper::updateParameter(int parameterID, Information &info)
{ (void)parameterID; (void)info; return 0; }

double DegradingUniaxialWrapper::getStressSensitivity(int gradIndex, bool conditional)
{ return theMaterial ? theMaterial->getStressSensitivity(gradIndex, conditional) : 0.0; }

double DegradingUniaxialWrapper::getStrainSensitivity(int gradIndex)
{ return theMaterial ? theMaterial->getStrainSensitivity(gradIndex) : 0.0; }

double DegradingUniaxialWrapper::getInitialTangentSensitivity(int gradIndex)
{ return theMaterial ? theMaterial->getInitialTangentSensitivity(gradIndex) : 0.0; }

double DegradingUniaxialWrapper::getDampTangentSensitivity(int gradIndex)
{ return theMaterial ? theMaterial->getDampTangentSensitivity(gradIndex) : 0.0; }

double DegradingUniaxialWrapper::getRhoSensitivity(int gradIndex)
{ return theMaterial ? theMaterial->getRhoSensitivity(gradIndex) : 0.0; }

int DegradingUniaxialWrapper::commitSensitivity(double strainGradient, int gradIndex, int numGrads)
{ return theMaterial ? theMaterial->commitSensitivity(strainGradient, gradIndex, numGrads) : -1; }

static inline double sgn(double val) {
  return (double(0) < val) - (val < double(0));
}

int
DegradingUniaxialWrapper::applyDamage(
               const Data &data_ref,
               DamageState &state,
               const double inputs[3],
               double response[2])
{
  enum { pos, neg };
  static constexpr double gtol = 1e-8;

  double Dpsi[2]    = {0.0, 0.0};
  double CwcIF[2]   = {0.0, 0.0};
  double Hshe[2]    = {0.0, 0.0};
  double DdDpsiM[2] = {0.0, 0.0};
  double DPsi[2]    = {0.0, 0.0};

  DamageState::Step &past = state.past;
  DamageState::Step &pres = state.test;

  pres.strain = inputs[0];
  double base_stress = inputs[1];

  VectorND<2> d     = past.d;
  VectorND<2> vpEx  = past.vpEx;
  VectorND<2> psiP  = past.psi;
  VectorND<2> psiEx = past.psiEx;

  double Dvp = pres.strain - past.strain;
  double vp[2] = {past.strain, pres.strain};

  pres.base_stress[pos] = base_stress > 0.0 ? base_stress : 0.0;
  pres.base_stress[neg] = base_stress < 0.0 ? base_stress : 0.0;

  if ((Dvp > 0.0) && (vp[PRES] > vpEx[pos])) {
    CwcIF[pos] = 1.0;
    if (vp[PAST] < vpEx[pos]) {
      Dvp = vp[PRES] - vpEx[pos] + data_ref.idx[pos].Cwc * (vpEx[pos] - vp[PAST]);
    }
    vpEx[pos] = vp[PRES];
  } else {
    CwcIF[pos] = data_ref.idx[pos].Cwc;
  }

  if ((Dvp < 0.0) && (vp[PRES] < vpEx[neg])) {
    CwcIF[neg] = 1.0;
    if (vp[PAST] > vpEx[neg]) {
      Dvp = vp[PRES] - vpEx[neg] + data_ref.idx[neg].Cwc * (vpEx[neg] - vp[PAST]);
    }
    vpEx[neg] = vp[PRES];
  } else {
    CwcIF[neg] = data_ref.idx[neg].Cwc;
  }

  Dpsi[pos] = (pres.base_stress[pos] + past.base_stress[pos]) * 0.5 * Dvp;
  Dpsi[neg] = (pres.base_stress[neg] + past.base_stress[neg]) * 0.5 * Dvp;

  DPsi[pos] = CwcIF[pos] * Dpsi[pos] + CwcIF[neg] * data_ref.idx[pos].Ccd * Dpsi[neg];
  DPsi[neg] = CwcIF[neg] * Dpsi[neg] + CwcIF[pos] * data_ref.idx[neg].Ccd * Dpsi[pos];

  VectorND<2> psi{};
  for (int m = 0; m < 2; m++) {
    psi[m] = psiP[m] + DPsi[m];
    double g = psi[m] - psiEx[m];
    if (g > gtol && data_ref.idx[m].valid &&
        data_ref.idx[m].type != DamageIndex::Type::None &&
        data_ref.idx[m].psi_d1 > data_ref.idx[m].psi_d0) {
      psiEx[m] = psi[m];
      double denom = data_ref.idx[m].psi_d1 - data_ref.idx[m].psi_d0;
      double x = (psi[m] - data_ref.idx[m].psi_d0) / denom;
      if (x > 0.0) {
        DmgResp dmgresp = data_ref.idx[m].update(x);
        d[m] = std::min(1.0 - data_ref.tol, std::max(0.0, dmgresp.y));
        DdDpsiM[m] = dmgresp.dydx / denom;
      }
    }
  }

  response[0] = (1.0 - d[pos]) * pres.base_stress[pos]
              + (1.0 - d[neg]) * pres.base_stress[neg];

  Hshe[pos] = (1.0 + sgn(base_stress)) * 0.5;
  Hshe[neg] = (1.0 - sgn(base_stress)) * 0.5;

  double kt = inputs[2];
  double DseAvg_p = 0.5 * (pres.base_stress[pos] + past.base_stress[pos] + kt * Hshe[pos] * Dvp);
  double DseAvg_n = 0.5 * (pres.base_stress[neg] + past.base_stress[neg] + kt * Hshe[neg] * Dvp);

  double DPsipDv = CwcIF[pos] * DseAvg_p + data_ref.idx[pos].Ccd * CwcIF[neg] * DseAvg_n;
  double DPsinDv = data_ref.idx[neg].Ccd * CwcIF[pos] * DseAvg_p + CwcIF[neg] * DseAvg_n;

  double DdpDv = DdDpsiM[pos] * DPsipDv;
  double DdnDv = DdDpsiM[neg] * DPsinDv;

  response[1] = kt * ((1.0 - d[pos]) * Hshe[pos] + (1.0 - d[neg]) * Hshe[neg])
              - DdpDv * pres.base_stress[pos]
              - DdnDv * pres.base_stress[neg];

  pres.d     = d;
  pres.vpEx  = vpEx;
  pres.psi   = psi;
  pres.psiEx = psiEx;

  state.past = past;
  state.test = pres;
  return 0;
}
