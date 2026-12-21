//===----------------------------------------------------------------------===//
//
// OpenSeesPy / unified OPS_* commands for Xara 3D Frame Elements:
//   - ExactFrame3d   (geometrically exact Simo-Vu-Quoc 3D beam, 2/3/4 nodes)
//   - ShearFrame3d   (corotational shear-deformable 3D beam, 2/3/4 nodes)
//   - PrismFrame3d   (prismatic 3D frame with optional shear & end releases)
//   - ForceFrame3d   (force-based 3D frame with optional shear)
//   - MixedFrame3d   (mixed force-displacement 3D frame)
//
// Works seamlessly with BOTH new Xara FrameSections (ElasticFrame, FrameFiber)
// AND any classic OpenSees SectionForceDeformation via FrameSectionAdapter,
// and bridges standard OpenSees geomTransf tags into FrameTransformBuilder.
//
//===----------------------------------------------------------------------===//
#include <array>
#include <cstring>
#include <memory>
#include <string>
#include <vector>

#include <elementAPI.h>
#include <Domain.h>
#include <Node.h>
#include <CrdTransf.h>
#include <BeamIntegration.h>
#include <LobattoBeamIntegration.h>
#include <LegendreBeamIntegration.h>
#include <classTags.h>
#include <utility/Unroll.h>

#include <FrameSection.h>
#include <FrameSectionAdapter.h>
#include <runtime/commands/modeling/transform/FrameTransformBuilder.hpp>

#include <Exact/ExactFrame3d.h>
#include <ShearFrame3d.h>
#include <PrismFrame3d.h>
#include <MixedFrame3d.h>
#include <Force/ForceFrame3d.h>

using namespace OpenSees;

extern Domain *OPS_GetDomain(void);

namespace {

// Convert any OpenSees 3D CrdTransf into an equivalent FrameTransformBuilder.
// Uses the two end nodes (if already present in Domain) to extract the exact
// local z-axis vector (vecxz) and any rigid joint offsets.
bool buildFrameTransformBuilder(const CrdTransf &ct,
                                int nodeI, int nodeJ,
                                FrameTransformBuilder &tb)
{
  const char *tname = "Linear";
  switch (ct.getClassTag()) {
    case CRDTR_TAG_LinearCrdTransf3d:
      tname = "Linear";
      break;
    case CRDTR_TAG_PDeltaCrdTransf3d:
      tname = "PDelta";
      break;
    case CRDTR_TAG_CorotCrdTransf3d:
      tname = "Corotational";
      break;
    case CRDTR_TAG_Corot3DBattini:
      tname = "CorotationalBattini";
      break;
    default: {
      const char *ctType = ct.getClassType();
      if (ctType && strstr(ctType, "Battini") != nullptr)
        tname = "CorotationalBattini";
      else if (ctType && strstr(ctType, "Corot") != nullptr)
        tname = "Corotational";
      else if (ctType && strstr(ctType, "PDelta") != nullptr)
        tname = "PDelta";
      else
        tname = "Linear";
      break;
    }
  }
  std::snprintf(tb.name, sizeof(tb.name), "%s", tname);

  Domain *dom = OPS_GetDomain();
  Node *nI = dom ? dom->getNode(nodeI) : nullptr;
  Node *nJ = dom ? dom->getNode(nodeJ) : nullptr;

  Vector xAxis(3), yAxis(3), zAxis(3);
  Vector offsets(6);
  offsets.Zero();

  std::unique_ptr<CrdTransf> copy(const_cast<CrdTransf &>(ct).getCopy3d());
  if (!copy) {
    opserr << "WARNING: CrdTransf " << ct.getTag() << " is not a 3D transformation\n";
    return false;
  }

  if (nI != nullptr && nJ != nullptr) {
    if (copy->initialize(nI, nJ) == 0) {
      copy->getLocalAxes(xAxis, yAxis, zAxis);
      // Note: FrameTransform expects vz in the local x-z plane (same convention as OpenSees vecxz)
      tb.vz[0] = zAxis(0);
      tb.vz[1] = zAxis(1);
      tb.vz[2] = zAxis(2);
    } else {
      opserr << "WARNING: failed to initialize CrdTransf " << ct.getTag()
             << " between nodes " << nodeI << " and " << nodeJ << "\n";
      return false;
    }
  } else {
    // Fallback if nodes not yet added (unlikely in OpenSees)
    tb.vz[0] = 0.0;
    tb.vz[1] = 0.0;
    tb.vz[2] = 1.0;
  }

  if (copy->getRigidOffsets(offsets) == 0) {
    Vector3D offI{{offsets(0), offsets(1), offsets(2)}};
    Vector3D offJ{{offsets(3), offsets(4), offsets(5)}};
    if (offI.norm() > 0.0)
      tb.offsets[1] = offI;
    if (offJ.norm() > 0.0)
      tb.offsets[2] = offJ;
  }

  return true;
}

FrameSection *getFrameSectionByTag(int secTag)
{
  SectionForceDeformation *sec = OPS_getSectionForceDeformation(secTag);
  if (sec == nullptr) {
    opserr << "WARNING: section " << secTag << " not found\n";
    return nullptr;
  }
  return FrameSectionAdapter::wrapOrCopy(sec);
}

} // namespace

//==============================================================================
// element('ExactFrame3d', tag, n1, n2, ..., transfTag, secTag)
//   or    element('ExactFrame3d', tag, n1, n2, transfTag, secTag)
//   Supports 2, 3, or 4 nodes (default 2-node).
//==============================================================================
void *OPS_ExactFrame3d()
{
  if (OPS_GetNDM() != 3 || OPS_GetNDF() != 6) {
    opserr << "WARNING ExactFrame3d requires ndm=3, ndf=6\n";
    return nullptr;
  }

  int numArgs = OPS_GetNumRemainingInputArgs();
  if (numArgs < 5) {
    opserr << "WARNING insufficient arguments for ExactFrame3d\n";
    opserr << "Want: element ExactFrame3d tag? n1? n2? <n3? <n4?>> transfTag? secTag?\n";
    return nullptr;
  }

  std::vector<int> idata(numArgs);
  int nRead = numArgs;
  if (OPS_GetIntInput(&nRead, idata.data()) < 0) {
    opserr << "WARNING invalid integer inputs for ExactFrame3d\n";
    return nullptr;
  }

  const int tag       = idata[0];
  const int secTag    = idata[numArgs - 1];
  const int transfTag = idata[numArgs - 2];
  const int nen       = numArgs - 3;

  if (nen < 2 || nen > 4) {
    opserr << "WARNING ExactFrame3d supports 2, 3, or 4 nodes (got " << nen << ")\n";
    return nullptr;
  }

  CrdTransf *theTransf = OPS_getCrdTransf(transfTag);
  if (theTransf == nullptr) {
    opserr << "WARNING ExactFrame3d: geomTransf " << transfTag << " not found\n";
    return nullptr;
  }

  std::unique_ptr<FrameSection> sec(getFrameSectionByTag(secTag));
  if (!sec)
    return nullptr;

  if (nen == 2) {
    std::array<int, 2> nodes = {idata[1], idata[2]};
    FrameSection *secs[1] = {sec.get()};
    return new ExactFrame3d<2, 0>(tag, nodes, secs, *theTransf);
  } else if (nen == 3) {
    std::array<int, 3> nodes = {idata[1], idata[2], idata[3]};
    FrameSection *secs[2] = {sec.get(), sec.get()};
    return new ExactFrame3d<3, 0>(tag, nodes, secs, *theTransf);
  } else {
    std::array<int, 4> nodes = {idata[1], idata[2], idata[3], idata[4]};
    FrameSection *secs[3] = {sec.get(), sec.get(), sec.get()};
    return new ExactFrame3d<4, 0>(tag, nodes, secs, *theTransf);
  }
}

//==============================================================================
// element('ShearFrame3d', tag, n1, n2, <n3, <n4>>, transfTag, secTag)
//==============================================================================
void *OPS_ShearFrame3d()
{
  if (OPS_GetNDM() != 3 || OPS_GetNDF() != 6) {
    opserr << "WARNING ShearFrame3d requires ndm=3, ndf=6\n";
    return nullptr;
  }

  int numArgs = OPS_GetNumRemainingInputArgs();
  if (numArgs < 5) {
    opserr << "WARNING insufficient arguments for ShearFrame3d\n";
    opserr << "Want: element ShearFrame3d tag? n1? n2? <n3? <n4?>> transfTag? secTag?\n";
    return nullptr;
  }

  std::vector<int> idata(numArgs);
  int nRead = numArgs;
  if (OPS_GetIntInput(&nRead, idata.data()) < 0) {
    opserr << "WARNING invalid integer inputs for ShearFrame3d\n";
    return nullptr;
  }

  const int tag       = idata[0];
  const int secTag    = idata[numArgs - 1];
  const int transfTag = idata[numArgs - 2];
  const int nen       = numArgs - 3;

  if (nen < 2 || nen > 4) {
    opserr << "WARNING ShearFrame3d supports 2, 3, or 4 nodes (got " << nen << ")\n";
    return nullptr;
  }

  CrdTransf *theTransf = OPS_getCrdTransf(transfTag);
  if (theTransf == nullptr) {
    opserr << "WARNING ShearFrame3d: geomTransf " << transfTag << " not found\n";
    return nullptr;
  }

  FrameTransformBuilder tb(3, transfTag, "Linear");
  if (!buildFrameTransformBuilder(*theTransf, idata[1], idata[nen], tb))
    return nullptr;

  std::unique_ptr<FrameSection> sec(getFrameSectionByTag(secTag));
  if (!sec)
    return nullptr;

  if (nen == 2) {
    std::array<int, 2> nodes = {idata[1], idata[2]};
    FrameSection *secs[1] = {sec.get()};
    return new ShearFrame3d<2, 0>(tag, nodes, secs, tb);
  } else if (nen == 3) {
    std::array<int, 3> nodes = {idata[1], idata[2], idata[3]};
    FrameSection *secs[2] = {sec.get(), sec.get()};
    return new ShearFrame3d<3, 0>(tag, nodes, secs, tb);
  } else {
    std::array<int, 4> nodes = {idata[1], idata[2], idata[3], idata[4]};
    FrameSection *secs[3] = {sec.get(), sec.get(), sec.get()};
    return new ShearFrame3d<4, 0>(tag, nodes, secs, tb);
  }
}

//==============================================================================
// element('PrismFrame3d', tag, n1, n2, transfTag, secTag,
//         ['-mass', rho], ['-cMass'], ['-releasez', r], ['-releasey', r],
//         ['-shear', flag], ['-geom', flag])
//   OR explicit elastic properties:
// element('PrismFrame3d', tag, n1, n2, A, E, G, J, Iy, Iz, transfTag, ...)
//==============================================================================
void *OPS_PrismFrame3d()
{
  if (OPS_GetNDM() != 3 || OPS_GetNDF() != 6) {
    opserr << "WARNING PrismFrame3d requires ndm=3, ndf=6\n";
    return nullptr;
  }

  int numArgs = OPS_GetNumRemainingInputArgs();
  if (numArgs < 5) {
    opserr << "WARNING insufficient arguments for PrismFrame3d\n";
    opserr << "Want: element PrismFrame3d tag? n1? n2? transfTag? secTag? <-mass m?> <-cMass> <-releasez r?> <-releasey r?> <-shear s?>\n";
    opserr << "  or: element PrismFrame3d tag? n1? n2? A? E? G? J? Iy? Iz? transfTag? <-mass m?> <-cMass> <-releasez r?> <-releasey r?>\n";
    return nullptr;
  }

  int idata[5];
  int five = 5;
  if (OPS_GetIntInput(&five, idata) < 0) {
    opserr << "WARNING invalid tag/nodes/transfTag/secTag for PrismFrame3d\n";
    return nullptr;
  }
  const int tag       = idata[0];
  std::array<int, 2> nodes = {idata[1], idata[2]};
  const int transfTag = idata[3];
  const int secTag    = idata[4];

  double mass = 0.0;
  bool use_mass = false;
  int mass_flag = 0;
  int releasez = 0;
  int releasey = 0;
  int geom_flag = 0;
  int shear_flag = 1;
  int one = 1;

  while (OPS_GetNumRemainingInputArgs() > 0) {
    const char *optStr = OPS_GetString();
    if (optStr == nullptr) {
      opserr << "WARNING PrismFrame3d: expected option string\n";
      return nullptr;
    }
    std::string opt(optStr);
    if (opt == "-mass" || opt == "-rho") {
      if (OPS_GetDoubleInput(&one, &mass) < 0) return nullptr;
      use_mass = true;
    } else if (opt == "-cMass") {
      mass_flag = 1;
    } else if (opt == "-releasez") {
      if (OPS_GetIntInput(&one, &releasez) < 0) return nullptr;
    } else if (opt == "-releasey") {
      if (OPS_GetIntInput(&one, &releasey) < 0) return nullptr;
    } else if (opt == "-shear") {
      if (OPS_GetIntInput(&one, &shear_flag) < 0) return nullptr;
    } else if (opt == "-geom") {
      if (OPS_GetIntInput(&one, &geom_flag) < 0) return nullptr;
    } else {
      opserr << "WARNING PrismFrame3d: unknown option " << opt.c_str() << "\n";
      return nullptr;
    }
  }

  CrdTransf *theTransf = OPS_getCrdTransf(transfTag);
  if (theTransf == nullptr) {
    opserr << "WARNING PrismFrame3d: geomTransf " << transfTag << " not found\n";
    return nullptr;
  }

  FrameTransformBuilder tb(3, transfTag, "Linear");
  if (!buildFrameTransformBuilder(*theTransf, nodes[0], nodes[1], tb))
    return nullptr;

  std::unique_ptr<FrameSection> sec(getFrameSectionByTag(secTag));
  if (!sec)
    return nullptr;
  return new PrismFrame3d(tag, nodes, *sec, tb,
                          mass, mass_flag, use_mass,
                          releasez, releasey, geom_flag, shear_flag);
}

//==============================================================================
// element('ForceFrame3d', tag, n1, n2, transfTag, integTag,
//         ['-iter', maxIter, tol], ['-mass', rho], ['-cMass'], ['-shear', 0|1])
//==============================================================================
void *OPS_ForceFrame3d()
{
  if (OPS_GetNDM() != 3 || OPS_GetNDF() != 6) {
    opserr << "WARNING ForceFrame3d requires ndm=3, ndf=6\n";
    return nullptr;
  }

  if (OPS_GetNumRemainingInputArgs() < 5) {
    opserr << "WARNING insufficient arguments for ForceFrame3d\n";
    opserr << "Want: element ForceFrame3d tag? n1? n2? transfTag? integTag? "
              "<-iter maxIter? tol?> <-mass m?> <-cMass> <-shear 0|1>\n";
    return nullptr;
  }

  int idata[5];
  int five = 5;
  if (OPS_GetIntInput(&five, idata) < 0) {
    opserr << "WARNING invalid integer args for ForceFrame3d\n";
    return nullptr;
  }

  const int tag       = idata[0];
  std::array<int, 2> nodes = {idata[1], idata[2]};
  const int transfTag = idata[3];
  const int integTag  = idata[4];

  int maxIter = 10;
  double tol = 1e-12;
  double mass = 0.0;
  bool use_mass = false;
  int mass_flag = 0;
  int shear_flag = 0;

  int one = 1;
  while (OPS_GetNumRemainingInputArgs() > 0) {
    const char *optStr = OPS_GetString();
    if (optStr == nullptr) return nullptr;
    std::string opt(optStr);
    if (opt == "-iter") {
      if (OPS_GetIntInput(&one, &maxIter) < 0) return nullptr;
      if (OPS_GetDoubleInput(&one, &tol) < 0) return nullptr;
    } else if (opt == "-mass" || opt == "-rho") {
      if (OPS_GetDoubleInput(&one, &mass) < 0) return nullptr;
      use_mass = true;
    } else if (opt == "-cMass") {
      mass_flag = 1;
    } else if (opt == "-shear") {
      if (OPS_GetIntInput(&one, &shear_flag) < 0) return nullptr;
    } else {
      opserr << "WARNING ForceFrame3d: unknown option " << opt.c_str() << "\n";
      return nullptr;
    }
  }

  CrdTransf *theTransf = OPS_getCrdTransf(transfTag);
  if (theTransf == nullptr) {
    opserr << "WARNING ForceFrame3d: geomTransf " << transfTag << " not found\n";
    return nullptr;
  }

  BeamIntegrationRule *theRule = OPS_getBeamIntegrationRule(integTag);
  if (theRule == nullptr) {
    opserr << "WARNING ForceFrame3d: beamIntegration " << integTag << " not found\n";
    return nullptr;
  }

  BeamIntegration *bi = theRule->getBeamIntegration();
  const ID &secTags = theRule->getSectionTags();
  const int numSections = secTags.Size();
  if (numSections < 2 || numSections > 10) {
    opserr << "WARNING ForceFrame3d supports 2 to 10 integration points (got " << numSections << ")\n";
    return nullptr;
  }

  std::vector<std::unique_ptr<FrameSection>> ownedSecs;
  std::vector<FrameSection *> secPtrs;
  ownedSecs.reserve(numSections);
  secPtrs.reserve(numSections);
  for (int i = 0; i < numSections; ++i) {
    FrameSection *fs = getFrameSectionByTag(secTags(i));
    if (fs == nullptr)
      return nullptr;
    ownedSecs.emplace_back(fs);
    secPtrs.push_back(fs);
  }

  FrameTransformBuilder tb(3, transfTag, "Linear");
  if (!buildFrameTransformBuilder(*theTransf, nodes[0], nodes[1], tb))
    return nullptr;

  Element *ele = nullptr;
  if (shear_flag == 0) {
    Unroll<2, 11>([&](auto nip) constexpr {
      if (nip.value == numSections) {
        ele = new ForceFrame3d<nip.value, 4, 0, 0>(
            tag, nodes, secPtrs, *bi, tb, mass, mass_flag, use_mass, maxIter, tol);
      }
    });
  } else {
    Unroll<2, 11>([&](auto nip) constexpr {
      if (nip.value == numSections) {
        ele = new ForceFrame3d<nip.value, 6, 0, 1>(
            tag, nodes, secPtrs, *bi, tb, mass, mass_flag, use_mass, maxIter, tol);
      }
    });
  }
  return ele;
}

//==============================================================================
// element('MixedFrame3d', tag, n1, n2, transfTag, integTag,
//         ['-mass', rho], ['-doRayleigh', 0|1], ['-geom', 0|1])
//==============================================================================
void *OPS_MixedFrame3d()
{
  if (OPS_GetNDM() != 3 || OPS_GetNDF() != 6) {
    opserr << "WARNING MixedFrame3d requires ndm=3, ndf=6\n";
    return nullptr;
  }

  if (OPS_GetNumRemainingInputArgs() < 5) {
    opserr << "WARNING insufficient arguments for MixedFrame3d\n";
    opserr << "Want: element MixedFrame3d tag? n1? n2? transfTag? integTag? "
              "<-mass m?> <-doRayleigh 0|1> <-geom 0|1>\n";
    return nullptr;
  }

  int idata[5];
  int five = 5;
  if (OPS_GetIntInput(&five, idata) < 0) {
    opserr << "WARNING invalid integer args for MixedFrame3d\n";
    return nullptr;
  }

  const int tag       = idata[0];
  std::array<int, 2> nodes = {idata[1], idata[2]};
  const int transfTag = idata[3];
  const int integTag  = idata[4];

  double mass = 0.0;
  int damp_flag = 0;
  int geom_nonlinear = 1; // 1 = internal geometric nonlinearity (default), 0 = linear

  int one = 1;
  while (OPS_GetNumRemainingInputArgs() > 0) {
    const char *optStr = OPS_GetString();
    if (optStr == nullptr) return nullptr;
    std::string opt(optStr);
    if (opt == "-mass" || opt == "-rho") {
      if (OPS_GetDoubleInput(&one, &mass) < 0) return nullptr;
    } else if (opt == "-doRayleigh" || opt == "-rayleigh") {
      if (OPS_GetIntInput(&one, &damp_flag) < 0) return nullptr;
    } else if (opt == "-geom" || opt == "-geomLinear" || opt == "-geomNonlinear") {
      if (opt == "-geomLinear") {
        geom_nonlinear = 0;
      } else if (opt == "-geomNonlinear") {
        geom_nonlinear = 1;
      } else {
        if (OPS_GetIntInput(&one, &geom_nonlinear) < 0) return nullptr;
      }
    } else {
      opserr << "WARNING MixedFrame3d: unknown option " << opt.c_str() << "\n";
      return nullptr;
    }
  }

  CrdTransf *theTransf = OPS_getCrdTransf(transfTag);
  if (theTransf == nullptr) {
    opserr << "WARNING MixedFrame3d: geomTransf " << transfTag << " not found\n";
    return nullptr;
  }

  BeamIntegrationRule *theRule = OPS_getBeamIntegrationRule(integTag);
  if (theRule == nullptr) {
    opserr << "WARNING MixedFrame3d: beamIntegration " << integTag << " not found\n";
    return nullptr;
  }

  BeamIntegration *bi = theRule->getBeamIntegration();
  const ID &secTags = theRule->getSectionTags();
  const int numSections = secTags.Size();
  if (numSections < 1 || numSections > 10) {
    opserr << "WARNING MixedFrame3d supports 1 to 10 integration points (got " << numSections << ")\n";
    return nullptr;
  }

  std::vector<std::unique_ptr<FrameSection>> ownedSecs;
  std::vector<FrameSection *> secPtrs;
  ownedSecs.reserve(numSections);
  secPtrs.reserve(numSections);
  for (int i = 0; i < numSections; ++i) {
    FrameSection *fs = getFrameSectionByTag(secTags(i));
    if (fs == nullptr)
      return nullptr;
    ownedSecs.emplace_back(fs);
    secPtrs.push_back(fs);
  }

  // MixedFrame3d::Geometry::Linear == 1 (linear), 0 = geometrically nonlinear
  const int geom_flag = (geom_nonlinear == 0) ? 1 : 0;
  return new MixedFrame3d(tag, nodes, numSections, secPtrs.data(), *bi, *theTransf,
                          mass, damp_flag, geom_flag);
}
