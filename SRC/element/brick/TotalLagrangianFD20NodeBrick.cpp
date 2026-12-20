#include <TotalLagrangianFD20NodeBrick.h>
#include <elementAPI.h>

void *OPS_TotalLagrangianFD20NodeBrick()
{
  if (OPS_GetNDM() != 3 || OPS_GetNDF() != 3) {
    opserr << "WARNING -- TotalLagrangianFD20NodeBrick requires ndm=3, ndf=3\n";
    return nullptr;
  }

  if (OPS_GetNumRemainingInputArgs() < 22) {
    opserr << "WARNING insufficient arguments\n";
    opserr << "Want: element TotalLagrangianFD20NodeBrick eleTag? n1..n20? matTag? <b1? b2? b3?>\n";
    return nullptr;
  }

  int idata[22];
  int num = 22;
  if (OPS_GetIntInput(&num, idata) < 0) {
    opserr << "WARNING: invalid integer data for TotalLagrangianFD20NodeBrick\n";
    return nullptr;
  }

  NDMaterial *mat = OPS_getNDMaterial(idata[21]);
  if (mat == nullptr) {
    opserr << "WARNING NDMaterial " << idata[21] << " not found for TotalLagrangianFD20NodeBrick "
           << idata[0] << "\n";
    return nullptr;
  }

  double b[3] = {0.0, 0.0, 0.0};
  num = OPS_GetNumRemainingInputArgs();
  if (num > 3)
    num = 3;
  if (num > 0) {
    if (OPS_GetDoubleInput(&num, b) < 0) {
      opserr << "WARNING: invalid body force data for TotalLagrangianFD20NodeBrick\n";
      return nullptr;
    }
  }

  std::array<int, 20> nodes;
  for (int i = 0; i < 20; ++i)
    nodes[i] = idata[1 + i];

  return new TotalLagrangianFD20NodeBrick(idata[0], nodes, *mat, b[0], b[1], b[2]);
}

TotalLagrangianFD20NodeBrick::TotalLagrangianFD20NodeBrick()
  : OpenSeesTLHex::TotalLagrangianHex<20, 3, ELE_TAG_TotalLagrangianFD20NodeBrick>()
{}

TotalLagrangianFD20NodeBrick::TotalLagrangianFD20NodeBrick(
    int tag,
    const std::array<int, 20> &nodes,
    NDMaterial &theMaterial,
    double b1, double b2, double b3)
  : OpenSeesTLHex::TotalLagrangianHex<20, 3, ELE_TAG_TotalLagrangianFD20NodeBrick>(
        tag, nodes, theMaterial, b1, b2, b3)
{}
