#include <TotalLagrangianFD8NodeBrick.h>
#include <elementAPI.h>

void *OPS_TotalLagrangianFD8NodeBrick()
{
  if (OPS_GetNDM() != 3 || OPS_GetNDF() != 3) {
    opserr << "WARNING -- TotalLagrangianFD8NodeBrick requires ndm=3, ndf=3\n";
    return nullptr;
  }

  if (OPS_GetNumRemainingInputArgs() < 10) {
    opserr << "WARNING insufficient arguments\n";
    opserr << "Want: element TotalLagrangianFD8NodeBrick eleTag? n1..n8? matTag? <b1? b2? b3?>\n";
    return nullptr;
  }

  int idata[10];
  int num = 10;
  if (OPS_GetIntInput(&num, idata) < 0) {
    opserr << "WARNING: invalid integer data for TotalLagrangianFD8NodeBrick\n";
    return nullptr;
  }

  NDMaterial *mat = OPS_getNDMaterial(idata[9]);
  if (mat == nullptr) {
    opserr << "WARNING NDMaterial " << idata[9] << " not found for TotalLagrangianFD8NodeBrick "
           << idata[0] << "\n";
    return nullptr;
  }

  double b[3] = {0.0, 0.0, 0.0};
  num = OPS_GetNumRemainingInputArgs();
  if (num > 3)
    num = 3;
  if (num > 0) {
    if (OPS_GetDoubleInput(&num, b) < 0) {
      opserr << "WARNING: invalid body force data for TotalLagrangianFD8NodeBrick\n";
      return nullptr;
    }
  }

  return new TotalLagrangianFD8NodeBrick(
      idata[0],
      idata[1], idata[2], idata[3], idata[4],
      idata[5], idata[6], idata[7], idata[8],
      *mat, b[0], b[1], b[2]);
}

TotalLagrangianFD8NodeBrick::TotalLagrangianFD8NodeBrick()
  : OpenSeesTLHex::TotalLagrangianHex<8, 2, ELE_TAG_TotalLagrangianFD8NodeBrick>()
{}

TotalLagrangianFD8NodeBrick::TotalLagrangianFD8NodeBrick(
    int tag,
    int n1, int n2, int n3, int n4,
    int n5, int n6, int n7, int n8,
    NDMaterial &theMaterial,
    double b1, double b2, double b3)
  : OpenSeesTLHex::TotalLagrangianHex<8, 2, ELE_TAG_TotalLagrangianFD8NodeBrick>(
        tag, {n1, n2, n3, n4, n5, n6, n7, n8}, theMaterial, b1, b2, b3)
{}
