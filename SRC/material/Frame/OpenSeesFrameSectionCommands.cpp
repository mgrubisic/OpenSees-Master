//===----------------------------------------------------------------------===//
//
// OpenSeesPy / unified OPS_* commands for Xara Frame Sections:
//   section('ElasticFrame', tag, E, A, Iz, Iy, G, J,
//           ['-Ay', Ay], ['-Az', Az], ['-Iyz', Iyz], ['-Cw', Cw], ['-mass', rho])
//   section('FrameFiber', tag, '-GJ', GJ, ['-GAy', GAy], ['-GAz', GAz],
//           ['-G', G, '-J', J, '-Ay', Ay, '-Az', Az], ['-mass', rho],
//           '-fibers', y1, z1, A1, mat1, ...)
//     (and also supports standard OpenSeesPy sub-commands via FiberSectionBuilder
//      or inline -fiber y z A matTag)
//
//===----------------------------------------------------------------------===//
#include <cstring>
#include <string>
#include <vector>

#include <elementAPI.h>
#include <ElasticLinearFrameSection3d.h>
#include <FrameFiberSection3d.h>
#include <UniaxialMaterial.h>

using namespace OpenSees;

void *OPS_ElasticFrameSection()
{
  int numArgs = OPS_GetNumRemainingInputArgs();
  if (numArgs < 7) {
    opserr << "WARNING insufficient arguments for ElasticFrame section\n";
    opserr << "Want: section ElasticFrame tag? E? A? Iz? Iy? G? J? "
              "<-Ay Ay?> <-Az Az?> <-Iyz Iyz?> <-Cw Cw?> <-mass m?>\n";
    return nullptr;
  }

  int tag = 0;
  int num = 1;
  if (OPS_GetIntInput(&num, &tag) < 0) {
    opserr << "WARNING invalid tag for ElasticFrame section\n";
    return nullptr;
  }

  double ddata[6] = {0.0};
  num = 6;
  if (OPS_GetDoubleInput(&num, ddata) < 0) {
    opserr << "WARNING invalid E A Iz Iy G J for ElasticFrame section\n";
    return nullptr;
  }

  Frame::Shape shape(3, 6);
  shape.E  = ddata[0];
  shape.A  = ddata[1];
  shape.Iz = ddata[2];
  shape.Iy = ddata[3];
  shape.G  = ddata[4];
  shape.J  = ddata[5];

  double mass = 0.0;
  bool use_mass = false;

  while (OPS_GetNumRemainingInputArgs() > 0) {
    std::string opt = OPS_GetString();
    double val = 0.0;
    int one = 1;
    if (opt == "-Ay" || opt == "-alphaY") {
      if (OPS_GetDoubleInput(&one, &val) < 0) return nullptr;
      shape.Ay = (opt == "-alphaY") ? (val * shape.A) : val;
    } else if (opt == "-Az" || opt == "-alphaZ") {
      if (OPS_GetDoubleInput(&one, &val) < 0) return nullptr;
      shape.Az = (opt == "-alphaZ") ? (val * shape.A) : val;
    } else if (opt == "-Iyz") {
      if (OPS_GetDoubleInput(&one, &val) < 0) return nullptr;
      shape.Iyz = val;
    } else if (opt == "-Cw") {
      if (OPS_GetDoubleInput(&one, &val) < 0) return nullptr;
      shape.Cw = val;
    } else if (opt == "-Qy") {
      if (OPS_GetDoubleInput(&one, &val) < 0) return nullptr;
      shape.Qy = val;
    } else if (opt == "-Qz") {
      if (OPS_GetDoubleInput(&one, &val) < 0) return nullptr;
      shape.Qz = val;
    } else if (opt == "-mass" || opt == "-rho") {
      if (OPS_GetDoubleInput(&one, &val) < 0) return nullptr;
      mass = val;
      use_mass = true;
    } else {
      opserr << "WARNING ElasticFrame: unknown option " << opt.c_str() << "\n";
      return nullptr;
    }
  }

  if (shape.validate() < 0)
    return nullptr;

  return new ElasticLinearFrameSection3d(tag, shape, mass, use_mass);
}

void *OPS_FrameFiberSection()
{
  int numArgs = OPS_GetNumRemainingInputArgs();
  if (numArgs < 1) {
    opserr << "WARNING insufficient arguments for FrameFiber section\n";
    opserr << "Want: section FrameFiber tag? <-GJ GJ?> <-GAy GAy?> <-GAz GAz?> "
              "<-G G? -J J? -Ay Ay? -Az Az?> <-mass m?> "
              "<-fiber y? z? A? matTag?> ...\n";
    return nullptr;
  }

  int tag = 0;
  int one = 1;
  if (OPS_GetIntInput(&one, &tag) < 0) {
    opserr << "WARNING invalid tag for FrameFiber section\n";
    return nullptr;
  }

  struct FiberEntry {
    double y, z, A;
    UniaxialMaterial *mat;
  };
  std::vector<FiberEntry> entries;

  double G = 1.0;
  double J = 1.0;
  double Ay = 0.0;
  double Az = 0.0;
  bool hasG = false, hasJ = false, hasGJ = false, hasGAy = false, hasGAz = false;
  double GJ = 0.0, GAy = 0.0, GAz = 0.0;
  double mass = 0.0;
  bool use_mass = false;

  while (OPS_GetNumRemainingInputArgs() > 0) {
    std::string opt = OPS_GetString();
    double val = 0.0;
    if (opt == "-GJ") {
      if (OPS_GetDoubleInput(&one, &val) < 0) return nullptr;
      GJ = val;
      hasGJ = true;
    } else if (opt == "-GAy") {
      if (OPS_GetDoubleInput(&one, &val) < 0) return nullptr;
      GAy = val;
      hasGAy = true;
    } else if (opt == "-GAz") {
      if (OPS_GetDoubleInput(&one, &val) < 0) return nullptr;
      GAz = val;
      hasGAz = true;
    } else if (opt == "-G") {
      if (OPS_GetDoubleInput(&one, &val) < 0) return nullptr;
      G = val;
      hasG = true;
    } else if (opt == "-J") {
      if (OPS_GetDoubleInput(&one, &val) < 0) return nullptr;
      J = val;
      hasJ = true;
    } else if (opt == "-Ay") {
      if (OPS_GetDoubleInput(&one, &val) < 0) return nullptr;
      Ay = val;
    } else if (opt == "-Az") {
      if (OPS_GetDoubleInput(&one, &val) < 0) return nullptr;
      Az = val;
    } else if (opt == "-mass" || opt == "-rho") {
      if (OPS_GetDoubleInput(&one, &val) < 0) return nullptr;
      mass = val;
      use_mass = true;
    } else if (opt == "-fiber") {
      if (OPS_GetNumRemainingInputArgs() < 4) {
        opserr << "WARNING FrameFiber -fiber requires y z area matTag\n";
        return nullptr;
      }
      double fdata[3];
      int three = 3;
      int matTag = 0;
      if (OPS_GetDoubleInput(&three, fdata) < 0) return nullptr;
      if (OPS_GetIntInput(&one, &matTag) < 0) return nullptr;
      UniaxialMaterial *mat = OPS_getUniaxialMaterial(matTag);
      if (mat == nullptr) {
        opserr << "WARNING FrameFiber: UniaxialMaterial " << matTag << " not found\n";
        return nullptr;
      }
      entries.push_back({fdata[0], fdata[1], fdata[2], mat});
    } else {
      opserr << "WARNING FrameFiber: unknown option " << opt.c_str() << "\n";
      return nullptr;
    }
  }

  Frame::Shape shape(3, 6);
  double totalA = 0.0, Iy = 0.0, Iz = 0.0;
  for (const auto &f : entries) {
    totalA += f.A;
    Iz += f.A * f.y * f.y;
    Iy += f.A * f.z * f.z;
  }
  shape.A  = (totalA > 0.0) ? totalA : 1.0;
  shape.E  = 1.0;
  shape.Iy = (Iy > 0.0) ? Iy : 1.0;
  shape.Iz = (Iz > 0.0) ? Iz : 1.0;

  if (hasGJ) {
    shape.G = 1.0;
    shape.J = GJ;
    if (hasGAy) shape.Ay = GAy;
    if (hasGAz) shape.Az = GAz;
  } else {
    shape.G = hasG ? G : 1.0;
    shape.J = hasJ ? J : 1.0;
    if (Ay > 0.0) shape.Ay = Ay;
    if (Az > 0.0) shape.Az = Az;
    if (hasGAy && *shape.G > 0.0) shape.Ay = GAy / (*shape.G);
    if (hasGAz && *shape.G > 0.0) shape.Az = GAz / (*shape.G);
  }

  auto *sec = new FrameFiberSection3d(tag, (int)entries.size(), shape, mass, use_mass);
  for (const auto &f : entries)
    sec->addFiber(*f.mat, f.A, f.y, f.z);

  return sec;
}
