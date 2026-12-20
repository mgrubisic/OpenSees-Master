//===----------------------------------------------------------------------===//
//
//                                   xara
//                              https://xara.so
//
//===----------------------------------------------------------------------===//
//
// Copyright (c) 2025, OpenSees/Xara Developers
// All rights reserved.  No warranty, explicit or implicit, is provided.
//
// This source code is licensed under the BSD 2-Clause License.
// See LICENSE file or https://opensource.org/licenses/BSD-2-Clause
//
//===----------------------------------------------------------------------===//
//
// Eight node Brick02 element (stack-allocated MatrixND/VectorND formulation)
//
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>

#include <ID.h>
#include <Vector.h>
#include <Matrix.h>
#include <Element.h>
#include <Node.h>
#include <Domain.h>
#include <Brick02.h>
#include <shp3d.h>
#include <ElementResponse.h>
#include <Parameter.h>
#include <ElementalLoad.h>
#include <Channel.h>
#include <FEM_ObjectBroker.h>
#include <elementAPI.h>
#include <isoparametric.tpp>

using namespace OpenSees;

void *OPS_Brick02()
{
  if (OPS_GetNDM() != 3 || OPS_GetNDF() != 3) {
    opserr << "WARNING -- model dimensions and/or nodal DOF not compatible with Brick02 element (need ndm=3, ndf=3)\n";
    return nullptr;
  }

  if (OPS_GetNumRemainingInputArgs() < 10) {
    opserr << "WARNING insufficient arguments\n";
    opserr << "Want: element Brick02 eleTag? n1? n2? n3? n4? n5? n6? n7? n8? matTag? <b1? b2? b3?>\n";
    return nullptr;
  }

  int idata[10];
  int num = 10;
  if (OPS_GetIntInput(&num, idata) < 0) {
    opserr << "WARNING: invalid integer data for Brick02\n";
    return nullptr;
  }

  NDMaterial *mat = OPS_getNDMaterial(idata[9]);
  if (mat == nullptr) {
    opserr << "WARNING material not found for Brick02: matTag " << idata[9] << "\n";
    return nullptr;
  }

  double b[3] = {0.0, 0.0, 0.0};
  num = OPS_GetNumRemainingInputArgs();
  if (num > 3)
    num = 3;
  if (num > 0) {
    if (OPS_GetDoubleInput(&num, b) < 0) {
      opserr << "WARNING: invalid body force data for Brick02\n";
      return nullptr;
    }
  }

  std::array<int, 8> nodes = {
      idata[1], idata[2], idata[3], idata[4],
      idata[5], idata[6], idata[7], idata[8]};

  return new Brick02(idata[0], nodes, *mat, b[0], b[1], b[2]);
}

// static data
Matrix Brick02::mass(24, 24);
constexpr double Brick02::sg[2];
constexpr double Brick02::wg[NIP];

Brick02::Brick02()
  : Element(0, ELE_TAG_Brick02),
    conn(NEN), applyLoad(0), load(nullptr), Ki(nullptr),
    K_wrap(stiff.data(), NDOF, NDOF),
    p_wrap(&resid[0], NDOF),
    response_wrap(&response[0], NDOF),
    inertia_wrap(&inertia[0], NDOF)
{
  stiff.zero();
  resid.zero();
  response.zero();
  inertia.zero();

  for (unsigned int i = 0; i < NEN; i++) {
    materialPointers[i] = nullptr;
    theNodes[i] = nullptr;
  }

  b[0] = b[1] = b[2] = 0.0;
  appliedB[0] = appliedB[1] = appliedB[2] = 0.0;
}

Brick02::Brick02(int tag,
                 const std::array<int, 8> &nodes,
                 NDMaterial &theMaterial,
                 double b1, double b2, double b3)
  : Element(tag, ELE_TAG_Brick02),
    conn(NEN), applyLoad(0), load(nullptr), Ki(nullptr),
    K_wrap(stiff.data(), NDOF, NDOF),
    p_wrap(&resid[0], NDOF),
    response_wrap(&response[0], NDOF),
    inertia_wrap(&inertia[0], NDOF)
{
  stiff.zero();
  resid.zero();
  response.zero();
  inertia.zero();

  for (unsigned int i = 0; i < NEN; i++) {
    conn(i) = nodes[i];
    theNodes[i] = nullptr;
  }

  for (unsigned int i = 0; i < NIP; i++) {
    materialPointers[i] = theMaterial.getCopy("ThreeDimensional");
    if (materialPointers[i] == nullptr) {
      opserr << "Brick02::Brick02 - failed to get a ThreeDimensional copy of material\n";
    }
  }

  b[0] = b1;
  b[1] = b2;
  b[2] = b3;
  appliedB[0] = appliedB[1] = appliedB[2] = 0.0;
}

Brick02::~Brick02()
{
  for (unsigned int i = 0; i < NIP; i++) {
    delete materialPointers[i];
    materialPointers[i] = nullptr;
  }

  delete load;
  delete Ki;
}

void
Brick02::setDomain(Domain *theDomain)
{
  if (theDomain == nullptr) {
    for (unsigned int i = 0; i < NEN; i++)
      theNodes[i] = nullptr;
    this->DomainComponent::setDomain(theDomain);
    return;
  }

  for (unsigned int i = 0; i < NEN; i++) {
    theNodes[i] = theDomain->getNode(conn(i));
    if (theNodes[i] == nullptr) {
      opserr << "WARNING Brick02::setDomain - node " << conn(i) << " not found\n";
      return;
    }
  }

  this->DomainComponent::setDomain(theDomain);
  computeBasis();
  update();
}

int Brick02::getNumExternalNodes() const { return NEN; }
const ID &Brick02::getExternalNodes() { return conn; }
Node **Brick02::getNodePtrs() { return &theNodes[0]; }
int Brick02::getNumDOF() { return NDOF; }

int
Brick02::commitState()
{
  int success = 0;
  if ((success = this->Element::commitState()) != 0)
    opserr << "Brick02::commitState() - failed in base class\n";

  for (unsigned int i = 0; i < NIP; i++)
    success += materialPointers[i]->commitState();

  return success;
}

int
Brick02::revertToLastCommit()
{
  int success = 0;
  for (unsigned int i = 0; i < NIP; i++)
    success += materialPointers[i]->revertToLastCommit();

  return success;
}

int
Brick02::revertToStart()
{
  int success = 0;
  for (unsigned int i = 0; i < NIP; i++)
    success += materialPointers[i]->revertToStart();

  return success;
}

const Matrix &
Brick02::getTangentStiff()
{
  return K_wrap;
}

const Matrix &
Brick02::getInitialStiff()
{
  if (Ki != nullptr)
    return *Ki;

  MatrixND<NDOF, NDOF> initial{};
  computeBasis();

  int count = 0;
  for (int i = 0; i < 2; i++) {
    for (int j = 0; j < 2; j++) {
      for (int k = 0; k < 2; k++) {
        const double gaussPoint[NDM] = {sg[i], sg[j], sg[k]};
        double xsj;
        double shp[4][NEN];
        shp3d(gaussPoint, xsj, shp, xl);

        const int ip = count++;
        const double dvol = wg[ip] * xsj;
        const Matrix &Dmat = materialPointers[ip]->getInitialTangent();
        MatrixND<NST, NST> D;
        for (unsigned int r = 0; r < NST; r++)
          for (unsigned int c = 0; c < NST; c++)
            D(r, c) = Dmat(r, c);

        MatrixND<NST, NDF> B[NEN];
        MatrixND<NDF, NST> BTD[NEN];
        for (unsigned int node = 0; node < NEN; node++) {
          computeB(node, shp, B[node]);
          BTD[node].addMatrixTransposeProduct(0.0, B[node], D, dvol);
        }

        for (unsigned int jnode = 0; jnode < NEN; jnode++) {
          for (unsigned int knode = 0; knode < NEN; knode++) {
            MatrixND<NDF, NDF> stiffJK;
            stiffJK.addMatrixProduct(0.0, BTD[jnode], B[knode], 1.0);
            initial.assemble(stiffJK, NDF * jnode, NDF * knode, 1.0);
          }
        }
      }
    }
  }

  Ki = new Matrix(NDOF, NDOF);
  for (unsigned int j = 0; j < NDOF; j++)
    for (unsigned int i = 0; i < NDOF; i++)
      (*Ki)(i, j) = initial(i, j);

  return *Ki;
}

const Matrix &
Brick02::getMass()
{
  inertia.zero();
  formInertiaTerms(1, inertia_wrap);
  return mass;
}

int
Brick02::update()
{
  // strains ordered: eps11, eps22, eps33, 2*eps12, 2*eps23, 2*eps13
  stiff.zero();
  resid.zero();

  int count = 0;
  for (int i = 0; i < 2; i++) {
    for (int j = 0; j < 2; j++) {
      for (int k = 0; k < 2; k++) {
        const double gaussPoint[NDM] = {sg[i], sg[j], sg[k]};
        double xsj;
        double shp[4][NEN];
        shp3d(gaussPoint, xsj, shp, xl);

        const double dvol = wg[count] * xsj;

        VectorND<NST> strain{};
        MatrixND<NST, NDF> B[NEN];

        for (unsigned int node = 0; node < NEN; node++) {
          const double b00 = shp[0][node];
          const double b11 = shp[1][node];
          const double b22 = shp[2][node];
          const double b30 = shp[1][node];
          const double b31 = shp[0][node];
          const double b41 = shp[2][node];
          const double b42 = shp[1][node];
          const double b50 = shp[2][node];
          const double b52 = shp[0][node];

          const Vector &ul = theNodes[node]->getTrialDisp();
          const double ul0 = ul(0);
          const double ul1 = ul(1);
          const double ul2 = ul(2);

          strain(0) += b00 * ul0;
          strain(1) += b11 * ul1;
          strain(2) += b22 * ul2;
          strain(3) += b30 * ul0 + b31 * ul1;
          strain(4) += b41 * ul1 + b42 * ul2;
          strain(5) += b50 * ul0 + b52 * ul2;

          computeB(node, shp, B[node]);
        }

        Vector strainVec(&strain[0], NST);
        materialPointers[count]->setTrialStrain(strainVec);

        const Vector &stress = materialPointers[count]->getStress();
        const Matrix &Dmat = materialPointers[count]->getTangent();
        MatrixND<NST, NST> D;
        for (unsigned int r = 0; r < NST; r++)
          for (unsigned int c = 0; c < NST; c++)
            D(r, c) = Dmat(r, c);

        const double stress0 = stress(0) * dvol;
        const double stress1 = stress(1) * dvol;
        const double stress2 = stress(2) * dvol;
        const double stress3 = stress(3) * dvol;
        const double stress4 = stress(4) * dvol;
        const double stress5 = stress(5) * dvol;

        MatrixND<NDF, NST> BTD[NEN];
        for (unsigned int node = 0; node < NEN; node++)
          BTD[node].addMatrixTransposeProduct(0.0, B[node], D, dvol);

        for (unsigned int jnode = 0; jnode < NEN; jnode++) {
          const double b00 = shp[0][jnode];
          const double b11 = shp[1][jnode];
          const double b22 = shp[2][jnode];
          const double b30 = shp[1][jnode];
          const double b31 = shp[0][jnode];
          const double b41 = shp[2][jnode];
          const double b42 = shp[1][jnode];
          const double b50 = shp[2][jnode];
          const double b52 = shp[0][jnode];

          const int jj = NDF * jnode;
          resid(jj + 0) += b00 * stress0 + b30 * stress3 + b50 * stress5;
          resid(jj + 1) += b11 * stress1 + b31 * stress3 + b41 * stress4;
          resid(jj + 2) += b22 * stress2 + b42 * stress4 + b52 * stress5;

          for (unsigned int p = 0; p < NDF; p++) {
            if (applyLoad == 0)
              resid(jj + p) -= dvol * b[p] * shp[3][jnode];
            else
              resid(jj + p) -= dvol * appliedB[p] * shp[3][jnode];
          }

          for (unsigned int knode = 0; knode < NEN; knode++) {
            MatrixND<NDF, NDF> stiffJK;
            stiffJK.addMatrixProduct(0.0, BTD[jnode], B[knode], 1.0);
            stiff.assemble(stiffJK, jj, NDF * knode, 1.0);
          }
        }

        count++;
      }
    }
  }

  return 0;
}

void
Brick02::formInertiaTerms(int tangFlag, Vector &res)
{
  if (tangFlag == 1)
    mass.Zero();

  int count = 0;
  for (int i = 0; i < 2; i++) {
    for (int j = 0; j < 2; j++) {
      for (int k = 0; k < 2; k++) {
        const double gaussPoint[NDM] = {sg[i], sg[j], sg[k]};
        double xsj;
        double shp[4][NEN];
        shp3d(gaussPoint, xsj, shp, xl);

        const int ip = count++;
        const double dvol = wg[ip] * xsj;

        double momentum[NDF] = {0.0, 0.0, 0.0};
        for (unsigned int node = 0; node < NEN; node++) {
          const Vector &accel = theNodes[node]->getTrialAccel();
          for (unsigned int p = 0; p < NDF; p++)
            momentum[p] += shp[3][node] * accel(p);
        }

        const double rho = materialPointers[ip]->getRho();
        for (unsigned int p = 0; p < NDF; p++)
          momentum[p] *= rho;

        for (unsigned int jnode = 0; jnode < NEN; jnode++) {
          const int jj = NDF * jnode;
          double temp = shp[3][jnode] * dvol;

          for (unsigned int p = 0; p < NDF; p++)
            res(jj + p) += temp * momentum[p];

          if (tangFlag == 1) {
            temp *= rho;
            for (unsigned int knode = 0; knode < NEN; knode++) {
              const double massJK = temp * shp[3][knode];
              const int kk = NDF * knode;
              for (unsigned int p = 0; p < NDF; p++)
                mass(jj + p, kk + p) += massJK;
            }
          }
        }
      }
    }
  }
}

void
Brick02::zeroLoad()
{
  if (load != nullptr)
    load->Zero();

  applyLoad = 0;
  appliedB[0] = appliedB[1] = appliedB[2] = 0.0;
}

int
Brick02::addLoad(ElementalLoad *theLoad, double loadFactor)
{
  int type;
  const Vector &data = theLoad->getData(type, loadFactor);

  if (type == LOAD_TAG_BrickSelfWeight) {
    applyLoad = 1;
    appliedB[0] += loadFactor * b[0];
    appliedB[1] += loadFactor * b[1];
    appliedB[2] += loadFactor * b[2];
    return 0;
  } else if (type == LOAD_TAG_SelfWeight) {
    applyLoad = 1;
    appliedB[0] += loadFactor * data(0) * b[0];
    appliedB[1] += loadFactor * data(1) * b[1];
    appliedB[2] += loadFactor * data(2) * b[2];
    return 0;
  } else {
    opserr << "Brick02::addLoad() - ele with tag: " << this->getTag()
           << " does not deal with load type: " << type << "\n";
    return -1;
  }
}

int
Brick02::addInertiaLoadToUnbalance(const Vector &accel)
{
  static Vector r(NDOF);
  bool allZero = true;
  for (unsigned int i = 0; i < NEN; i++) {
    const Vector &Raccel = theNodes[i]->getRV(accel);
    for (unsigned int j = 0; j < NDF; j++) {
      r(i * NDF + j) = Raccel(j);
      if (Raccel(j) != 0.0)
        allZero = false;
    }
  }
  if (allZero)
    return 0;

  if (load == nullptr)
    load = new Vector(NDOF);

  const Matrix &M = this->getMass();
  load->addMatrixVector(1.0, M, r, -1.0);
  return 0;
}

const Vector &
Brick02::getResistingForce()
{
  if (load == nullptr)
    return p_wrap;

  response = resid;
  response_wrap -= *load;
  return response_wrap;
}

const Vector &
Brick02::getResistingForceIncInertia()
{
  response = resid;
  formInertiaTerms(0, response_wrap);

  if (alphaM != 0.0 || betaK != 0.0 || betaK0 != 0.0 || betaKc != 0.0)
    response_wrap += this->getRayleighDampingForces();

  if (load != nullptr)
    response_wrap -= *load;

  return response_wrap;
}

void
Brick02::computeBasis()
{
  for (unsigned int i = 0; i < NEN; i++) {
    const Vector &coorI = theNodes[i]->getCrds();
    xl[0][i] = coorI(0);
    xl[1][i] = coorI(1);
    xl[2][i] = coorI(2);
  }
}

const MatrixND<6, 3> &
Brick02::computeB(int node,
                  const double shp[4][8],
                  MatrixND<6, 3> &B) const noexcept
{
  B.zero();
  B(0, 0) = shp[0][node];
  B(1, 1) = shp[1][node];
  B(2, 2) = shp[2][node];

  B(3, 0) = shp[1][node];
  B(3, 1) = shp[0][node];

  B(4, 1) = shp[2][node];
  B(4, 2) = shp[1][node];

  B(5, 0) = shp[2][node];
  B(5, 2) = shp[0][node];

  return B;
}

Response *
Brick02::setResponse(const char **argv, int argc, OPS_Stream &output)
{
  Response *theResponse = nullptr;
  char outputData[32];

  output.tag("ElementOutput");
  output.attr("eleType", "Brick02");
  output.attr("eleTag", this->getTag());
  for (int i = 1; i <= 8; i++) {
    std::snprintf(outputData, sizeof(outputData), "node%d", i);
    output.attr(outputData, theNodes[i - 1]->getTag());
  }

  if (strcmp(argv[0], "force") == 0 || strcmp(argv[0], "forces") == 0) {
    for (int i = 1; i <= 8; i++) {
      std::snprintf(outputData, sizeof(outputData), "P1_%d", i);
      output.tag("ResponseType", outputData);
      std::snprintf(outputData, sizeof(outputData), "P2_%d", i);
      output.tag("ResponseType", outputData);
      std::snprintf(outputData, sizeof(outputData), "P3_%d", i);
      output.tag("ResponseType", outputData);
    }
    theResponse = new ElementResponse(this, 1, Vector(NDOF));
  } else if (strcmp(argv[0], "material") == 0 || strcmp(argv[0], "integrPoint") == 0) {
    if (argc < 3) {
      output.endTag();
      return nullptr;
    }
    int pointNum = atoi(argv[1]);
    if (pointNum > 0 && pointNum <= (int)NIP) {
      output.tag("GaussPoint");
      output.attr("number", pointNum);
      theResponse = materialPointers[pointNum - 1]->setResponse(&argv[2], argc - 2, output);
      output.endTag();
    }
  } else if (strcmp(argv[0], "stresses") == 0 || strcmp(argv[0], "stress") == 0) {
    for (unsigned int i = 0; i < NIP; i++) {
      output.tag("GaussPoint");
      output.attr("number", (int)i + 1);
      output.tag("NdMaterialOutput");
      output.attr("classType", materialPointers[i]->getClassTag());
      output.attr("tag", materialPointers[i]->getTag());
      output.tag("ResponseType", "sigma11");
      output.tag("ResponseType", "sigma22");
      output.tag("ResponseType", "sigma33");
      output.tag("ResponseType", "sigma12");
      output.tag("ResponseType", "sigma23");
      output.tag("ResponseType", "sigma13");
      output.endTag();
      output.endTag();
    }
    theResponse = new ElementResponse(this, 3, Vector(NST * NIP));
  } else if (strcmp(argv[0], "strains") == 0 || strcmp(argv[0], "strain") == 0) {
    for (unsigned int i = 0; i < NIP; i++) {
      output.tag("GaussPoint");
      output.attr("number", (int)i + 1);
      output.tag("NdMaterialOutput");
      output.attr("classType", materialPointers[i]->getClassTag());
      output.attr("tag", materialPointers[i]->getTag());
      output.tag("ResponseType", "eps11");
      output.tag("ResponseType", "eps22");
      output.tag("ResponseType", "eps33");
      output.tag("ResponseType", "eps12");
      output.tag("ResponseType", "eps23");
      output.tag("ResponseType", "eps13");
      output.endTag();
      output.endTag();
    }
    theResponse = new ElementResponse(this, 4, Vector(NST * NIP));
  } else if (strcmp(argv[0], "stressAtNodes") == 0) {
    theResponse = new ElementResponse(this, 11, Vector(NST * NEN));
  }

  output.endTag();
  return theResponse;
}

int
Brick02::getResponse(int responseID, Information &eleInfo)
{
  static Vector stresses(NST * NIP);

  if (responseID == 1)
    return eleInfo.setVector(this->getResistingForce());
  else if (responseID == 2)
    return eleInfo.setMatrix(this->getTangentStiff());
  else if (responseID == 3) {
    int cnt = 0;
    for (unsigned int i = 0; i < NIP; i++) {
      const Vector &sigma = materialPointers[i]->getStress();
      for (unsigned int j = 0; j < NST; j++)
        stresses(cnt++) = sigma(j);
    }
    return eleInfo.setVector(stresses);
  } else if (responseID == 4) {
    int cnt = 0;
    for (unsigned int i = 0; i < NIP; i++) {
      const Vector &eps = materialPointers[i]->getStrain();
      for (unsigned int j = 0; j < NST; j++)
        stresses(cnt++) = eps(j);
    }
    return eleInfo.setVector(stresses);
  } else if (responseID == 11) {
    static const MatrixND<8, 8> We {{
        2.549038105676660, -0.683012701892219,  0.183012701892219, -0.683012701892219, -0.683012701892219,  0.183012701892219, -0.049038105676658,  0.183012701892219,
       -0.683012701892219,  2.549038105676660, -0.683012701892219,  0.183012701892219,  0.183012701892219, -0.683012701892219,  0.183012701892219, -0.049038105676658,
        0.183012701892219, -0.683012701892219,  2.549038105676660, -0.683012701892219, -0.049038105676658,  0.183012701892219, -0.683012701892219,  0.183012701892219,
       -0.683012701892219,  0.183012701892219, -0.683012701892219,  2.549038105676660,  0.183012701892219, -0.049038105676658,  0.183012701892219, -0.683012701892219,
       -0.683012701892219,  0.183012701892219, -0.049038105676658,  0.183012701892219,  2.549038105676660, -0.683012701892219,  0.183012701892219, -0.683012701892219,
        0.183012701892219, -0.683012701892219,  0.183012701892219, -0.049038105676658, -0.683012701892219,  2.549038105676660, -0.683012701892219,  0.183012701892219,
       -0.049038105676658,  0.183012701892219, -0.683012701892219,  0.183012701892219,  0.183012701892219, -0.683012701892219,  2.549038105676660, -0.683012701892219,
        0.183012701892219, -0.049038105676658,  0.183012701892219, -0.683012701892219, -0.683012701892219,  0.183012701892219, -0.683012701892219,  2.549038105676660
    }};

    static VectorND<NST * NEN> stressAtNodes;
    static Vector output(&stressAtNodes[0], NST * NEN);

    stressAtNodes.zero();
    Xara::StressExtrapolation<NEN, NIP, NST>(materialPointers, We, stressAtNodes);
    return eleInfo.setVector(output);
  }
  return -1;
}

int
Brick02::setParameter(const char **argv, int argc, Parameter &param)
{
  if (argc < 1)
    return -1;

  int res = -1;
  if ((strstr(argv[0], "material") != nullptr) && (strcmp(argv[0], "materialState") != 0)) {
    if (argc < 3)
      return -1;
    int pointNum = atoi(argv[1]);
    if (pointNum > 0 && pointNum <= (int)NIP)
      return materialPointers[pointNum - 1]->setParameter(&argv[2], argc - 2, param);
    return -1;
  } else {
    for (unsigned int i = 0; i < NIP; i++) {
      int matRes = materialPointers[i]->setParameter(argv, argc, param);
      if (matRes != -1)
        res = matRes;
    }
  }
  return res;
}

int
Brick02::updateParameter(int parameterID, Information &info)
{
  int res = -1;
  if (parameterID == -1)
    return -1;

  for (unsigned int i = 0; i < NIP; i++) {
    int matRes = materialPointers[i]->updateParameter(parameterID, info);
    if (matRes != -1)
      res = matRes;
  }
  return res;
}

int
Brick02::sendSelf(int commitTag, Channel &theChannel)
{
  int res = 0;
  int dataTag = this->getDbTag();

  static Vector data(8);
  data(0) = this->getTag();
  data(1) = b[0];
  data(2) = b[1];
  data(3) = b[2];
  data(4) = alphaM;
  data(5) = betaK;
  data(6) = betaK0;
  data(7) = betaKc;

  res += theChannel.sendVector(dataTag, commitTag, data);
  if (res < 0) {
    opserr << "Brick02::sendSelf() - failed to send data\n";
    return res;
  }

  static ID idData(2 * NIP + NEN);
  for (unsigned int i = 0; i < NIP; i++) {
    idData(i) = materialPointers[i]->getClassTag();
    int matDbTag = materialPointers[i]->getDbTag();
    if (matDbTag == 0) {
      matDbTag = theChannel.getDbTag();
      if (matDbTag != 0)
        materialPointers[i]->setDbTag(matDbTag);
    }
    idData(i + NIP) = matDbTag;
  }
  for (unsigned int i = 0; i < NEN; i++)
    idData(2 * NIP + i) = conn(i);

  res += theChannel.sendID(dataTag, commitTag, idData);
  if (res < 0) {
    opserr << "Brick02::sendSelf() - failed to send ID data\n";
    return res;
  }

  for (unsigned int i = 0; i < NIP; i++) {
    res += materialPointers[i]->sendSelf(commitTag, theChannel);
    if (res < 0) {
      opserr << "Brick02::sendSelf() - material " << i << " failed to sendSelf\n";
      return res;
    }
  }
  return res;
}

int
Brick02::recvSelf(int commitTag, Channel &theChannel, FEM_ObjectBroker &theBroker)
{
  int res = 0;
  int dataTag = this->getDbTag();

  static Vector data(8);
  res += theChannel.recvVector(dataTag, commitTag, data);
  if (res < 0) {
    opserr << "Brick02::recvSelf() - failed to recv data\n";
    return res;
  }

  this->setTag((int)data(0));
  b[0] = data(1);
  b[1] = data(2);
  b[2] = data(3);
  alphaM = data(4);
  betaK  = data(5);
  betaK0 = data(6);
  betaKc = data(7);

  static ID idData(2 * NIP + NEN);
  res += theChannel.recvID(dataTag, commitTag, idData);
  if (res < 0) {
    opserr << "Brick02::recvSelf() - failed to recv ID data\n";
    return res;
  }

  for (unsigned int i = 0; i < NEN; i++)
    conn(i) = idData(2 * NIP + i);

  for (unsigned int i = 0; i < NIP; i++) {
    int matClassTag = idData(i);
    int matDbTag = idData(i + NIP);

    if (materialPointers[i] == nullptr) {
      materialPointers[i] = theBroker.getNewNDMaterial(matClassTag);
    } else if (materialPointers[i]->getClassTag() != matClassTag) {
      delete materialPointers[i];
      materialPointers[i] = theBroker.getNewNDMaterial(matClassTag);
    }
    if (materialPointers[i] == nullptr) {
      opserr << "Brick02::recvSelf() - failed to get material of classTag " << matClassTag << "\n";
      return -1;
    }
    materialPointers[i]->setDbTag(matDbTag);
    res += materialPointers[i]->recvSelf(commitTag, theChannel, theBroker);
    if (res < 0) {
      opserr << "Brick02::recvSelf() - material " << i << " failed to recvSelf\n";
      return res;
    }
  }
  return res;
}

void
Brick02::Print(OPS_Stream &s, int flag)
{
  if (flag == OPS_PRINT_PRINTMODEL_JSON) {
    s << "\t\t{";
    s << "\"name\": " << this->getTag() << ", ";
    s << "\"type\": \"Brick02\", ";
    s << "\"nodes\": [" << conn(0);
    for (unsigned int i = 1; i < NEN; i++)
      s << ", " << conn(i);
    s << "], ";
    s << "\"bodyForces\": [" << b[0] << ", " << b[1] << ", " << b[2] << "], ";
    s << "\"material\": [" << materialPointers[0]->getTag() << "]}";
    return;
  }

  if (flag == OPS_PRINT_CURRENTSTATE) {
    s << "Standard Eight Node Brick02\n";
    s << "Element Number: " << this->getTag() << "\n";
    s << "Nodes: " << conn;
    s << "Material Information:\n";
    if (materialPointers[0] != nullptr)
      materialPointers[0]->Print(s, flag);
    s << "Body Forces: " << b[0] << " " << b[1] << " " << b[2] << "\n";
    s << "Resisting Force (no inertia): " << this->getResistingForce();
  }
}
