/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
**          Pacific Earthquake Engineering Research Center            **
** ****************************************************************** */
//
// 9-node quadratic NURBS / Isogeometric Reissner-Mindlin shell element
// (IGAShellMITC9) with drilling degree of freedom.
// Control net ordering (3x3 tensor product in parametric (u, v) in [0,1]^2):
//   v=0: node 1 (u=0), node 2 (u=1/2), node 3 (u=1)
//   v=1/2: node 4 (u=0), node 5 (u=1/2), node 6 (u=1)
//   v=1: node 7 (u=0), node 8 (u=1/2), node 9 (u=1)
//
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <algorithm>
#include <string>

#include <ID.h>
#include <Vector.h>
#include <Matrix.h>
#include <Element.h>
#include <Node.h>
#include <SectionForceDeformation.h>
#include <Domain.h>
#include <IGAShellMITC9.h>
#include <R3vectors.h>
#include <ElementResponse.h>
#include <Channel.h>
#include <FEM_ObjectBroker.h>
#include <elementAPI.h>

void *OPS_IGAShellMITC9()
{
  if (OPS_GetNDM() != 3 || OPS_GetNDF() != 6) {
    opserr << "WARNING -- IGAShellMITC9 requires ndm=3, ndf=6\n";
    return nullptr;
  }

  if (OPS_GetNumRemainingInputArgs() < 11) {
    opserr << "WARNING insufficient arguments\n";
    opserr << "Want: element IGAShellMITC9 eleTag? n1..n9? secTag? <-weights w1..w9>\n";
    return nullptr;
  }

  int iData[11];
  int numData = 11;
  if (OPS_GetIntInput(&numData, iData) < 0) {
    opserr << "WARNING invalid integer args for IGAShellMITC9\n";
    return nullptr;
  }

  SectionForceDeformation *theSection = OPS_getSectionForceDeformation(iData[10]);
  if (theSection == nullptr) {
    opserr << "ERROR: element IGAShellMITC9 " << iData[0]
           << " section " << iData[10] << " not found\n";
    return nullptr;
  }

  std::array<double, 9> weights = {1, 1, 1, 1, 1, 1, 1, 1, 1};
  while (OPS_GetNumRemainingInputArgs() > 0) {
    std::string opt = OPS_GetString();
    if (opt == "-weights" || opt == "-weight") {
      if (OPS_GetNumRemainingInputArgs() < 9) {
        opserr << "WARNING IGAShellMITC9 -weights requires 9 positive values\n";
        return nullptr;
      }
      int nw = 9;
      double w[9];
      if (OPS_GetDoubleInput(&nw, w) < 0) {
        opserr << "WARNING IGAShellMITC9 invalid weights\n";
        return nullptr;
      }
      for (int i = 0; i < 9; ++i) {
        if (w[i] <= 0.0) {
          opserr << "WARNING IGAShellMITC9 weights must be strictly positive\n";
          return nullptr;
        }
        weights[i] = w[i];
      }
    }
  }

  return new IGAShellMITC9(
      iData[0],
      iData[1], iData[2], iData[3],
      iData[4], iData[5], iData[6],
      iData[7], iData[8], iData[9],
      *theSection, weights);
}

constexpr double IGAShellMITC9::gp1d[3];
constexpr double IGAShellMITC9::gw1d[3];

IGAShellMITC9::IGAShellMITC9()
  : Element(0, ELE_TAG_IGAShellMITC9),
    connectedExternalNodes(NEN),
    cpWeights{1, 1, 1, 1, 1, 1, 1, 1, 1},
    Ktt(0.0),
    stiff(NDOF, NDOF),
    resid(NDOF),
    mass(NDOF, NDOF),
    load(nullptr),
    Ki(nullptr)
{
  for (int i = 0; i < NEN; ++i) {
    nodePointers[i] = nullptr;
    xl[0][i] = xl[1][i] = 0.0;
  }
  for (int i = 0; i < NGAUSS; ++i)
    materialPointers[i] = nullptr;
  for (int i = 0; i < 3; ++i)
    g1[i] = g2[i] = g3[i] = 0.0;
}

IGAShellMITC9::IGAShellMITC9(int tag,
                             int node1, int node2, int node3,
                             int node4, int node5, int node6,
                             int node7, int node8, int node9,
                             SectionForceDeformation &theMaterial,
                             const std::array<double, 9> &weights)
  : Element(tag, ELE_TAG_IGAShellMITC9),
    connectedExternalNodes(NEN),
    cpWeights(weights),
    Ktt(0.0),
    stiff(NDOF, NDOF),
    resid(NDOF),
    mass(NDOF, NDOF),
    load(nullptr),
    Ki(nullptr)
{
  connectedExternalNodes(0) = node1;
  connectedExternalNodes(1) = node2;
  connectedExternalNodes(2) = node3;
  connectedExternalNodes(3) = node4;
  connectedExternalNodes(4) = node5;
  connectedExternalNodes(5) = node6;
  connectedExternalNodes(6) = node7;
  connectedExternalNodes(7) = node8;
  connectedExternalNodes(8) = node9;

  for (int i = 0; i < NEN; ++i) {
    nodePointers[i] = nullptr;
    xl[0][i] = xl[1][i] = 0.0;
  }
  for (int i = 0; i < NGAUSS; ++i) {
    materialPointers[i] = theMaterial.getCopy();
    if (materialPointers[i] == nullptr) {
      opserr << "IGAShellMITC9::constructor - failed to get copy of section\n";
    }
  }
  for (int i = 0; i < 3; ++i)
    g1[i] = g2[i] = g3[i] = 0.0;
}

IGAShellMITC9::~IGAShellMITC9()
{
  for (int i = 0; i < NGAUSS; ++i) {
    delete materialPointers[i];
    materialPointers[i] = nullptr;
  }
  delete load;
  delete Ki;
}

void
IGAShellMITC9::setDomain(Domain *theDomain)
{
  if (theDomain == nullptr) {
    for (int i = 0; i < NEN; ++i)
      nodePointers[i] = nullptr;
    this->DomainComponent::setDomain(theDomain);
    return;
  }

  for (int i = 0; i < NEN; ++i) {
    nodePointers[i] = theDomain->getNode(connectedExternalNodes(i));
    if (nodePointers[i] == nullptr) {
      opserr << "WARNING IGAShellMITC9::setDomain - no node "
             << connectedExternalNodes(i) << " exists in the model\n";
      return;
    }
  }

  // Compute drilling stiffness penalty parameter from membrane tangent eigenvalues
  const Matrix &dd = materialPointers[0]->getInitialTangent();
  Matrix ddMembrane(3, 3);
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      ddMembrane(i, j) = dd(i, j);

  Vector eig = LovelyEig(ddMembrane);
  Ktt = std::min(eig(2), std::min(eig(0), eig(1)));

  computeBasis();
  this->DomainComponent::setDomain(theDomain);
}

int IGAShellMITC9::getNumExternalNodes() const { return NEN; }
const ID &IGAShellMITC9::getExternalNodes() { return connectedExternalNodes; }
Node **IGAShellMITC9::getNodePtrs() { return nodePointers; }
int IGAShellMITC9::getNumDOF() { return NDOF; }

int
IGAShellMITC9::commitState()
{
  int success = this->Element::commitState();
  for (int i = 0; i < NGAUSS; ++i)
    success += materialPointers[i]->commitState();
  return success;
}

int
IGAShellMITC9::revertToLastCommit()
{
  int success = 0;
  for (int i = 0; i < NGAUSS; ++i)
    success += materialPointers[i]->revertToLastCommit();
  return success;
}

int
IGAShellMITC9::revertToStart()
{
  int success = 0;
  for (int i = 0; i < NGAUSS; ++i)
    success += materialPointers[i]->revertToStart();
  return success;
}

int
IGAShellMITC9::update()
{
  return 0;
}

const Matrix &
IGAShellMITC9::getTangentStiff()
{
  formResidAndTangent(1);
  return stiff;
}

const Matrix &
IGAShellMITC9::getInitialStiff()
{
  if (Ki != nullptr)
    return *Ki;

  Matrix initK(NDOF, NDOF);
  initK.Zero();

  double shp[3][NEN];
  Matrix Bmembrane(3, 2), Bbend(3, 3), Bshear(2, 3);
  Matrix BJ(NSTRESS, NDF), BK(NSTRESS, NDF), BJtranD(NDF, NSTRESS);
  double BdrillJ[NDF], BdrillK[NDF];

  int gp = 0;
  for (int qy = 0; qy < 3; ++qy) {
    for (int qx = 0; qx < 3; ++qx) {
      double xsj = 0.0;
      shape2dNURBS(gp1d[qx], gp1d[qy], shp, xsj);
      const double dvol = gw1d[qx] * gw1d[qy] * xsj;
      const Matrix &dd = materialPointers[gp++]->getInitialTangent();

      for (int j = 0; j < NEN; ++j) {
        computeBmembrane(j, shp, Bmembrane);
        computeBbend(j, shp, Bbend);
        computeBshear(j, shp, Bshear);
        assembleB(Bmembrane, Bbend, Bshear, BJ);
        // Negate bending rows 3..5 of BJ to match OpenSees ElasticMembranePlateSection sign convention
        for (int p = 3; p < 6; ++p)
          for (int q = 3; q < 6; ++q)
            BJ(p, q) *= -1.0;
        computeBdrill(j, shp, BdrillJ);

        BJtranD.addMatrixTransposeProduct(0.0, BJ, dd, dvol);
        for (int p = 0; p < NDF; ++p)
          BdrillJ[p] *= (Ktt * dvol);

        const int jj = NDF * j;
        for (int k = 0; k < NEN; ++k) {
          computeBmembrane(k, shp, Bmembrane);
          computeBbend(k, shp, Bbend);
          computeBshear(k, shp, Bshear);
          assembleB(Bmembrane, Bbend, Bshear, BK);
          computeBdrill(k, shp, BdrillK);

          const int kk = NDF * k;
          for (int p = 0; p < NDF; ++p) {
            for (int q = 0; q < NDF; ++q) {
              double val = BdrillJ[p] * BdrillK[q];
              for (int r = 0; r < NSTRESS; ++r)
                val += BJtranD(p, r) * BK(r, q);
              initK(jj + p, kk + q) += val;
            }
          }
        }
      }
    }
  }

  Ki = new Matrix(initK);
  return *Ki;
}

const Matrix &
IGAShellMITC9::getMass()
{
  formInertiaTerms(1);
  return mass;
}

void
IGAShellMITC9::zeroLoad()
{
  if (load != nullptr)
    load->Zero();
}

int
IGAShellMITC9::addLoad(ElementalLoad *, double)
{
  opserr << "IGAShellMITC9::addLoad - load type unknown for element with tag: "
         << this->getTag() << "\n";
  return -1;
}

int
IGAShellMITC9::addInertiaLoadToUnbalance(const Vector &accel)
{
  Vector r(NDOF);
  bool allZero = true;
  for (int i = 0; i < NEN; ++i) {
    const Vector &Ra = nodePointers[i]->getRV(accel);
    for (int j = 0; j < NDF; ++j) {
      r(i * NDF + j) = Ra(j);
      if (Ra(j) != 0.0)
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
IGAShellMITC9::getResistingForce()
{
  formResidAndTangent(0);
  if (load != nullptr)
    resid -= *load;
  return resid;
}

const Vector &
IGAShellMITC9::getResistingForceIncInertia()
{
  formResidAndTangent(0);
  formInertiaTerms(0);
  if (alphaM != 0.0 || betaK != 0.0 || betaK0 != 0.0 || betaKc != 0.0)
    resid += this->getRayleighDampingForces();
  if (load != nullptr)
    resid -= *load;
  return resid;
}

void
IGAShellMITC9::formInertiaTerms(int tangFlag)
{
  if (tangFlag == 1)
    mass.Zero();

  double shp[3][NEN];
  Vector momentum(NDF);

  int gp = 0;
  for (int qy = 0; qy < 3; ++qy) {
    for (int qx = 0; qx < 3; ++qx) {
      double xsj = 0.0;
      shape2dNURBS(gp1d[qx], gp1d[qy], shp, xsj);
      const double dvol = gw1d[qx] * gw1d[qy] * xsj;
      const double rhoH = materialPointers[gp++]->getRho();
      if (rhoH == 0.0)
        continue;

      momentum.Zero();
      for (int j = 0; j < NEN; ++j)
        momentum.addVector(1.0, nodePointers[j]->getTrialAccel(), shp[2][j]);
      momentum *= rhoH;

      for (int j = 0; j < NEN; ++j) {
        const int jj = NDF * j;
        double temp = shp[2][j] * dvol;
        for (int p = 0; p < 3; ++p)
          resid(jj + p) += temp * momentum(p);

        if (tangFlag == 1) {
          temp *= rhoH;
          for (int k = 0; k < NEN; ++k) {
            const double massJK = temp * shp[2][k];
            const int kk = NDF * k;
            for (int p = 0; p < 3; ++p)
              mass(jj + p, kk + p) += massJK;
          }
        }
      }
    }
  }
}

void
IGAShellMITC9::formResidAndTangent(int tang_flag)
{
  stiff.Zero();
  resid.Zero();

  double shp[3][NEN];
  Vector strain(NSTRESS);
  Matrix Bmembrane(3, 2), Bbend(3, 3), Bshear(2, 3);
  Matrix BJ(NSTRESS, NDF), BK(NSTRESS, NDF), BJtranD(NDF, NSTRESS);
  double BdrillJ[NDF], BdrillK[NDF];
  double saveB[NSTRESS][NDF][NEN];

  int gp = 0;
  for (int qy = 0; qy < 3; ++qy) {
    for (int qx = 0; qx < 3; ++qx) {
      double xsj = 0.0;
      shape2dNURBS(gp1d[qx], gp1d[qy], shp, xsj);
      const double dvol = gw1d[qx] * gw1d[qy] * xsj;

      strain.Zero();
      double epsDrill = 0.0;

      for (int j = 0; j < NEN; ++j) {
        computeBmembrane(j, shp, Bmembrane);
        computeBbend(j, shp, Bbend);
        computeBshear(j, shp, Bshear);
        assembleB(Bmembrane, Bbend, Bshear, BJ);
        computeBdrill(j, shp, BdrillJ);

        for (int p = 0; p < NSTRESS; ++p)
          for (int q = 0; q < NDF; ++q)
            saveB[p][q][j] = BJ(p, q);

        const Vector &ul = nodePointers[j]->getTrialDisp();
        strain.addMatrixVector(1.0, BJ, ul, 1.0);
        for (int p = 0; p < NDF; ++p)
          epsDrill += BdrillJ[p] * ul(p);
      }

      materialPointers[gp]->setTrialSectionDeformation(strain);
      const Vector &stress = materialPointers[gp]->getStressResultant();
      const double tauDrill = Ktt * epsDrill;

      const Matrix &dd = materialPointers[gp]->getSectionTangent();
      ++gp;

      Vector stressVol = stress * dvol;
      const double tauDrillVol = tauDrill * dvol;

      for (int j = 0; j < NEN; ++j) {
        for (int p = 0; p < NSTRESS; ++p)
          for (int q = 0; q < NDF; ++q)
            BJ(p, q) = saveB[p][q][j];
        for (int p = 3; p < 6; ++p)
          for (int q = 3; q < 6; ++q)
            BJ(p, q) *= -1.0;
        computeBdrill(j, shp, BdrillJ);

        const int jj = NDF * j;
        for (int p = 0; p < NDF; ++p) {
          double rj = BdrillJ[p] * tauDrillVol;
          for (int r = 0; r < NSTRESS; ++r)
            rj += BJ(r, p) * stressVol(r);
          resid(jj + p) += rj;
        }

        if (tang_flag == 1) {
          BJtranD.addMatrixTransposeProduct(0.0, BJ, dd, dvol);
          for (int p = 0; p < NDF; ++p)
            BdrillJ[p] *= (Ktt * dvol);

          for (int k = 0; k < NEN; ++k) {
            for (int p = 0; p < NSTRESS; ++p)
              for (int q = 0; q < NDF; ++q)
                BK(p, q) = saveB[p][q][k];
            computeBdrill(k, shp, BdrillK);

            const int kk = NDF * k;
            for (int p = 0; p < NDF; ++p) {
              for (int q = 0; q < NDF; ++q) {
                double val = BdrillJ[p] * BdrillK[q];
                for (int r = 0; r < NSTRESS; ++r)
                  val += BJtranD(p, r) * BK(r, q);
                stiff(jj + p, kk + q) += val;
              }
            }
          }
        }
      }
    }
  }
}

void
IGAShellMITC9::computeBasis()
{
  // Corner control points of the 3x3 tensor-product net:
  //   0: (u=0,v=0), 2: (u=1,v=0), 8: (u=1,v=1), 6: (u=0,v=1)
  const Vector &coor0 = nodePointers[0]->getCrds();
  const Vector &coor1 = nodePointers[2]->getCrds();
  const Vector &coor2 = nodePointers[8]->getCrds();
  const Vector &coor3 = nodePointers[6]->getCrds();

  Vector v1(3), v2(3);
  for (int i = 0; i < 3; ++i) {
    v1(i) = 0.5 * (coor2(i) + coor1(i) - coor3(i) - coor0(i));
    v2(i) = 0.5 * (coor3(i) + coor2(i) - coor1(i) - coor0(i));
  }

  v1 /= LovelyNorm(v1);
  double alpha = LovelyInnerProduct(v2, v1);
  v2.addVector(1.0, v1, -alpha);
  v2 /= LovelyNorm(v2);

  Vector v3 = LovelyCrossProduct(v1, v2);

  for (int i = 0; i < 3; ++i) {
    g1[i] = v1(i);
    g2[i] = v2(i);
    g3[i] = v3(i);
  }

  for (int i = 0; i < NEN; ++i) {
    const Vector &coorI = nodePointers[i]->getCrds();
    xl[0][i] = LovelyInnerProduct(coorI, v1);
    xl[1][i] = LovelyInnerProduct(coorI, v2);
  }
}

void
IGAShellMITC9::shape2dNURBS(double xi, double eta, double shp[3][NEN], double &xsj) const
{
  // Map Gauss point (xi, eta) in [-1, 1]^2 to parametric (u, v) in [0, 1]^2
  const double u = 0.5 * (1.0 + xi);
  const double v = 0.5 * (1.0 + eta);

  // Quadratic B-spline (Bernstein) basis functions for knot vector {0,0,0,1,1,1}
  const double Bu[3]  = { (1.0 - u) * (1.0 - u), 2.0 * u * (1.0 - u), u * u };
  const double dBu[3] = { -2.0 * (1.0 - u),      2.0 * (1.0 - 2.0 * u), 2.0 * u };

  const double Bv[3]  = { (1.0 - v) * (1.0 - v), 2.0 * v * (1.0 - v), v * v };
  const double dBv[3] = { -2.0 * (1.0 - v),      2.0 * (1.0 - 2.0 * v), 2.0 * v };

  // Rational NURBS basis R_k = (N_k * w_k) / W
  double N[NEN], dNu[NEN], dNv[NEN];
  double W = 0.0, dWu = 0.0, dWv = 0.0;
  int idx = 0;
  for (int j = 0; j < 3; ++j) {
    for (int i = 0; i < 3; ++i) {
      const double wk = cpWeights[idx];
      N[idx]   = Bu[i] * Bv[j] * wk;
      dNu[idx] = dBu[i] * Bv[j] * wk;
      dNv[idx] = Bu[i] * dBv[j] * wk;
      W   += N[idx];
      dWu += dNu[idx];
      dWv += dNv[idx];
      ++idx;
    }
  }

  double R[NEN], dRu[NEN], dRv[NEN];
  const double invW = 1.0 / W;
  for (int k = 0; k < NEN; ++k) {
    R[k]   = N[k] * invW;
    dRu[k] = (dNu[k] - R[k] * dWu) * invW;
    dRv[k] = (dNv[k] - R[k] * dWv) * invW;
  }

  // Jacobian dx/d(u,v)
  double J00 = 0.0, J01 = 0.0, J10 = 0.0, J11 = 0.0;
  for (int k = 0; k < NEN; ++k) {
    J00 += xl[0][k] * dRu[k]; // dx/du
    J01 += xl[0][k] * dRv[k]; // dx/dv
    J10 += xl[1][k] * dRu[k]; // dy/du
    J11 += xl[1][k] * dRv[k]; // dy/dv
  }

  const double detJ = J00 * J11 - J01 * J10;
  // Area Jacobian for d(xi)*d(eta) -> d(u)*d(v) is 1/4
  xsj = 0.25 * std::fabs(detJ);

  const double invDet = 1.0 / detJ;
  // Inverse Jacobian d(u,v)/d(x,y)
  const double du_dx =  J11 * invDet;
  const double du_dy = -J01 * invDet;
  const double dv_dx = -J10 * invDet;
  const double dv_dy =  J00 * invDet;

  for (int k = 0; k < NEN; ++k) {
    shp[0][k] = dRu[k] * du_dx + dRv[k] * dv_dx; // dR/dx
    shp[1][k] = dRu[k] * du_dy + dRv[k] * dv_dy; // dR/dy
    shp[2][k] = R[k];                             // R
  }
}

void
IGAShellMITC9::computeBdrill(int node, const double shp[3][NEN], double Bdrill[6]) const
{
  const double B1 = -0.5 * shp[1][node];
  const double B2 =  0.5 * shp[0][node];
  const double B6 = -shp[2][node];

  Bdrill[0] = B1 * g1[0] + B2 * g2[0];
  Bdrill[1] = B1 * g1[1] + B2 * g2[1];
  Bdrill[2] = B1 * g1[2] + B2 * g2[2];
  Bdrill[3] = B6 * g3[0];
  Bdrill[4] = B6 * g3[1];
  Bdrill[5] = B6 * g3[2];
}

void
IGAShellMITC9::computeBmembrane(int node, const double shp[3][NEN], Matrix &Bmembrane) const
{
  Bmembrane.Zero();
  Bmembrane(0, 0) = shp[0][node];
  Bmembrane(1, 1) = shp[1][node];
  Bmembrane(2, 0) = shp[1][node];
  Bmembrane(2, 1) = shp[0][node];
}

void
IGAShellMITC9::computeBbend(int node, const double shp[3][NEN], Matrix &Bbend) const
{
  Bbend.Zero();
  Bbend(0, 2) = -shp[0][node];
  Bbend(1, 1) =  shp[1][node];
  Bbend(2, 1) =  shp[0][node];
  Bbend(2, 2) = -shp[1][node];
}

void
IGAShellMITC9::computeBshear(int node, const double shp[3][NEN], Matrix &Bshear) const
{
  Bshear.Zero();
  Bshear(0, 0) =  shp[0][node];
  Bshear(0, 2) =  shp[2][node];
  Bshear(1, 0) =  shp[1][node];
  Bshear(1, 1) = -shp[2][node];
}

void
IGAShellMITC9::assembleB(const Matrix &Bmembrane, const Matrix &Bbend,
                         const Matrix &Bshear, Matrix &B) const
{
  B.Zero();

  // Membrane rows 0..2 (local u1, u2 -> global u)
  for (int p = 0; p < 3; ++p) {
    for (int q = 0; q < 3; ++q) {
      B(p, q) = Bmembrane(p, 0) * g1[q] + Bmembrane(p, 1) * g2[q];
    }
  }

  // Bending rows 3..5 (local theta1, theta2 -> global rot)
  for (int p = 0; p < 3; ++p) {
    for (int q = 0; q < 3; ++q) {
      B(p + 3, q + 3) = Bbend(p, 1) * g1[q] + Bbend(p, 2) * g2[q];
    }
  }

  // Shear rows 6..7 (local w -> global u, local theta1,theta2 -> global rot)
  for (int p = 0; p < 2; ++p) {
    for (int q = 0; q < 3; ++q) {
      B(p + 6, q)     = Bshear(p, 0) * g3[q];
      B(p + 6, q + 3) = Bshear(p, 1) * g1[q] + Bshear(p, 2) * g2[q];
    }
  }
}

Response *
IGAShellMITC9::setResponse(const char **argv, int argc, OPS_Stream &output)
{
  Response *theResponse = nullptr;
  output.tag("ElementOutput");
  output.attr("eleType", "IGAShellMITC9");
  output.attr("eleTag", this->getTag());

  if (strcmp(argv[0], "force") == 0 || strcmp(argv[0], "forces") == 0) {
    theResponse = new ElementResponse(this, 1, Vector(NDOF));
  } else if (strcmp(argv[0], "stiffness") == 0) {
    theResponse = new ElementResponse(this, 2, Matrix(NDOF, NDOF));
  } else if (strcmp(argv[0], "stresses") == 0 || strcmp(argv[0], "stress") == 0) {
    theResponse = new ElementResponse(this, 3, Vector(NSTRESS * NGAUSS));
  } else if (strcmp(argv[0], "strains") == 0 || strcmp(argv[0], "strain") == 0) {
    theResponse = new ElementResponse(this, 4, Vector(NSTRESS * NGAUSS));
  } else if (strcmp(argv[0], "material") == 0 || strcmp(argv[0], "integrPoint") == 0) {
    if (argc >= 3) {
      int pt = atoi(argv[1]);
      if (pt > 0 && pt <= NGAUSS)
        theResponse = materialPointers[pt - 1]->setResponse(&argv[2], argc - 2, output);
    }
  }

  output.endTag();
  return theResponse;
}

int
IGAShellMITC9::getResponse(int responseID, Information &eleInfo)
{
  if (responseID == 1)
    return eleInfo.setVector(this->getResistingForce());
  if (responseID == 2)
    return eleInfo.setMatrix(this->getTangentStiff());
  if (responseID == 3) {
    Vector out(NSTRESS * NGAUSS);
    int cnt = 0;
    for (int i = 0; i < NGAUSS; ++i) {
      const Vector &s = materialPointers[i]->getStressResultant();
      for (int j = 0; j < NSTRESS; ++j)
        out(cnt++) = s(j);
    }
    return eleInfo.setVector(out);
  }
  if (responseID == 4) {
    Vector out(NSTRESS * NGAUSS);
    int cnt = 0;
    for (int i = 0; i < NGAUSS; ++i) {
      const Vector &e = materialPointers[i]->getSectionDeformation();
      for (int j = 0; j < NSTRESS; ++j)
        out(cnt++) = e(j);
    }
    return eleInfo.setVector(out);
  }
  return -1;
}

int
IGAShellMITC9::sendSelf(int commitTag, Channel &theChannel)
{
  int res = 0;
  int dataTag = this->getDbTag();

  static ID idData(28);
  idData(0) = this->getTag();
  for (int i = 0; i < NGAUSS; ++i) {
    idData(1 + i) = materialPointers[i]->getClassTag();
    int matDbTag = materialPointers[i]->getDbTag();
    if (matDbTag == 0) {
      matDbTag = theChannel.getDbTag();
      if (matDbTag != 0)
        materialPointers[i]->setDbTag(matDbTag);
    }
    idData(10 + i) = matDbTag;
  }
  for (int i = 0; i < NEN; ++i)
    idData(19 + i) = connectedExternalNodes(i);

  res += theChannel.sendID(dataTag, commitTag, idData);
  if (res < 0)
    return res;

  static Vector vectData(14);
  vectData(0) = Ktt;
  vectData(1) = alphaM;
  vectData(2) = betaK;
  vectData(3) = betaK0;
  vectData(4) = betaKc;
  for (int i = 0; i < NEN; ++i)
    vectData(5 + i) = cpWeights[i];

  res += theChannel.sendVector(dataTag, commitTag, vectData);
  if (res < 0)
    return res;

  for (int i = 0; i < NGAUSS; ++i) {
    res += materialPointers[i]->sendSelf(commitTag, theChannel);
    if (res < 0)
      return res;
  }
  return res;
}

int
IGAShellMITC9::recvSelf(int commitTag, Channel &theChannel, FEM_ObjectBroker &theBroker)
{
  int res = 0;
  int dataTag = this->getDbTag();

  static ID idData(28);
  res += theChannel.recvID(dataTag, commitTag, idData);
  if (res < 0)
    return res;

  this->setTag(idData(0));
  for (int i = 0; i < NEN; ++i)
    connectedExternalNodes(i) = idData(19 + i);

  static Vector vectData(14);
  res += theChannel.recvVector(dataTag, commitTag, vectData);
  if (res < 0)
    return res;

  Ktt    = vectData(0);
  alphaM = vectData(1);
  betaK  = vectData(2);
  betaK0 = vectData(3);
  betaKc = vectData(4);
  for (int i = 0; i < NEN; ++i)
    cpWeights[i] = vectData(5 + i);

  for (int i = 0; i < NGAUSS; ++i) {
    int matClassTag = idData(1 + i);
    int matDbTag    = idData(10 + i);
    if (materialPointers[i] == nullptr) {
      materialPointers[i] = theBroker.getNewSection(matClassTag);
    } else if (materialPointers[i]->getClassTag() != matClassTag) {
      delete materialPointers[i];
      materialPointers[i] = theBroker.getNewSection(matClassTag);
    }
    if (materialPointers[i] == nullptr)
      return -1;
    materialPointers[i]->setDbTag(matDbTag);
    res += materialPointers[i]->recvSelf(commitTag, theChannel, theBroker);
    if (res < 0)
      return res;
  }
  return res;
}

void
IGAShellMITC9::Print(OPS_Stream &s, int flag)
{
  if (flag == OPS_PRINT_PRINTMODEL_JSON) {
    s << "\t\t{\"name\": " << this->getTag()
      << ", \"type\": \"IGAShellMITC9\", \"nodes\": [" << connectedExternalNodes(0);
    for (int i = 1; i < NEN; ++i)
      s << ", " << connectedExternalNodes(i);
    s << "], \"section\": " << materialPointers[0]->getTag() << "}";
    return;
  }
  if (flag == OPS_PRINT_CURRENTSTATE) {
    s << "IGAShellMITC9 Element: " << this->getTag() << "\n";
    s << "Nodes: " << connectedExternalNodes;
  }
}
