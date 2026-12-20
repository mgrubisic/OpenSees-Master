//===----------------------------------------------------------------------===//
//
// Clean Total Lagrangian Finite-Deformation 3D Hexahedral Element Kernel
// Supports 8-node (2x2x2 Gauss) and 20-node serendipity (3x3x3 Gauss) bricks
// using any standard OpenSees 3D NDMaterial (Green-Lagrange E -> 2nd PK S).
//
// Kinematics:
//   F_{iJ} = delta_{iJ} + sum_a u_{ai} dN_a/dX_J
//   E_{IJ} = 0.5 * (F_{kI} F_{kJ} - delta_{IJ})
//   Voigt order: [E11, E22, E33, 2*E12, 2*E23, 2*E13]
//   Tangent: K_T = int (B_L^T C B_L + (grad_X N^T S grad_X N) I_3) dV_0
//
//===----------------------------------------------------------------------===//
#pragma once

#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>

#include <ID.h>
#include <Vector.h>
#include <Matrix.h>
#include <Element.h>
#include <Node.h>
#include <Domain.h>
#include <NDMaterial.h>
#include <ElementalLoad.h>
#include <ElementResponse.h>
#include <Parameter.h>
#include <Channel.h>
#include <FEM_ObjectBroker.h>

namespace OpenSeesTLHex {

// Compute shape functions N[a] and natural derivatives dN_dxi[3][a]
// for either 8-node trilinear hex or 20-node serendipity hex (standard OpenSees ordering).
template <int NEN>
inline void hexNaturalShape(double r, double s, double t,
                            double N[NEN], double dN[3][NEN]);

template <>
inline void hexNaturalShape<8>(double r, double s, double t,
                               double N[8], double dN[3][8])
{
  static constexpr double cr[8] = {-1, 1, 1, -1, -1, 1, 1, -1};
  static constexpr double cs[8] = {-1, -1, 1, 1, -1, -1, 1, 1};
  static constexpr double ct[8] = {-1, -1, -1, -1, 1, 1, 1, 1};

  for (int a = 0; a < 8; ++a) {
    const double rp = 1.0 + cr[a] * r;
    const double sp = 1.0 + cs[a] * s;
    const double tp = 1.0 + ct[a] * t;
    N[a]     = 0.125 * rp * sp * tp;
    dN[0][a] = 0.125 * cr[a] * sp * tp;
    dN[1][a] = 0.125 * cs[a] * rp * tp;
    dN[2][a] = 0.125 * ct[a] * rp * sp;
  }
}

template <>
inline void hexNaturalShape<20>(double r, double s, double t,
                                double N[20], double dN[3][20])
{
  // Corner nodes 0..7
  static constexpr double cr[8] = {-1, 1, 1, -1, -1, 1, 1, -1};
  static constexpr double cs[8] = {-1, -1, 1, 1, -1, -1, 1, 1};
  static constexpr double ct[8] = {-1, -1, -1, -1, 1, 1, 1, 1};

  for (int a = 0; a < 8; ++a) {
    const double ra = cr[a], sa = cs[a], ta = ct[a];
    const double rp = 1.0 + ra * r;
    const double sp = 1.0 + sa * s;
    const double tp = 1.0 + ta * t;
    const double q  = ra * r + sa * s + ta * t - 2.0;

    N[a]     = 0.125 * rp * sp * tp * q;
    dN[0][a] = 0.125 * ra * sp * tp * (q + rp);
    dN[1][a] = 0.125 * sa * rp * tp * (q + sp);
    dN[2][a] = 0.125 * ta * rp * sp * (q + tp);
  }

  // Mid-edge nodes 8..19 (OpenSees 20NodeBrick ordering):
  //  8: (0,-1,-1),  9: (1,0,-1), 10: (0,1,-1), 11: (-1,0,-1)
  // 12: (0,-1, 1), 13: (1,0, 1), 14: (0,1, 1), 15: (-1,0, 1)
  // 16: (-1,-1,0), 17: (1,-1,0), 18: (1,1, 0), 19: (-1,1, 0)
  struct EdgeNode { int idx; int zeroAxis; double c0, c1, c2; };
  static constexpr EdgeNode edges[12] = {
    { 8, 0,  0, -1, -1}, { 9, 1,  1,  0, -1}, {10, 0,  0,  1, -1}, {11, 1, -1,  0, -1},
    {12, 0,  0, -1,  1}, {13, 1,  1,  0,  1}, {14, 0,  0,  1,  1}, {15, 1, -1,  0,  1},
    {16, 2, -1, -1,  0}, {17, 2,  1, -1,  0}, {18, 2,  1,  1,  0}, {19, 2, -1,  1,  0}
  };

  for (const auto &e : edges) {
    const int a = e.idx;
    if (e.zeroAxis == 0) {
      const double sp = 1.0 + e.c1 * s;
      const double tp = 1.0 + e.c2 * t;
      N[a]     = 0.25 * (1.0 - r * r) * sp * tp;
      dN[0][a] = -0.5 * r * sp * tp;
      dN[1][a] = 0.25 * e.c1 * (1.0 - r * r) * tp;
      dN[2][a] = 0.25 * e.c2 * (1.0 - r * r) * sp;
    } else if (e.zeroAxis == 1) {
      const double rp = 1.0 + e.c0 * r;
      const double tp = 1.0 + e.c2 * t;
      N[a]     = 0.25 * rp * (1.0 - s * s) * tp;
      dN[0][a] = 0.25 * e.c0 * (1.0 - s * s) * tp;
      dN[1][a] = -0.5 * s * rp * tp;
      dN[2][a] = 0.25 * e.c2 * rp * (1.0 - s * s);
    } else {
      const double rp = 1.0 + e.c0 * r;
      const double sp = 1.0 + e.c1 * s;
      N[a]     = 0.25 * rp * sp * (1.0 - t * t);
      dN[0][a] = 0.25 * e.c0 * sp * (1.0 - t * t);
      dN[1][a] = 0.25 * e.c1 * rp * (1.0 - t * t);
      dN[2][a] = -0.5 * t * rp * sp;
    }
  }
}

template <int NG>
struct Gauss1D;

template <>
struct Gauss1D<2> {
  static constexpr double pts[2] = {-0.57735026918962576451, 0.57735026918962576451};
  static constexpr double wts[2] = {1.0, 1.0};
};

template <>
struct Gauss1D<3> {
  static constexpr double pts[3] = {-0.77459666924148337704, 0.0, 0.77459666924148337704};
  static constexpr double wts[3] = {5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0};
};

// Compute physical reference derivatives dNdX[3][NEN] and Jacobian determinant detJ
template <int NEN>
inline double computeHexJacobian(const double X[3][NEN],
                                 const double dN_dxi[3][NEN],
                                 double dNdX[3][NEN])
{
  double J[3][3] = {{0.0}};
  for (int i = 0; i < 3; ++i)
    for (int k = 0; k < 3; ++k)
      for (int a = 0; a < NEN; ++a)
        J[i][k] += X[i][a] * dN_dxi[k][a];

  double adj[3][3];
  adj[0][0] =  (J[1][1] * J[2][2] - J[1][2] * J[2][1]);
  adj[0][1] = -(J[0][1] * J[2][2] - J[0][2] * J[2][1]);
  adj[0][2] =  (J[0][1] * J[1][2] - J[0][2] * J[1][1]);

  adj[1][0] = -(J[1][0] * J[2][2] - J[1][2] * J[2][0]);
  adj[1][1] =  (J[0][0] * J[2][2] - J[0][2] * J[2][0]);
  adj[1][2] = -(J[0][0] * J[1][2] - J[0][2] * J[1][0]);

  adj[2][0] =  (J[1][0] * J[2][1] - J[1][1] * J[2][0]);
  adj[2][1] = -(J[0][0] * J[2][1] - J[0][1] * J[2][0]);
  adj[2][2] =  (J[0][0] * J[1][1] - J[0][1] * J[1][0]);

  const double detJ = J[0][0] * adj[0][0] + J[0][1] * adj[1][0] + J[0][2] * adj[2][0];
  if (detJ <= 0.0)
    return detJ;

  const double invDet = 1.0 / detJ;
  double Jinv[3][3];
  for (int r = 0; r < 3; ++r)
    for (int c = 0; c < 3; ++c)
      Jinv[r][c] = adj[r][c] * invDet;

  // dN_a / dX_I = sum_k (dN_a / dxi_k) * (dxi_k / dX_I) = sum_k dN_dxi[k][a] * Jinv[k][I]
  for (int a = 0; a < NEN; ++a) {
    for (int I = 0; I < 3; ++I) {
      dNdX[I][a] = dN_dxi[0][a] * Jinv[0][I]
                 + dN_dxi[1][a] * Jinv[1][I]
                 + dN_dxi[2][a] * Jinv[2][I];
    }
  }
  return detJ;
}

template <int NEN, int NG, int ELE_TAG>
class TotalLagrangianHex : public Element {
  public:
    static constexpr int NDF  = 3;
    static constexpr int NDOF = NEN * NDF;
    static constexpr int NIP  = NG * NG * NG;
    static constexpr int NST  = 6;

    TotalLagrangianHex()
      : Element(0, ELE_TAG),
        conn(NEN),
        stiff(NDOF, NDOF),
        mass(NDOF, NDOF),
        resid(NDOF),
        residInc(NDOF),
        applyLoad(0),
        load(nullptr),
        Ki(nullptr)
    {
      for (int i = 0; i < NEN; ++i)
        theNodes[i] = nullptr;
      for (int i = 0; i < NIP; ++i)
        materialPointers[i] = nullptr;
      b[0] = b[1] = b[2] = 0.0;
      appliedB[0] = appliedB[1] = appliedB[2] = 0.0;
      precomputeNaturalShapes();
    }

    TotalLagrangianHex(int tag,
                       const std::array<int, NEN> &nodes,
                       NDMaterial &theMaterial,
                       double b1 = 0.0, double b2 = 0.0, double b3 = 0.0)
      : Element(tag, ELE_TAG),
        conn(NEN),
        stiff(NDOF, NDOF),
        mass(NDOF, NDOF),
        resid(NDOF),
        residInc(NDOF),
        applyLoad(0),
        load(nullptr),
        Ki(nullptr)
    {
      for (int i = 0; i < NEN; ++i) {
        conn(i) = nodes[i];
        theNodes[i] = nullptr;
      }
      for (int i = 0; i < NIP; ++i) {
        materialPointers[i] = theMaterial.getCopy("ThreeDimensional");
        if (materialPointers[i] == nullptr) {
          opserr << "TotalLagrangianHex - failed to get ThreeDimensional copy of NDMaterial\n";
        }
      }
      b[0] = b1;
      b[1] = b2;
      b[2] = b3;
      appliedB[0] = appliedB[1] = appliedB[2] = 0.0;
      precomputeNaturalShapes();
    }

    ~TotalLagrangianHex() override
    {
      for (int i = 0; i < NIP; ++i) {
        delete materialPointers[i];
        materialPointers[i] = nullptr;
      }
      delete load;
      delete Ki;
    }

    int getNumExternalNodes() const override { return NEN; }
    const ID &getExternalNodes() override { return conn; }
    Node **getNodePtrs() override { return theNodes.data(); }
    int getNumDOF() override { return NDOF; }

    void setDomain(Domain *theDomain) override
    {
      if (theDomain == nullptr) {
        for (int i = 0; i < NEN; ++i)
          theNodes[i] = nullptr;
        this->DomainComponent::setDomain(theDomain);
        return;
      }

      for (int i = 0; i < NEN; ++i) {
        theNodes[i] = theDomain->getNode(conn(i));
        if (theNodes[i] == nullptr) {
          opserr << "WARNING TotalLagrangianHex::setDomain - node " << conn(i) << " not found\n";
          return;
        }
        const Vector &crds = theNodes[i]->getCrds();
        X0[0][i] = crds(0);
        X0[1][i] = crds(1);
        X0[2][i] = crds(2);
      }

      // Precompute reference shape derivatives and dV0 at all Gauss points
      for (int ip = 0; ip < NIP; ++ip) {
        const double detJ = computeHexJacobian<NEN>(X0, dN_dxi[ip], dNdX[ip]);
        if (detJ <= 0.0) {
          opserr << "WARNING TotalLagrangianHex (" << this->getTag()
                 << ") non-positive Jacobian detJ=" << detJ << " at GP " << ip << "\n";
        }
        dV0[ip] = gpWeight[ip] * detJ;
      }

      this->DomainComponent::setDomain(theDomain);
      update();
    }

    int commitState() override
    {
      int res = this->Element::commitState();
      for (int i = 0; i < NIP; ++i)
        res += materialPointers[i]->commitState();
      return res;
    }

    int revertToLastCommit() override
    {
      int res = 0;
      for (int i = 0; i < NIP; ++i)
        res += materialPointers[i]->revertToLastCommit();
      return res;
    }

    int revertToStart() override
    {
      int res = 0;
      for (int i = 0; i < NIP; ++i)
        res += materialPointers[i]->revertToStart();
      return res;
    }

    int update() override
    {
      stiff.Zero();
      resid.Zero();

      // Gather nodal trial displacements
      double u[3][NEN];
      for (int a = 0; a < NEN; ++a) {
        const Vector &ua = theNodes[a]->getTrialDisp();
        u[0][a] = ua(0);
        u[1][a] = ua(1);
        u[2][a] = ua(2);
      }

      const double bx = (applyLoad == 0) ? b[0] : appliedB[0];
      const double by = (applyLoad == 0) ? b[1] : appliedB[1];
      const double bz = (applyLoad == 0) ? b[2] : appliedB[2];

      double E_arr[6];
      Vector E_vec(E_arr, 6);

      for (int ip = 0; ip < NIP; ++ip) {
        const double dv = dV0[ip];

        // 1. Deformation gradient F_{iJ} = delta_{iJ} + sum_a u_{ai} dN_a/dX_J
        double F[3][3] = {
          {1.0, 0.0, 0.0},
          {0.0, 1.0, 0.0},
          {0.0, 0.0, 1.0}
        };
        for (int a = 0; a < NEN; ++a) {
          const double d0 = dNdX[ip][0][a];
          const double d1 = dNdX[ip][1][a];
          const double d2 = dNdX[ip][2][a];
          for (int i = 0; i < 3; ++i) {
            F[i][0] += u[i][a] * d0;
            F[i][1] += u[i][a] * d1;
            F[i][2] += u[i][a] * d2;
          }
        }

        // 2. Right Cauchy-Green C = F^T F and Green-Lagrange E = 0.5*(C - I)
        double C[3][3];
        for (int I = 0; I < 3; ++I) {
          for (int J = 0; J < 3; ++J) {
            C[I][J] = F[0][I] * F[0][J] + F[1][I] * F[1][J] + F[2][I] * F[2][J];
          }
        }

        E_arr[0] = 0.5 * (C[0][0] - 1.0); // E11
        E_arr[1] = 0.5 * (C[1][1] - 1.0); // E22
        E_arr[2] = 0.5 * (C[2][2] - 1.0); // E33
        E_arr[3] = C[0][1];               // 2*E12
        E_arr[4] = C[1][2];               // 2*E23
        E_arr[5] = C[0][2];               // 2*E13

        // 3. Evaluate constitutive law: S (2nd PK) and D = dS/dE
        if (materialPointers[ip]->setTrialStrain(E_vec) < 0)
          return -1;

        const Vector &S = materialPointers[ip]->getStress();
        const Matrix &D = materialPointers[ip]->getTangent();

        const double Smat[3][3] = {
          {S(0), S(3), S(5)},
          {S(3), S(1), S(4)},
          {S(5), S(4), S(2)}
        };

        // 4. Build nonlinear strain-displacement B_L[a][6][3]
        double BL[NEN][6][3];
        for (int a = 0; a < NEN; ++a) {
          const double d0 = dNdX[ip][0][a];
          const double d1 = dNdX[ip][1][a];
          const double d2 = dNdX[ip][2][a];
          for (int i = 0; i < 3; ++i) {
            BL[a][0][i] = F[i][0] * d0;
            BL[a][1][i] = F[i][1] * d1;
            BL[a][2][i] = F[i][2] * d2;
            BL[a][3][i] = F[i][0] * d1 + F[i][1] * d0;
            BL[a][4][i] = F[i][1] * d2 + F[i][2] * d1;
            BL[a][5][i] = F[i][0] * d2 + F[i][2] * d0;
          }
        }

        // Precompute BTD[a][3][6] = BL[a]^T * D * dv
        double BTD[NEN][3][6];
        for (int a = 0; a < NEN; ++a) {
          for (int i = 0; i < 3; ++i) {
            for (int c = 0; c < 6; ++c) {
              double sum = 0.0;
              for (int r = 0; r < 6; ++r)
                sum += BL[a][r][i] * D(r, c);
              BTD[a][i][c] = sum * dv;
            }
          }
        }

        // 5. Assemble internal force, body force, K_M and K_G
        for (int a = 0; a < NEN; ++a) {
          const int ia = 3 * a;
          const double Na = N_gp[ip][a];

          // f_int = BL[a]^T * S * dv - N_a * b * dv
          for (int i = 0; i < 3; ++i) {
            double fi = 0.0;
            for (int r = 0; r < 6; ++r)
              fi += BL[a][r][i] * S(r);
            resid(ia + i) += fi * dv;
          }
          resid(ia + 0) -= Na * bx * dv;
          resid(ia + 1) -= Na * by * dv;
          resid(ia + 2) -= Na * bz * dv;

          // S * grad_X N_a
          const double Sg0 = Smat[0][0] * dNdX[ip][0][a] + Smat[0][1] * dNdX[ip][1][a] + Smat[0][2] * dNdX[ip][2][a];
          const double Sg1 = Smat[1][0] * dNdX[ip][0][a] + Smat[1][1] * dNdX[ip][1][a] + Smat[1][2] * dNdX[ip][2][a];
          const double Sg2 = Smat[2][0] * dNdX[ip][0][a] + Smat[2][1] * dNdX[ip][1][a] + Smat[2][2] * dNdX[ip][2][a];

          for (int b_idx = 0; b_idx < NEN; ++b_idx) {
            const int ib = 3 * b_idx;

            // Geometric stiffness scalar kG = (grad_X N_a)^T S (grad_X N_b) * dv
            const double kG = (Sg0 * dNdX[ip][0][b_idx]
                             + Sg1 * dNdX[ip][1][b_idx]
                             + Sg2 * dNdX[ip][2][b_idx]) * dv;

            // Material stiffness K_M(i,j) = sum_c BTD[a][i][c] * BL[b][c][j]
            for (int i = 0; i < 3; ++i) {
              for (int j = 0; j < 3; ++j) {
                double km = 0.0;
                for (int c = 0; c < 6; ++c)
                  km += BTD[a][i][c] * BL[b_idx][c][j];
                stiff(ia + i, ib + j) += km + ((i == j) ? kG : 0.0);
              }
            }
          }
        }
      }

      return 0;
    }

    const Matrix &getTangentStiff() override { return stiff; }

    const Matrix &getInitialStiff() override
    {
      if (Ki != nullptr)
        return *Ki;

      Ki = new Matrix(NDOF, NDOF);
      Ki->Zero();

      for (int ip = 0; ip < NIP; ++ip) {
        const double dv = dV0[ip];
        const Matrix &D = materialPointers[ip]->getInitialTangent();

        double B0[NEN][6][3];
        for (int a = 0; a < NEN; ++a) {
          const double d0 = dNdX[ip][0][a];
          const double d1 = dNdX[ip][1][a];
          const double d2 = dNdX[ip][2][a];
          for (int r = 0; r < 6; ++r)
            for (int i = 0; i < 3; ++i)
              B0[a][r][i] = 0.0;
          B0[a][0][0] = d0;
          B0[a][1][1] = d1;
          B0[a][2][2] = d2;
          B0[a][3][0] = d1; B0[a][3][1] = d0;
          B0[a][4][1] = d2; B0[a][4][2] = d1;
          B0[a][5][0] = d2; B0[a][5][2] = d0;
        }

        double BTD[NEN][3][6];
        for (int a = 0; a < NEN; ++a)
          for (int i = 0; i < 3; ++i)
            for (int c = 0; c < 6; ++c) {
              double sum = 0.0;
              for (int r = 0; r < 6; ++r)
                sum += B0[a][r][i] * D(r, c);
              BTD[a][i][c] = sum * dv;
            }

        for (int a = 0; a < NEN; ++a) {
          const int ia = 3 * a;
          for (int b_idx = 0; b_idx < NEN; ++b_idx) {
            const int ib = 3 * b_idx;
            for (int i = 0; i < 3; ++i) {
              for (int j = 0; j < 3; ++j) {
                double val = 0.0;
                for (int c = 0; c < 6; ++c)
                  val += BTD[a][i][c] * B0[b_idx][c][j];
                (*Ki)(ia + i, ib + j) += val;
              }
            }
          }
        }
      }
      return *Ki;
    }

    const Matrix &getMass() override
    {
      mass.Zero();
      for (int ip = 0; ip < NIP; ++ip) {
        const double rho = materialPointers[ip]->getRho();
        if (rho == 0.0)
          continue;
        const double rdv = rho * dV0[ip];
        for (int a = 0; a < NEN; ++a) {
          const double Na = N_gp[ip][a] * rdv;
          const int ia = 3 * a;
          for (int b_idx = 0; b_idx < NEN; ++b_idx) {
            const double m_ab = Na * N_gp[ip][b_idx];
            const int ib = 3 * b_idx;
            mass(ia + 0, ib + 0) += m_ab;
            mass(ia + 1, ib + 1) += m_ab;
            mass(ia + 2, ib + 2) += m_ab;
          }
        }
      }
      return mass;
    }

    void zeroLoad() override
    {
      if (load != nullptr)
        load->Zero();
      applyLoad = 0;
      appliedB[0] = appliedB[1] = appliedB[2] = 0.0;
    }

    int addLoad(ElementalLoad *theLoad, double loadFactor) override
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
      }
      return -1;
    }

    int addInertiaLoadToUnbalance(const Vector &accel) override
    {
      Vector r(NDOF);
      bool allZero = true;
      for (int a = 0; a < NEN; ++a) {
        const Vector &Ra = theNodes[a]->getRV(accel);
        for (int j = 0; j < 3; ++j) {
          r(3 * a + j) = Ra(j);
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

    const Vector &getResistingForce() override
    {
      if (load == nullptr)
        return resid;
      residInc = resid;
      residInc -= *load;
      return residInc;
    }

    const Vector &getResistingForceIncInertia() override
    {
      residInc = resid;
      const Matrix &M = this->getMass();
      Vector acc(NDOF);
      for (int a = 0; a < NEN; ++a) {
        const Vector &aa = theNodes[a]->getTrialAccel();
        acc(3 * a + 0) = aa(0);
        acc(3 * a + 1) = aa(1);
        acc(3 * a + 2) = aa(2);
      }
      residInc.addMatrixVector(1.0, M, acc, 1.0);

      if (alphaM != 0.0 || betaK != 0.0 || betaK0 != 0.0 || betaKc != 0.0)
        residInc += this->getRayleighDampingForces();

      if (load != nullptr)
        residInc -= *load;
      return residInc;
    }

    Response *setResponse(const char **argv, int argc, OPS_Stream &output) override
    {
      Response *theResponse = nullptr;
      output.tag("ElementOutput");
      output.attr("eleType", this->getClassType());
      output.attr("eleTag", this->getTag());

      if (strcmp(argv[0], "force") == 0 || strcmp(argv[0], "forces") == 0) {
        theResponse = new ElementResponse(this, 1, Vector(NDOF));
      } else if (strcmp(argv[0], "stiffness") == 0) {
        theResponse = new ElementResponse(this, 2, Matrix(NDOF, NDOF));
      } else if (strcmp(argv[0], "stress") == 0 || strcmp(argv[0], "stresses") == 0) {
        theResponse = new ElementResponse(this, 3, Vector(NST * NIP));
      } else if (strcmp(argv[0], "strain") == 0 || strcmp(argv[0], "strains") == 0) {
        theResponse = new ElementResponse(this, 4, Vector(NST * NIP));
      } else if (strcmp(argv[0], "material") == 0 || strcmp(argv[0], "integrPoint") == 0) {
        if (argc >= 3) {
          int pt = atoi(argv[1]);
          if (pt > 0 && pt <= NIP)
            theResponse = materialPointers[pt - 1]->setResponse(&argv[2], argc - 2, output);
        }
      }

      output.endTag();
      return theResponse;
    }

    int getResponse(int responseID, Information &eleInfo) override
    {
      if (responseID == 1)
        return eleInfo.setVector(this->getResistingForce());
      if (responseID == 2)
        return eleInfo.setMatrix(this->getTangentStiff());
      if (responseID == 3) {
        Vector out(NST * NIP);
        int cnt = 0;
        for (int ip = 0; ip < NIP; ++ip) {
          const Vector &s = materialPointers[ip]->getStress();
          for (int j = 0; j < NST; ++j)
            out(cnt++) = s(j);
        }
        return eleInfo.setVector(out);
      }
      if (responseID == 4) {
        Vector out(NST * NIP);
        int cnt = 0;
        for (int ip = 0; ip < NIP; ++ip) {
          const Vector &e = materialPointers[ip]->getStrain();
          for (int j = 0; j < NST; ++j)
            out(cnt++) = e(j);
        }
        return eleInfo.setVector(out);
      }
      return -1;
    }

    int setParameter(const char **argv, int argc, Parameter &param) override
    {
      if (argc < 1)
        return -1;
      int res = -1;
      if (strstr(argv[0], "material") != nullptr && strcmp(argv[0], "materialState") != 0) {
        if (argc < 3)
          return -1;
        int pt = atoi(argv[1]);
        if (pt > 0 && pt <= NIP)
          return materialPointers[pt - 1]->setParameter(&argv[2], argc - 2, param);
        return -1;
      }
      for (int ip = 0; ip < NIP; ++ip) {
        int r = materialPointers[ip]->setParameter(argv, argc, param);
        if (r != -1)
          res = r;
      }
      return res;
    }

    int updateParameter(int parameterID, Information &info) override
    {
      if (parameterID == -1)
        return -1;
      int res = -1;
      for (int ip = 0; ip < NIP; ++ip) {
        int r = materialPointers[ip]->updateParameter(parameterID, info);
        if (r != -1)
          res = r;
      }
      return res;
    }

    int sendSelf(int commitTag, Channel &theChannel) override
    {
      int res = 0;
      int dataTag = this->getDbTag();

      Vector data(8);
      data(0) = this->getTag();
      data(1) = b[0];
      data(2) = b[1];
      data(3) = b[2];
      data(4) = alphaM;
      data(5) = betaK;
      data(6) = betaK0;
      data(7) = betaKc;
      res += theChannel.sendVector(dataTag, commitTag, data);
      if (res < 0)
        return res;

      ID idData(2 * NIP + NEN);
      for (int i = 0; i < NIP; ++i) {
        idData(i) = materialPointers[i]->getClassTag();
        int matDbTag = materialPointers[i]->getDbTag();
        if (matDbTag == 0) {
          matDbTag = theChannel.getDbTag();
          if (matDbTag != 0)
            materialPointers[i]->setDbTag(matDbTag);
        }
        idData(i + NIP) = matDbTag;
      }
      for (int i = 0; i < NEN; ++i)
        idData(2 * NIP + i) = conn(i);

      res += theChannel.sendID(dataTag, commitTag, idData);
      if (res < 0)
        return res;

      for (int i = 0; i < NIP; ++i) {
        res += materialPointers[i]->sendSelf(commitTag, theChannel);
        if (res < 0)
          return res;
      }
      return res;
    }

    int recvSelf(int commitTag, Channel &theChannel, FEM_ObjectBroker &theBroker) override
    {
      int res = 0;
      int dataTag = this->getDbTag();

      Vector data(8);
      res += theChannel.recvVector(dataTag, commitTag, data);
      if (res < 0)
        return res;

      this->setTag((int)data(0));
      b[0] = data(1);
      b[1] = data(2);
      b[2] = data(3);
      alphaM = data(4);
      betaK  = data(5);
      betaK0 = data(6);
      betaKc = data(7);

      ID idData(2 * NIP + NEN);
      res += theChannel.recvID(dataTag, commitTag, idData);
      if (res < 0)
        return res;

      for (int i = 0; i < NEN; ++i)
        conn(i) = idData(2 * NIP + i);

      for (int i = 0; i < NIP; ++i) {
        int matClassTag = idData(i);
        int matDbTag = idData(i + NIP);
        if (materialPointers[i] == nullptr) {
          materialPointers[i] = theBroker.getNewNDMaterial(matClassTag);
        } else if (materialPointers[i]->getClassTag() != matClassTag) {
          delete materialPointers[i];
          materialPointers[i] = theBroker.getNewNDMaterial(matClassTag);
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

    void Print(OPS_Stream &s, int flag) override
    {
      if (flag == OPS_PRINT_PRINTMODEL_JSON) {
        s << "\t\t{";
        s << "\"name\": " << this->getTag() << ", ";
        s << "\"type\": \"" << this->getClassType() << "\", ";
        s << "\"nodes\": [" << conn(0);
        for (int i = 1; i < NEN; ++i)
          s << ", " << conn(i);
        s << "], ";
        s << "\"bodyForces\": [" << b[0] << ", " << b[1] << ", " << b[2] << "], ";
        s << "\"material\": [" << materialPointers[0]->getTag() << "]}";
        return;
      }

      if (flag == OPS_PRINT_CURRENTSTATE) {
        s << this->getClassType() << " Element: " << this->getTag() << "\n";
        s << "Nodes: " << conn;
        s << "Body Forces: " << b[0] << " " << b[1] << " " << b[2] << "\n";
        if (materialPointers[0] != nullptr)
          materialPointers[0]->Print(s, flag);
      }
    }

  private:
    void precomputeNaturalShapes()
    {
      int ip = 0;
      for (int i = 0; i < NG; ++i) {
        for (int j = 0; j < NG; ++j) {
          for (int k = 0; k < NG; ++k) {
            const double r = Gauss1D<NG>::pts[i];
            const double s = Gauss1D<NG>::pts[j];
            const double t = Gauss1D<NG>::pts[k];
            gpWeight[ip] = Gauss1D<NG>::wts[i] * Gauss1D<NG>::wts[j] * Gauss1D<NG>::wts[k];
            hexNaturalShape<NEN>(r, s, t, N_gp[ip], dN_dxi[ip]);
            ++ip;
          }
        }
      }
    }

    ID conn;
    std::array<Node *, NEN> theNodes;
    NDMaterial *materialPointers[NIP];

    double X0[3][NEN];
    double N_gp[NIP][NEN];
    double dN_dxi[NIP][3][NEN];
    double dNdX[NIP][3][NEN];
    double gpWeight[NIP];
    double dV0[NIP];

    Matrix stiff;
    Matrix mass;
    Vector resid;
    Vector residInc;

    double b[3];
    double appliedB[3];
    int applyLoad;

    Vector *load;
    Matrix *Ki;
};

} // namespace OpenSeesTLHex
