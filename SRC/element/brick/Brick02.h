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
#pragma once

#include <array>
#include <ID.h>
#include <Vector.h>
#include <Matrix.h>
#include <MatrixND.h>
#include <VectorND.h>
#include <Element.h>
#include <Node.h>
#include <NDMaterial.h>

class Brick02 : public Element {

  public:
    Brick02();
    Brick02(int tag,
            const std::array<int, 8> &node_tags,
            NDMaterial &theMaterial,
            double b1 = 0.0, double b2 = 0.0, double b3 = 0.0);

    virtual ~Brick02();

    const char *getClassType() const override { return "Brick02"; }

    void setDomain(Domain *) override;
    int getNumExternalNodes() const override;
    const ID &getExternalNodes() override;
    Node **getNodePtrs() override;
    int getNumDOF() override;

    int commitState() override;
    int revertToLastCommit() override;
    int revertToStart() override;
    int update() override;

    const Matrix &getTangentStiff() override;
    const Matrix &getInitialStiff() override;
    const Matrix &getMass() override;

    void zeroLoad() override;
    int addLoad(ElementalLoad *, double loadFactor) override;
    int addInertiaLoadToUnbalance(const Vector &accel) override;

    const Vector &getResistingForce() override;
    const Vector &getResistingForceIncInertia() override;

    Response *setResponse(const char **argv, int argc, OPS_Stream &) override;
    int getResponse(int responseID, Information &) override;

    int setParameter(const char **argv, int argc, Parameter &) override;
    int updateParameter(int parameterID, Information &) override;

    int sendSelf(int commitTag, Channel &theChannel) override;
    int recvSelf(int commitTag, Channel &theChannel, FEM_ObjectBroker &theBroker) override;

    void Print(OPS_Stream &s, int flag) override;

  private:
    void formInertiaTerms(int tangFlag, Vector &resid);
    void computeBasis();

    const OpenSees::MatrixND<6, 3> &
    computeB(int node,
             const double shp[4][8],
             OpenSees::MatrixND<6, 3> &B) const noexcept;

    constexpr static unsigned int
        NEN  = 8,
        NDM  = 3,
        NDF  = 3,
        NIP  = 8,
        NST  = 6,
        NDOF = NEN * NDF;

    ID conn;
    std::array<Node *, NEN> theNodes;

    NDMaterial *materialPointers[NIP];

    double b[3];
    double appliedB[3];
    int applyLoad;

    Vector *load;
    Matrix *Ki;

    OpenSees::MatrixND<NDOF, NDOF> stiff;
    OpenSees::VectorND<NDOF> resid;
    OpenSees::VectorND<NDOF> response;
    OpenSees::VectorND<NDOF> inertia;

    Matrix K_wrap;
    Vector p_wrap;
    Vector response_wrap;
    Vector inertia_wrap;

    static Matrix mass;

    static constexpr double root3 = 1.7320508075688772935;
    static constexpr double sg[2] = { -1.0 / root3, 1.0 / root3 };
    static constexpr double wg[NIP] = { 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0 };

    double xl[NDM][NEN];
};
