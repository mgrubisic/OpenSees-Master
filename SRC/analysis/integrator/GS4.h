//===----------------------------------------------------------------------===//
//
//                                   xara
//                              https://xara.so
//
//===----------------------------------------------------------------------===//
//
// Copyright (c) 2025, Claudio M. Perez
// All rights reserved.  No warranty, explicit or implicit, is provided.
//
//===----------------------------------------------------------------------===//
//
// Description: This file contains the class definition for GS4.
// GS4 is an algorithmic class for performing transient dynamic analysis using
// the generalized single-step single-solve (GS4 / Generalized Newmark) family,
// unifying Newmark, HHT-alpha, Generalized-alpha, and WBZ-alpha with
// selectable primary unknown (D/V/A) and predictor initialization (D/V/A),
// plus DDM sensitivity and sendSelf/recvSelf support.
//
// Written : cmp (10/2024), ported from OpenSees/xara into OpenSees-Master.
//
#ifndef GS4_h
#define GS4_h

#include <TransientIntegrator.h>
#include <Vector.h>
#include <array>

class DOF_Group;
class FE_Element;

class GS4 : public TransientIntegrator
{
public:
    GS4();
    GS4(double gamma, double beta,
        double alphaF = 1.0, double alphaM = 1.0,
        int uflag = 1,          // primary unknown: 1=D, 2=V, 3=A
        int iflag = 1,          // predictor init:  1=Dd=0, 2=Dv=0, 3=Da=0
        bool aflag = false);    // sensitivity assembly flag

    ~GS4() override;

    // Integrator methods
    int formEleTangent(FE_Element *theEle) override;
    int formNodTangent(DOF_Group *theDof) override;
    int formEleResidual(FE_Element *theEle) override;
    int formNodUnbalance(DOF_Group *theDof) override;

    // TransientIntegrator / IncrementalIntegrator methods
    int newStep(double deltaT) override;
    int domainChanged(void) override;
    int revertToLastStep(void) override;
    int revertToStart(void) override;
    int update(const Vector &deltaU) override;
    int commit(void) override;

    double getCFactor(void) override;
    const Vector &getVel(void) override;

    // DDM Sensitivity methods
    int formSensitivityRHS(int gradNum) override;
    int formIndependentSensitivityRHS(void) override;
    int saveSensitivity(const Vector &v, int gradNum, int numGrads) override;
    int commitSensitivity(int gradNum, int numGrads) override;
    int computeSensitivities(void) override;

    // MovableObject methods
    int sendSelf(int commitTag, Channel &theChannel) override;
    int recvSelf(int commitTag, Channel &theChannel,
                 FEM_ObjectBroker &theBroker) override;

    void Print(OPS_Stream &s, int flag = 0) override;

private:
    enum Unknown {
        Displacement = 1,
        Velocity     = 2,
        Acceleration = 3
    };

    struct GammaScheme {
        double g[3];
        double G[3][3];
    } G1, G2;

    static int setConstants(int flag,
                            double dt, double beta, double gamma,
                            const std::array<double, 3> &alpha,
                            GammaScheme &scheme);

    double gamma;
    double beta;
    double alphaF;
    double alphaM;
    std::array<double, 3> alpha;

    int unknown;
    int unknown_initialize;

    int step;
    double dt;
    double cu, cv, ca;
    Vector *Uo, *Vo, *Ao;   // state at time t
    Vector *Ua, *Va, *Aa;   // state at time t + alpha*dt
    Vector *Un, *Vn, *An;   // state at time t + dt
    bool determiningMass;

    // Sensitivity
    int isSensitivityResidual;
    int gradNumber;
    Vector *dAa;
    Vector *dVa;
    bool assemblyFlag;
    Vector dUn, dVn, dAn;
};

#endif
