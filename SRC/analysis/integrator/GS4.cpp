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
// Description: Implementation of the GS4 transient integrator family.
// Ported from OpenSees/xara into OpenSees-Master with alphaF/alphaM wiring,
// domainChanged double-free fix, full commit() at t+dt, sendSelf/recvSelf,
// and OpenSees-Master DDM sensitivity support.
//
#include <GS4.h>
#include <AnalysisModel.h>
#include <Channel.h>
#include <DOF_Group.h>
#include <DOF_GrpIter.h>
#include <Domain.h>
#include <FE_EleIter.h>
#include <FE_Element.h>
#include <FEM_ObjectBroker.h>
#include <ID.h>
#include <LinearSOE.h>
#include <LoadPattern.h>
#include <Node.h>
#include <NodeIter.h>
#include <OPS_Globals.h>
#include <Parameter.h>
#include <ParameterIter.h>
#include <Vector.h>
#include <classTags.h>
#include <elementAPI.h>

#include <cassert>
#include <cmath>
#include <cstring>

namespace {
enum {
    eu = 0,
    ev = 1,
    ea = 2
};

int parseFormToken(const char *tok)
{
    if (tok == nullptr || tok[0] == '\0')
        return -1;
    if (tok[0] == 'D' || tok[0] == 'd' || tok[0] == 'U' || tok[0] == 'u')
        return 1;
    if (tok[0] == 'V' || tok[0] == 'v')
        return 2;
    if (tok[0] == 'A' || tok[0] == 'a')
        return 3;
    return -1;
}
} // namespace

void* OPS_GS4()
{
    if (OPS_GetNumRemainingInputArgs() < 2) {
        opserr << "WARNING integrator GS4 gamma beta <alphaF alphaM> "
               << "<-form D|V|A> <-init D|V|A>\n";
        return nullptr;
    }

    double gamma = 0.5;
    double beta = 0.25;
    double alphaF = 1.0;
    double alphaM = 1.0;
    int uFlag = 1;
    int iFlag = 1;

    int numData = 1;
    if (OPS_GetDoubleInput(&numData, &gamma) < 0) {
        opserr << "WARNING integrator GS4 - invalid gamma\n";
        return nullptr;
    }
    if (OPS_GetDoubleInput(&numData, &beta) < 0) {
        opserr << "WARNING integrator GS4 - invalid beta\n";
        return nullptr;
    }

    // Optional positional alphaF, alphaM or keyword options (-alphaF, -alphaM, -alpha, -form, -init)
    int posDoubleCount = 0;
    while (OPS_GetNumRemainingInputArgs() > 0) {
        // Peek whether next arg is numeric or a flag
        const char *tok = OPS_GetString();
        if (strcmp(tok, "-form") == 0 || strcmp(tok, "-solve") == 0 || strcmp(tok, "form") == 0) {
            if (OPS_GetNumRemainingInputArgs() < 1) {
                opserr << "WARNING integrator GS4 - -form requires D, V, or A\n";
                return nullptr;
            }
            uFlag = parseFormToken(OPS_GetString());
            if (uFlag < 0) {
                opserr << "WARNING integrator GS4 - invalid -form value (expected D, V, or A)\n";
                return nullptr;
            }
        } else if (strcmp(tok, "-init") == 0 || strcmp(tok, "init") == 0) {
            if (OPS_GetNumRemainingInputArgs() < 1) {
                opserr << "WARNING integrator GS4 - -init requires D, V, or A\n";
                return nullptr;
            }
            iFlag = parseFormToken(OPS_GetString());
            if (iFlag < 0) {
                opserr << "WARNING integrator GS4 - invalid -init value (expected D, V, or A)\n";
                return nullptr;
            }
        } else if (strcmp(tok, "-alphaF") == 0 || strcmp(tok, "-alpha") == 0) {
            if (OPS_GetNumRemainingInputArgs() < 1 || OPS_GetDoubleInput(&numData, &alphaF) < 0) {
                opserr << "WARNING integrator GS4 - invalid -alphaF value\n";
                return nullptr;
            }
        } else if (strcmp(tok, "-alphaM") == 0) {
            if (OPS_GetNumRemainingInputArgs() < 1 || OPS_GetDoubleInput(&numData, &alphaM) < 0) {
                opserr << "WARNING integrator GS4 - invalid -alphaM value\n";
                return nullptr;
            }
        } else {
            // Try interpreting as positional alphaF, then alphaM
            OPS_ResetCurrentInputArg(-1);
            double val = 1.0;
            if (OPS_GetDoubleInput(&numData, &val) < 0) {
                opserr << "WARNING integrator GS4 - unknown option: " << tok << "\n";
                return nullptr;
            }
            if (posDoubleCount == 0) {
                alphaF = val;
                posDoubleCount++;
            } else if (posDoubleCount == 1) {
                alphaM = val;
                posDoubleCount++;
            } else {
                opserr << "WARNING integrator GS4 - too many numeric arguments\n";
                return nullptr;
            }
        }
    }

    return new GS4(gamma, beta, alphaF, alphaM, uFlag, iFlag, false);
}

int
GS4::setConstants(int unknown,
                  double deltaT, double beta, double gamma,
                  const std::array<double, 3> &alpha,
                  GammaScheme &scheme)
{
    switch (unknown) {
    case GS4::Displacement:
        if (beta == 0.0) {
            opserr << "GS4::setConstants() - invalid beta, requires beta != 0.0\n";
            return -1;
        }
        scheme.g[eu] = 1.0;
        scheme.g[ev] = gamma / (beta * deltaT);
        scheme.g[ea] = 1.0 / (beta * deltaT * deltaT);

        scheme.G[eu][eu] = 1.0 - alpha[eu];
        scheme.G[eu][ev] = 0.0;
        scheme.G[eu][ea] = 0.0;

        scheme.G[ev][eu] = -gamma * alpha[ev] / (beta * deltaT);
        scheme.G[ev][ev] = 1.0 - alpha[ev] * gamma / beta;
        scheme.G[ev][ea] = deltaT * (1.0 - 0.5 * gamma / beta);

        scheme.G[ea][eu] = -1.0 / (beta * deltaT * deltaT);
        scheme.G[ea][ev] = -1.0 / (beta * deltaT);
        scheme.G[ea][ea] = 1.0 - 0.5 / beta;
        return 0;

    case GS4::Velocity:
        if (gamma == 0.0) {
            opserr << "GS4::setConstants() - invalid gamma, requires gamma != 0.0\n";
            return -1;
        }
        scheme.g[eu] = deltaT * beta / gamma;
        scheme.g[ev] = 1.0;
        scheme.g[ea] = 1.0 / (gamma * deltaT);

        scheme.G[eu][eu] = 1.0;
        scheme.G[eu][ev] = -deltaT * beta / gamma * (1.0 - gamma / beta);
        scheme.G[eu][ea] = deltaT * deltaT * beta / gamma * (gamma * 0.5 / beta - 1.0);

        scheme.G[ev][eu] = 0.0;
        scheme.G[ev][ev] = 0.0;
        scheme.G[ev][ea] = 0.0;

        scheme.G[ea][eu] = 0.0;
        scheme.G[ea][ev] = -1.0 / (gamma * deltaT);
        scheme.G[ea][ea] = 1.0 - 1.0 / gamma;
        return 0;

    case GS4::Acceleration:
        scheme.g[eu] = beta * deltaT * deltaT;
        scheme.g[ev] = gamma * deltaT;
        scheme.g[ea] = 1.0;

        scheme.G[eu][eu] = 1.0;
        scheme.G[eu][ev] = deltaT;
        scheme.G[eu][ea] = deltaT * deltaT * (0.5 - beta);

        scheme.G[ev][eu] = 0.0;
        scheme.G[ev][ev] = 1.0;
        scheme.G[ev][ea] = deltaT * (1.0 - gamma);

        scheme.G[ea][eu] = 0.0;
        scheme.G[ea][ev] = 0.0;
        scheme.G[ea][ea] = 0.0;
        return 0;

    default:
        opserr << "GS4::setConstants() - unknown primary variable type " << unknown << "\n";
        return -1;
    }
}

GS4::GS4()
  : TransientIntegrator(INTEGRATOR_TAGS_GS4),
    gamma(0.5), beta(0.25),
    alphaF(1.0), alphaM(1.0),
    alpha{1.0, 1.0, 1.0},
    unknown(Displacement), unknown_initialize(Displacement),
    step(0), dt(0.0),
    cu(0.0), cv(0.0), ca(0.0),
    Uo(nullptr), Vo(nullptr), Ao(nullptr),
    Ua(nullptr), Va(nullptr), Aa(nullptr),
    Un(nullptr), Vn(nullptr), An(nullptr),
    determiningMass(false),
    isSensitivityResidual(0), gradNumber(0),
    dAa(nullptr), dVa(nullptr),
    assemblyFlag(false),
    dUn(), dVn(), dAn()
{
    G1 = GammaScheme{};
    G2 = GammaScheme{};
}

GS4::GS4(double gammaVal, double betaVal,
         double alphaFVal, double alphaMVal,
         int uFlag, int iFlag, bool aFlag)
  : TransientIntegrator(INTEGRATOR_TAGS_GS4),
    gamma(gammaVal), beta(betaVal),
    alphaF(alphaFVal), alphaM(alphaMVal),
    alpha{1.0, 1.0, 1.0},
    unknown(uFlag), unknown_initialize(iFlag),
    step(0), dt(0.0),
    cu(0.0), cv(0.0), ca(0.0),
    Uo(nullptr), Vo(nullptr), Ao(nullptr),
    Ua(nullptr), Va(nullptr), Aa(nullptr),
    Un(nullptr), Vn(nullptr), An(nullptr),
    determiningMass(false),
    isSensitivityResidual(0), gradNumber(0),
    dAa(nullptr), dVa(nullptr),
    assemblyFlag(aFlag),
    dUn(), dVn(), dAn()
{
    G1 = GammaScheme{};
    G2 = GammaScheme{};
}

GS4::~GS4()
{
    delete Uo;
    delete Vo;
    delete Ao;
    delete Ua;
    delete Va;
    delete Aa;
    delete Un;
    delete Vn;
    delete An;
    delete dAa;
    delete dVa;
}

int
GS4::newStep(double deltaT)
{
    if (deltaT <= 0.0) {
        opserr << "GS4::newStep() - invalid time step dT = " << deltaT << "\n";
        return -2;
    }

    if (Un == nullptr)
        return -3;

    if (deltaT != dt)
        step = 0;
    else
        step++;

    dt = deltaT;

    // Copy committed state at t from previous step's t+dt state
    (*Uo) = *Un;
    (*Vo) = *Vn;
    (*Ao) = *An;

    if (GS4::setConstants(unknown, dt, beta, gamma, alpha, G1) < 0)
        return -1;

    cu = G1.g[eu];
    cv = G1.g[ev];
    ca = G1.g[ea];

    const double buu = G1.G[eu][eu], buv = G1.G[eu][ev], bua = G1.G[eu][ea];
    const double bvu = G1.G[ev][eu], bvv = G1.G[ev][ev], bva = G1.G[ev][ea];
    const double bau = G1.G[ea][eu], bav = G1.G[ea][ev], baa = G1.G[ea][ea];

    const int init = unknown_initialize;

    if (unknown == Displacement) {
        switch (init) {
        case Displacement:
            Vn->addVector(0.0, *Uo, bvu + cv / cu * (1.0 - buu));
            Vn->addVector(1.0, *Vo, bvv + cv / cu * (-buv));
            Vn->addVector(1.0, *Ao, bva + cv / cu * (-bua));
            An->addVector(baa, *Vo, bav);
            break;

        case Acceleration:
            Un->addVector(0.0, *Uo, buu + cu / ca * (-bau));
            Un->addVector(1.0, *Vo, buv + cu / ca * (-bav));
            Un->addVector(1.0, *Ao, bua + cu / ca * (1.0 - baa));

            Vn->addVector(0.0, *Uo, bvu + cv / ca * (-bau));
            Vn->addVector(1.0, *Vo, bvv + cv / ca * (-bav));
            Vn->addVector(1.0, *Ao, bva + cv / ca * (1.0 - baa));
            break;

        case Velocity:
            Un->addVector(0.0, *Uo, buu + cu * (-bvu) / cv);
            Un->addVector(1.0, *Vo, buv + cu * (1.0 - bvv) / cv);
            Un->addVector(1.0, *Ao, bua + cu * (-bva) / cv);

            An->addVector(0.0, *Uo, bau + ca * (-bvu) / cv);
            An->addVector(1.0, *Vo, bav + ca * (1.0 - bvv) / cv);
            An->addVector(1.0, *Ao, baa + ca * (-bva) / cv);
            break;
        }
    } else if (unknown == Velocity) {
        switch (init) {
        case Displacement:
            Vn->addVector(0.0, *Uo, bvu + cv * (1.0 - buu) / cu);
            Vn->addVector(1.0, *Vo, bvv + cv * (-buv) / cu);
            Vn->addVector(1.0, *Ao, bva + cv * (-bua) / cu);

            An->addVector(0.0, *Uo, bau + ca * (1.0 - buu) / cu);
            An->addVector(1.0, *Vo, bav + ca * (-buv) / cu);
            An->addVector(1.0, *Ao, baa + ca * (-bua) / cu);
            break;

        case Velocity:
            Un->addVector(0.0, *Uo, buu + cu * (-bvu) / cv);
            Un->addVector(1.0, *Vo, buv + cu * (1.0 - bvv) / cv);
            Un->addVector(1.0, *Ao, bua + cu * (-bva) / cv);

            An->addVector(0.0, *Uo, bau + ca * (-bvu) / cv);
            An->addVector(1.0, *Vo, bav + ca * (1.0 - bvv) / cv);
            An->addVector(1.0, *Ao, baa + ca * (-bva) / cv);
            break;

        case Acceleration:
            Un->addVector(0.0, *Uo, buu + cu * (-bau) / ca);
            Un->addVector(1.0, *Vo, buv + cu * (-bav) / ca);
            Un->addVector(1.0, *Ao, bua + cu * (1.0 - baa) / ca);

            Vn->addVector(0.0, *Uo, bvu + cv * (-bau) / ca);
            Vn->addVector(1.0, *Vo, bvv + cv * (-bav) / ca);
            Vn->addVector(1.0, *Ao, bva + cv * (1.0 - baa) / ca);
            break;
        }
    } else {
        switch (init) {
        case Displacement:
            Vn->addVector(0.0, *Uo, bvu + cv * (1.0 - buu) / cu);
            Vn->addVector(1.0, *Vo, bvv + cv * (-buv) / cu);
            Vn->addVector(1.0, *Ao, bva + cv * (-bua) / cu);

            An->addVector(0.0, *Uo, bau + ca * (1.0 - buu) / cu);
            An->addVector(1.0, *Vo, bav + ca * (-buv) / cu);
            An->addVector(1.0, *Ao, baa + ca * (-bua) / cu);
            break;

        case Velocity:
            Un->addVector(0.0, *Uo, buu + cu * (-bvu) / cv);
            Un->addVector(1.0, *Vo, buv + cu * (1.0 - bvv) / cv);
            Un->addVector(1.0, *Ao, bua + cu * (-bva) / cv);

            An->addVector(0.0, *Uo, bau + ca * (-bvu) / cv);
            An->addVector(1.0, *Vo, bav + ca * (1.0 - bvv) / cv);
            An->addVector(1.0, *Ao, baa + ca * (-bva) / cv);
            break;

        case Acceleration:
            Un->addVector(buu, *Vo, buv);
            Un->addVector(1.0, *Ao, bua + cu);

            Vn->addVector(0.0, *Uo, bvu);
            Vn->addVector(1.0, *Vo, bvv);
            Vn->addVector(1.0, *Ao, bva + cv);
            break;
        }
    }

    // Evaluate trial quantities at t + alphaF*dt and t + alphaM*dt
    (*Ua) = *Uo;
    Ua->addVector(1.0 - alphaF, *Un, alphaF);

    (*Va) = *Vo;
    Va->addVector(1.0 - alphaF, *Vn, alphaF);

    (*Aa) = *Ao;
    Aa->addVector(1.0 - alphaM, *An, alphaM);

    AnalysisModel *theModel = this->getAnalysisModel();
    if (theModel == nullptr)
        return -1;

    theModel->setResponse(*Ua, *Va, *Aa);

    double time = theModel->getCurrentDomainTime();
    time += alphaF * deltaT;
    if (theModel->updateDomain(time, deltaT) < 0) {
        opserr << "GS4::newStep() - failed to update the domain\n";
        return -4;
    }

    return 0;
}

int
GS4::update(const Vector &deltaX)
{
    AnalysisModel *theModel = this->getAnalysisModel();
    if (theModel == nullptr || Uo == nullptr)
        return -1;

    if (deltaX.Size() != Un->Size()) {
        opserr << "WARNING GS4::update() - incompatible vector sizes: expected "
               << Un->Size() << ", got " << deltaX.Size() << "\n";
        return -3;
    }

    Un->addVector(1.0, deltaX, G1.g[eu]);
    Vn->addVector(1.0, deltaX, G1.g[ev]);
    An->addVector(1.0, deltaX, G1.g[ea]);

    Ua->addVector(1.0, deltaX, alphaF * G1.g[eu]);
    Va->addVector(1.0, deltaX, alphaF * G1.g[ev]);
    Aa->addVector(1.0, deltaX, alphaM * G1.g[ea]);

    theModel->setResponse(*Ua, *Va, *Aa);
    if (theModel->updateDomain() < 0) {
        opserr << "GS4::update() - failed to update the domain\n";
        return -4;
    }

    return 0;
}

int
GS4::commit(void)
{
    AnalysisModel *theModel = this->getAnalysisModel();
    if (theModel == nullptr) {
        opserr << "WARNING GS4::commit() - no AnalysisModel set\n";
        return -1;
    }

    // Set final converged response at t + dt before committing
    theModel->setResponse(*Un, *Vn, *An);
    if (theModel->updateDomain() < 0) {
        opserr << "GS4::commit() - failed to update the domain\n";
        return -4;
    }

    if (alphaF != 1.0) {
        double time = theModel->getCurrentDomainTime();
        time += (1.0 - alphaF) * dt;
        theModel->setCurrentDomainTime(time);
    }

    return theModel->commitDomain();
}

const Vector &
GS4::getVel(void)
{
    return *Va;
}

double
GS4::getCFactor(void)
{
    return alphaF * cv;
}

int
GS4::revertToLastStep(void)
{
    if (Un != nullptr) {
        (*Un) = *Uo;
        (*Vn) = *Vo;
        (*An) = *Ao;
    }
    return 0;
}

int
GS4::revertToStart(void)
{
    if (Uo != nullptr) Uo->Zero();
    if (Vo != nullptr) Vo->Zero();
    if (Ao != nullptr) Ao->Zero();
    if (Ua != nullptr) Ua->Zero();
    if (Va != nullptr) Va->Zero();
    if (Aa != nullptr) Aa->Zero();
    if (Un != nullptr) Un->Zero();
    if (Vn != nullptr) Vn->Zero();
    if (An != nullptr) An->Zero();
    return 0;
}

int
GS4::formEleTangent(FE_Element *theEle)
{
    if (determiningMass)
        return 0;

    theEle->zeroTangent();

    switch (statusFlag) {
    case CURRENT_TANGENT:
        theEle->addKtToTang(alphaF * G1.g[eu]);
        theEle->addCtoTang(alphaF * G1.g[ev]);
        theEle->addMtoTang(alphaM * G1.g[ea]);
        break;
    case INITIAL_TANGENT:
        theEle->addKiToTang(alphaF * G1.g[eu]);
        theEle->addCtoTang(alphaF * G1.g[ev]);
        theEle->addMtoTang(alphaM * G1.g[ea]);
        break;
    case HALL_TANGENT:
        theEle->addKtToTang(alphaF * cu * cFactor);
        theEle->addKiToTang(alphaF * cu * iFactor);
        theEle->addCtoTang(alphaF * cv);
        theEle->addMtoTang(alphaM * ca);
        break;
    }
    return 0;
}

int
GS4::formNodTangent(DOF_Group *theDof)
{
    if (determiningMass)
        return 0;

    theDof->zeroTangent();
    theDof->addCtoTang(alphaF * G1.g[ev]);
    theDof->addMtoTang(alphaM * G1.g[ea]);
    return 0;
}

int
GS4::domainChanged(void)
{
    AnalysisModel *myModel = this->getAnalysisModel();
    LinearSOE *theLinSOE = this->getLinearSOE();
    if (myModel == nullptr || theLinSOE == nullptr)
        return -1;

    const Vector &x = theLinSOE->getX();
    const int size = x.Size();

    if (Uo == nullptr || Uo->Size() != size) {
        delete Uo;
        delete Vo;
        delete Ao;
        delete Ua;
        delete Va;
        delete Aa;
        delete Un;
        delete Vn;
        delete An;

        Uo = new Vector(size);
        Vo = new Vector(size);
        Ao = new Vector(size);
        Ua = new Vector(size);
        Va = new Vector(size);
        Aa = new Vector(size);
        Un = new Vector(size);
        Vn = new Vector(size);
        An = new Vector(size);
        dUn.resize(size);
        dUn.Zero();
        dVn.resize(size);
        dVn.Zero();
        dAn.resize(size);
        dAn.Zero();
    }

    DOF_GrpIter &theDOFs = myModel->getDOFs();
    DOF_Group *group;
    while ((group = theDOFs()) != nullptr) {
        const ID &id = group->getID();
        const int idSize = id.Size();

        const Vector &disp = group->getCommittedDisp();
        for (int i = 0; i < idSize; ++i) {
            const int loc = id(i);
            if (loc >= 0)
                (*Un)(loc) = disp(i);
        }

        const Vector &vel = group->getCommittedVel();
        for (int i = 0; i < idSize; ++i) {
            const int loc = id(i);
            if (loc >= 0)
                (*Vn)(loc) = vel(i);
        }

        const Vector &accel = group->getCommittedAccel();
        for (int i = 0; i < idSize; ++i) {
            const int loc = id(i);
            if (loc >= 0)
                (*An)(loc) = accel(i);
        }
    }

    return 0;
}

int
GS4::formEleResidual(FE_Element *elem)
{
    if (!isSensitivityResidual) {
        this->TransientIntegrator::formEleResidual(elem);
        return 0;
    }

    elem->zeroResidual();

    if (unknown != Displacement) {
        opserr << "ERROR: GS4::formEleResidual() - sensitivity requires displacement form (-form D)\n";
        return -1;
    }

    const double stepDt = gamma / (beta * cv);
    const double a2 = -ca;
    const double a3 = -cv / gamma;
    const double a4 = 1.0 - 1.0 / (2.0 * beta);
    const double bvu = -cv;
    const double bvv = 1.0 - gamma / beta;
    const double bva = stepDt * (1.0 - gamma / (2.0 * beta));

    const int n = Un->Size();
    Vector prevDU(n), prevDV(n), prevDA(n);
    AnalysisModel *myModel = this->getAnalysisModel();
    DOF_GrpIter &theDOFs = myModel->getDOFs();
    DOF_Group *dofPtr;
    while ((dofPtr = theDOFs()) != nullptr) {
        const ID &id = dofPtr->getID();
        const int idSize = id.Size();
        const Vector &dispSens = dofPtr->getDispSensitivity(gradNumber);
        const Vector &velSens = dofPtr->getVelSensitivity(gradNumber);
        const Vector &accSens = dofPtr->getAccSensitivity(gradNumber);
        for (int i = 0; i < idSize; ++i) {
            const int loc = id(i);
            if (loc >= 0) {
                prevDU(loc) = dispSens(i);
                prevDV(loc) = velSens(i);
                prevDA(loc) = accSens(i);
            }
        }
    }

    Vector tmp1(n);
    tmp1.addVector(0.0, prevDU, a2);
    tmp1.addVector(1.0, prevDV, a3);
    tmp1.addVector(1.0, prevDA, a4);

    Vector tmp2(n);
    tmp2.addVector(0.0, prevDU, bvu);
    tmp2.addVector(1.0, prevDV, bvv);
    tmp2.addVector(1.0, prevDA, bva);

    if (dAa == nullptr || dAa->Size() != n) {
        delete dAa;
        dAa = new Vector(n);
    }
    if (dVa == nullptr || dVa->Size() != n) {
        delete dVa;
        dVa = new Vector(n);
    }
    (*dAa) = tmp1;
    (*dVa) = tmp2;

    elem->addResistingForceSensitivity(gradNumber);
    elem->addM_ForceSensitivity(gradNumber, *An, -1.0);
    elem->addM_Force(*dAa, -1.0);
    elem->addD_Force(*dVa, -1.0);
    elem->addD_ForceSensitivity(gradNumber, *Vn, -1.0);
    return 0;
}

int
GS4::formNodUnbalance(DOF_Group *theDof)
{
    if (!isSensitivityResidual) {
        this->TransientIntegrator::formNodUnbalance(theDof);
        return 0;
    }

    theDof->zeroUnbalance();
    theDof->addM_Force(*dAa, -1.0);
    theDof->addM_ForceSensitivity(*An, -1.0);
    theDof->addD_Force(*dVa, -1.0);
    theDof->addD_ForceSensitivity(*Vn, -1.0);
    theDof->addPtoUnbalance();
    return 0;
}

int
GS4::formIndependentSensitivityRHS(void)
{
    return 0;
}

int
GS4::formSensitivityRHS(int grad)
{
    isSensitivityResidual = 1;
    gradNumber = grad;

    LinearSOE *theSOE = this->getLinearSOE();
    AnalysisModel *theModel = this->getAnalysisModel();

    FE_Element *elem;
    FE_EleIter &theEles = theModel->getFEs();
    while ((elem = theEles()) != nullptr)
        theSOE->addB(elem->getResidual(this), elem->getID());

    DOF_Group *group;
    DOF_GrpIter &theDOFs = theModel->getDOFs();
    while ((group = theDOFs()) != nullptr)
        theSOE->addB(group->getUnbalance(this), group->getID());

    isSensitivityResidual = 0;
    return 0;
}

int
GS4::saveSensitivity(const Vector &vNew, int gradNum, int numGrads)
{
    if (unknown != Displacement) {
        opserr << "ERROR: GS4::saveSensitivity() - sensitivity requires displacement form (-form D)\n";
        return -1;
    }

    const double stepDt = gamma / (beta * cv);
    const double a2 = -ca;
    const double a3 = -cv / gamma;
    const double a4 = 1.0 - 1.0 / (2.0 * beta);
    const double a5 = cv;
    const double bvu = -cv;
    const double bvv = 1.0 - gamma / beta;
    const double bva = stepDt * (1.0 - gamma / (2.0 * beta));

    const int vectorSize = Un->Size();
    Vector prevDU(vectorSize), prevDV(vectorSize), prevDA(vectorSize);

    AnalysisModel *myModel = this->getAnalysisModel();
    DOF_GrpIter &theDOFs = myModel->getDOFs();
    DOF_Group *dofPtr;
    while ((dofPtr = theDOFs()) != nullptr) {
        const ID &id = dofPtr->getID();
        const int idSize = id.Size();
        const Vector &dispSens = dofPtr->getDispSensitivity(gradNum);
        const Vector &velSens = dofPtr->getVelSensitivity(gradNum);
        const Vector &accSens = dofPtr->getAccSensitivity(gradNum);
        for (int i = 0; i < idSize; ++i) {
            const int loc = id(i);
            if (loc >= 0) {
                prevDU(loc) = dispSens(i);
                prevDV(loc) = velSens(i);
                prevDA(loc) = accSens(i);
            }
        }
    }

    Vector vdotNew(vectorSize);
    Vector vdotdotNew(vectorSize);

    vdotdotNew.addVector(0.0, vNew, ca);
    vdotdotNew.addVector(1.0, prevDU, a2);
    vdotdotNew.addVector(1.0, prevDV, a3);
    vdotdotNew.addVector(1.0, prevDA, a4);

    vdotNew.addVector(0.0, vNew, a5);
    vdotNew.addVector(1.0, prevDU, bvu);
    vdotNew.addVector(1.0, prevDV, bvv);
    vdotNew.addVector(1.0, prevDA, bva);

    dUn = vNew;
    dVn = vdotNew;
    dAn = vdotdotNew;

    DOF_GrpIter &theDOFGrps = myModel->getDOFs();
    DOF_Group *dofPtr1;
    while ((dofPtr1 = theDOFGrps()) != nullptr) {
        dofPtr1->saveSensitivity(vNew, vdotNew, vdotdotNew, gradNum, numGrads);
    }

    return 0;
}

int
GS4::commitSensitivity(int gradNum, int numGrads)
{
    AnalysisModel *theAnalysisModel = this->getAnalysisModel();
    FE_Element *elePtr;
    FE_EleIter &theEles = theAnalysisModel->getFEs();
    while ((elePtr = theEles()) != nullptr) {
        elePtr->commitSensitivity(gradNum, numGrads);
    }
    return 0;
}

int
GS4::computeSensitivities(void)
{
    LinearSOE *theSOE = this->getLinearSOE();
    theSOE->zeroB();

    this->formIndependentSensitivityRHS();

    AnalysisModel *theModel = this->getAnalysisModel();
    Domain *theDomain = theModel->getDomainPtr();

    Parameter *theParam;
    ParameterIter &paramIter = theDomain->getParameters();
    while ((theParam = paramIter()) != nullptr)
        theParam->activate(false);

    const int numGrads = theDomain->getNumParameters();
    paramIter = theDomain->getParameters();
    while ((theParam = paramIter()) != nullptr) {
        theParam->activate(true);
        theSOE->zeroB();

        const int gradIndex = theParam->getGradIndex();
        this->formSensitivityRHS(gradIndex);

        theSOE->solve();
        this->saveSensitivity(theSOE->getX(), gradIndex, numGrads);
        this->commitSensitivity(gradIndex, numGrads);

        theParam->activate(false);
    }

    return 0;
}

int
GS4::sendSelf(int cTag, Channel &theChannel)
{
    Vector data(7);
    data(0) = gamma;
    data(1) = beta;
    data(2) = alphaF;
    data(3) = alphaM;
    data(4) = static_cast<double>(unknown);
    data(5) = static_cast<double>(unknown_initialize);
    data(6) = assemblyFlag ? 1.0 : 0.0;

    if (theChannel.sendVector(this->getDbTag(), cTag, data) < 0) {
        opserr << "WARNING GS4::sendSelf() - could not send data\n";
        return -1;
    }
    return 0;
}

int
GS4::recvSelf(int cTag, Channel &theChannel, FEM_ObjectBroker &theBroker)
{
    Vector data(7);
    if (theChannel.recvVector(this->getDbTag(), cTag, data) < 0) {
        opserr << "WARNING GS4::recvSelf() - could not recv data\n";
        return -1;
    }
    gamma = data(0);
    beta = data(1);
    alphaF = data(2);
    alphaM = data(3);
    unknown = static_cast<int>(data(4));
    unknown_initialize = static_cast<int>(data(5));
    assemblyFlag = (data(6) != 0.0);
    return 0;
}

void
GS4::Print(OPS_Stream &s, int flag)
{
    if (flag == OPS_PRINT_PRINTMODEL_JSON)
        return;

    AnalysisModel *theModel = this->getAnalysisModel();
    if (theModel != nullptr) {
        s << "\t GS4 - currentTime: " << theModel->getCurrentDomainTime() << "\n";
    }
    s << "\t gamma: " << gamma << "  beta: " << beta
      << "  alphaF: " << alphaF << "  alphaM: " << alphaM << "\n";
    s << "\t form: " << unknown << "  init: " << unknown_initialize << "\n";
}
