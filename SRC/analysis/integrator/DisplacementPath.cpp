/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
**          Pacific Earthquake Engineering Research Center            **
**                                                                    **
**                                                                    **
** (C) Copyright 1999, The Regents of the University of California    **
** All Rights Reserved.                                               **
**                                                                    **
** Commercial use of this program without express permission of the   **
** University of California, Berkeley, is strictly prohibited.  See   **
** file 'COPYRIGHT'  in main directory for information on usage and   **
** redistribution,  and for a DISCLAIMER OF ALL WARRANTIES.           **
**                                                                    **
** Developed by:                                                      **
**   Frank McKenna (fmckenna@ce.berkeley.edu)                         **
**   Gregory L. Fenves (fenves@ce.berkeley.edu)                       **
**   Filip C. Filippou (filippou@ce.berkeley.edu)                     **
**                                                                    **
** ****************************************************************** */
//
// Written: JZhong (01/04), ported from OpenSees/xara into OpenSees-Master.
//
// Description: Static integrator following a user-defined vector of
// displacement increments at a controlled node and DOF.
// Reference: Hsu, T.T.C. and Mo, Y.L. (2010), "Unified Theory of Concrete
// Structures", John Wiley & Sons.
//
#include <DisplacementPath.h>
#include <AnalysisModel.h>
#include <Channel.h>
#include <DOF_Group.h>
#include <Domain.h>
#include <FEM_ObjectBroker.h>
#include <ID.h>
#include <LinearSOE.h>
#include <Node.h>
#include <OPS_Globals.h>
#include <Vector.h>
#include <classTags.h>
#include <elementAPI.h>

#include <cmath>
#include <cstring>
#include <fstream>
#include <vector>

void* OPS_DisplacementPath()
{
    if (OPS_GetNumRemainingInputArgs() < 3) {
        opserr << "WARNING integrator DisplacementPath nodeTag dof "
               << "(inc1 inc2 ... | -file fileName)\n";
        return nullptr;
    }

    int iData[2];
    int numData = 2;
    if (OPS_GetIntInput(&numData, iData) < 0) {
        opserr << "WARNING integrator DisplacementPath invalid nodeTag or dof\n";
        return nullptr;
    }
    int nodeTag = iData[0];
    int dof = iData[1];

    Domain *theDomain = OPS_GetDomain();
    if (theDomain == nullptr) {
        opserr << "WARNING integrator DisplacementPath - no Domain available\n";
        return nullptr;
    }

    std::vector<double> increments;
    int rem = OPS_GetNumRemainingInputArgs();

    // Check if -file option is provided
    bool fromFile = false;
    if (rem == 2) {
        const char *token = OPS_GetString();
        if (strcmp(token, "-file") == 0 || strcmp(token, "file") == 0) {
            fromFile = true;
            const char *fileName = OPS_GetString();
            std::ifstream inFile(fileName);
            if (!inFile.is_open()) {
                opserr << "WARNING integrator DisplacementPath - cannot open file: "
                       << fileName << "\n";
                return nullptr;
            }
            double val = 0.0;
            while (inFile >> val) {
                increments.push_back(val);
            }
            inFile.close();
        } else {
            // Reset and read as doubles below
            OPS_ResetCurrentInputArg(-1);
        }
    }

    if (!fromFile) {
        int nInc = OPS_GetNumRemainingInputArgs();
        if (nInc <= 0) {
            opserr << "WARNING integrator DisplacementPath - no displacement increments given\n";
            return nullptr;
        }
        increments.resize(static_cast<std::size_t>(nInc));
        if (OPS_GetDoubleInput(&nInc, increments.data()) < 0) {
            opserr << "WARNING integrator DisplacementPath - invalid displacement increments\n";
            return nullptr;
        }
    }

    if (increments.empty()) {
        opserr << "WARNING integrator DisplacementPath - empty increment vector\n";
        return nullptr;
    }

    Vector incVec(static_cast<int>(increments.size()));
    for (std::size_t i = 0; i < increments.size(); ++i) {
        incVec(static_cast<int>(i)) = increments[i];
    }

    return new DisplacementPath(nodeTag, dof - 1, incVec, theDomain);
}

DisplacementPath::DisplacementPath(int node, int dof,
                                   const Vector &incrementVector,
                                   Domain *domain)
  : StaticIntegrator(INTEGRATOR_TAGS_DisplacementPath),
    theNode(node),
    theDof(dof),
    theIncrementVector(nullptr),
    theDomain(domain),
    theDofID(-1),
    deltaUhat(nullptr),
    deltaUbar(nullptr),
    deltaU(nullptr),
    deltaUstep(nullptr),
    phat(nullptr),
    deltaLambdaStep(0.0),
    currentLambda(0.0),
    theCurrentIncrement(0.0),
    currentStep(0)
{
    theIncrementVector = new Vector(incrementVector);
    if (theIncrementVector == nullptr || theIncrementVector->Size() == 0) {
        opserr << "WARNING DisplacementPath::DisplacementPath() - empty increment vector\n";
    }
}

DisplacementPath::DisplacementPath()
  : StaticIntegrator(INTEGRATOR_TAGS_DisplacementPath),
    theNode(0),
    theDof(0),
    theIncrementVector(nullptr),
    theDomain(nullptr),
    theDofID(-1),
    deltaUhat(nullptr),
    deltaUbar(nullptr),
    deltaU(nullptr),
    deltaUstep(nullptr),
    phat(nullptr),
    deltaLambdaStep(0.0),
    currentLambda(0.0),
    theCurrentIncrement(0.0),
    currentStep(0)
{
}

DisplacementPath::~DisplacementPath()
{
    delete deltaUhat;
    delete deltaU;
    delete deltaUstep;
    delete deltaUbar;
    delete phat;
    delete theIncrementVector;
}

int
DisplacementPath::newStep(void)
{
    if (theDofID == -1) {
        opserr << "DisplacementPath::newStep() - domainChanged has not been called\n";
        return -1;
    }

    AnalysisModel *theModel = this->getAnalysisModel();
    LinearSOE *theLinSOE = this->getLinearSOE();
    if (theModel == nullptr || theLinSOE == nullptr) {
        opserr << "WARNING DisplacementPath::newStep() - no AnalysisModel or LinearSOE\n";
        return -1;
    }

    if (theIncrementVector == nullptr || theIncrementVector->Size() == 0) {
        opserr << "DisplacementPath::newStep() - no increment vector associated with object\n";
        return -2;
    }

    if (currentStep < theIncrementVector->Size()) {
        theCurrentIncrement = (*theIncrementVector)(currentStep);
    } else {
        theCurrentIncrement = 0.0;
        opserr << "DisplacementPath::newStep() - reached end of specified displacement path; "
               << "setting increment = 0.0\n";
    }

    currentLambda = theModel->getCurrentDomainTime();

    // Form tangent and solve K * dUhat = phat
    this->formTangent();
    theLinSOE->setB(*phat);
    if (theLinSOE->solve() < 0) {
        opserr << "DisplacementPath::newStep() - failed in solver\n";
        return -1;
    }
    (*deltaUhat) = theLinSOE->getX();
    Vector &dUhat = *deltaUhat;

    const double dUahat = dUhat(theDofID);
    if (dUahat == 0.0) {
        opserr << "WARNING DisplacementPath::newStep() - dUahat is zero "
               << "(zero reference displacement at control node DOF, step "
               << currentStep << ")\n";
        return -1;
    }

    const double dLambda = theCurrentIncrement / dUahat;

    deltaLambdaStep = dLambda;
    currentLambda += dLambda;

    (*deltaU) = dUhat;
    (*deltaU) *= dLambda;
    (*deltaUstep) = (*deltaU);

    theModel->incrDisp(*deltaU);
    theModel->applyLoadDomain(currentLambda);
    if (theModel->updateDomain() < 0) {
        opserr << "DisplacementPath::newStep() - model failed to update for new dU\n";
        return -1;
    }

    currentStep++;
    return 0;
}

int
DisplacementPath::update(const Vector &dU)
{
    if (theDofID == -1) {
        opserr << "DisplacementPath::update() - domainChanged has not been called\n";
        return -1;
    }

    AnalysisModel *theModel = this->getAnalysisModel();
    LinearSOE *theLinSOE = this->getLinearSOE();
    if (theModel == nullptr || theLinSOE == nullptr) {
        opserr << "WARNING DisplacementPath::update() - no AnalysisModel or LinearSOE\n";
        return -1;
    }

    (*deltaUbar) = dU;
    const double dUabar = (*deltaUbar)(theDofID);

    // Solve K * dUhat = phat
    theLinSOE->setB(*phat);
    if (theLinSOE->solve() < 0) {
        opserr << "DisplacementPath::update() - failed in solver\n";
        return -1;
    }
    (*deltaUhat) = theLinSOE->getX();

    const double dUahat = (*deltaUhat)(theDofID);
    if (dUahat == 0.0) {
        opserr << "WARNING DisplacementPath::update() - dUahat is zero "
               << "(zero reference displacement at control node DOF)\n";
        return -1;
    }

    const double dLambda = -dUabar / dUahat;

    (*deltaU) = (*deltaUbar);
    deltaU->addVector(1.0, *deltaUhat, dLambda);

    (*deltaUstep) += *deltaU;
    deltaLambdaStep += dLambda;
    currentLambda += dLambda;

    theModel->incrDisp(*deltaU);
    theModel->applyLoadDomain(currentLambda);
    if (theModel->updateDomain() < 0) {
        opserr << "DisplacementPath::update() - model failed to update for new dU\n";
        return -1;
    }

    theLinSOE->setX(*deltaU);
    return 0;
}

int
DisplacementPath::domainChanged(void)
{
    AnalysisModel *theModel = this->getAnalysisModel();
    LinearSOE *theLinSOE = this->getLinearSOE();
    if (theModel == nullptr || theLinSOE == nullptr) {
        opserr << "WARNING DisplacementPath::domainChanged() - no AnalysisModel or LinearSOE\n";
        return -1;
    }

    if (theDomain == nullptr) {
        theDomain = theModel->getDomainPtr();
    }

    const int size = theModel->getNumEqn();

    if (deltaUhat == nullptr || deltaUhat->Size() != size) {
        delete deltaUhat;
        deltaUhat = new Vector(size);
    }
    if (deltaUbar == nullptr || deltaUbar->Size() != size) {
        delete deltaUbar;
        deltaUbar = new Vector(size);
    }
    if (deltaU == nullptr || deltaU->Size() != size) {
        delete deltaU;
        deltaU = new Vector(size);
    }
    if (deltaUstep == nullptr || deltaUstep->Size() != size) {
        delete deltaUstep;
        deltaUstep = new Vector(size);
    }
    if (phat == nullptr || phat->Size() != size) {
        delete phat;
        phat = new Vector(size);
    }

    // Determine phat by applying unit load factor
    currentLambda = theModel->getCurrentDomainTime();
    currentLambda += 1.0;
    theModel->applyLoadDomain(currentLambda);
    this->formNodalUnbalance();
    (*phat) = theLinSOE->getB();
    currentLambda -= 1.0;
    theModel->setCurrentDomainTime(currentLambda);

    // Resolve equation ID of the controlled node DOF
    theDofID = -1;
    if (theDomain == nullptr) {
        opserr << "DisplacementPath::domainChanged() - no Domain pointer\n";
        return -1;
    }
    Node *theNodePtr = theDomain->getNode(theNode);
    if (theNodePtr == nullptr) {
        opserr << "DisplacementPath::domainChanged() - node " << theNode
               << " not found in Domain\n";
        return -1;
    }
    DOF_Group *theGroup = theNodePtr->getDOF_GroupPtr();
    if (theGroup == nullptr) {
        opserr << "DisplacementPath::domainChanged() - no DOF_Group associated with node "
               << theNode << "\n";
        return -1;
    }
    const ID &theID = theGroup->getID();
    if (theDof < 0 || theDof >= theID.Size()) {
        opserr << "DisplacementPath::domainChanged() - invalid DOF " << (theDof + 1)
               << " for node " << theNode << "\n";
        return -1;
    }
    theDofID = theID(theDof);
    if (theDofID < 0) {
        opserr << "DisplacementPath::domainChanged() - controlled DOF " << (theDof + 1)
               << " at node " << theNode << " is constrained\n";
        return -1;
    }

    return 0;
}

int
DisplacementPath::sendSelf(int cTag, Channel &theChannel)
{
    ID idata(4);
    idata(0) = theNode;
    idata(1) = theDof;
    idata(2) = currentStep;
    idata(3) = (theIncrementVector != nullptr) ? theIncrementVector->Size() : 0;

    if (theChannel.sendID(0, cTag, idata) < 0) {
        opserr << "DisplacementPath::sendSelf() - failed to send ID\n";
        return -1;
    }

    if (idata(3) > 0) {
        if (theChannel.sendVector(0, cTag, *theIncrementVector) < 0) {
            opserr << "DisplacementPath::sendSelf() - failed to send increment vector\n";
            return -1;
        }
    }

    return 0;
}

int
DisplacementPath::recvSelf(int cTag, Channel &theChannel, FEM_ObjectBroker &theBroker)
{
    ID idata(4);
    if (theChannel.recvID(0, cTag, idata) < 0) {
        opserr << "DisplacementPath::recvSelf() - failed to recv ID\n";
        return -1;
    }
    theNode = idata(0);
    theDof = idata(1);
    currentStep = idata(2);
    const int nInc = idata(3);

    delete theIncrementVector;
    theIncrementVector = nullptr;
    if (nInc > 0) {
        theIncrementVector = new Vector(nInc);
        if (theChannel.recvVector(0, cTag, *theIncrementVector) < 0) {
            opserr << "DisplacementPath::recvSelf() - failed to recv increment vector\n";
            return -1;
        }
    }

    return 0;
}

void
DisplacementPath::Print(OPS_Stream &s, int flag)
{
    if (flag == OPS_PRINT_PRINTMODEL_JSON)
        return;

    s << "\t DisplacementPath: node " << theNode << " dof " << (theDof + 1)
      << " currentStep " << currentStep << " currentLambda " << currentLambda << "\n";
}
