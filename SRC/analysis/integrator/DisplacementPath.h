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
// Description: This file contains the class definition for DisplacementPath.
// DisplacementPath is a static integrator following a user-defined vector
// of target displacement increments at a control node and DOF (Hsu & Mo, 2010).
//
// Written: JZhong (01/04), ported from OpenSees/xara into OpenSees-Master.
//
#ifndef DisplacementPath_h
#define DisplacementPath_h

#include <StaticIntegrator.h>

class LinearSOE;
class FE_Element;
class Vector;
class Domain;

class DisplacementPath : public StaticIntegrator
{
public:
    DisplacementPath(int node, int dof, const Vector &incrementVector, Domain *domain);
    DisplacementPath();
    ~DisplacementPath() override;

    int newStep(void) override;
    int update(const Vector &deltaU) override;
    int domainChanged(void) override;

    int sendSelf(int commitTag, Channel &theChannel) override;
    int recvSelf(int commitTag, Channel &theChannel,
                 FEM_ObjectBroker &theBroker) override;

    void Print(OPS_Stream &s, int flag = 0) override;

private:
    int theNode;                 // control node tag
    int theDof;                  // 0-based DOF index at control node
    Vector *theIncrementVector;  // displacement increment for each step
    Domain *theDomain;           // domain containing the control node
    int theDofID;                // equation number of controlled DOF

    Vector *deltaUhat, *deltaUbar, *deltaU, *deltaUstep;
    Vector *phat;                // reference load vector
    double deltaLambdaStep;      // accumulated dLambda in current step
    double currentLambda;        // current load factor (pseudo-time)

    double theCurrentIncrement;  // target deltaU at current step
    int currentStep;             // 0-based step index into theIncrementVector
};

#endif
