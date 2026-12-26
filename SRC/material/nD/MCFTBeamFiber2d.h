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

// Description: MCFTBeamFiber2d is a reinforced concrete material for the fibers of
// a shear-flexible 2D beam section (section NDFiber): stresses (s11, s12) from
// strains (e11, g12) with s22 = 0. The concrete follows a rotating-crack model in
// the spirit of the Modified Compression Field Theory with scalar damage; the
// stirrups are smeared and yield. See MCFTPlaneStressCore.h for the formulation.

#ifndef MCFTBeamFiber2d_h
#define MCFTBeamFiber2d_h

#include <NDMaterial.h>
#include <Vector.h>
#include <Matrix.h>
#include <MCFTPlaneStressCore.h>

class MCFTBeamFiber2d : public NDMaterial
{
  public:
    MCFTBeamFiber2d(int tag, const mcft::Param &par, double rho);
    MCFTBeamFiber2d(void);
    ~MCFTBeamFiber2d(void);

    const char *getClassType(void) const {return "MCFTBeamFiber2d";};

    int setTrialStrain(const Vector &strain);
    int setTrialStrain(const Vector &strain, const Vector &rate);
    int setTrialStrainIncr(const Vector &strain);
    int setTrialStrainIncr(const Vector &strain, const Vector &rate);
    const Vector &getStrain(void);
    const Vector &getStress(void);
    const Matrix &getTangent(void);
    const Matrix &getInitialTangent(void);
    double getRho(void) {return rho;};

    int commitState(void);
    int revertToLastCommit(void);
    int revertToStart(void);

    NDMaterial *getCopy(void);
    NDMaterial *getCopy(const char *type);
    const char *getType(void) const {return "BeamFiber2d";};
    int getOrder(void) const {return 2;};

    void Print(OPS_Stream &s, int flag = 0);
    int sendSelf(int commitTag, Channel &theChannel);
    int recvSelf(int commitTag, Channel &theChannel, FEM_ObjectBroker &theBroker);

    Response *setResponse(const char **argv, int argc, OPS_Stream &s);
    int getResponse(int responseID, Information &matInfo);

  private:
    mcft::Param p;
    double rho;
    mcft::Hist C, T;            // committed and trial history
    double eC[2], eT[2];        // committed and trial strain (e11, g12)
    double sT[3];               // trial stress (s11, s22, s12)

    static Vector stress, strain;
    static Matrix tangent;
};

#endif
