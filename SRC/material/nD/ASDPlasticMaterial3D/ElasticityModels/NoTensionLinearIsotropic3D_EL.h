/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
**          Pacific Earthquake Engineering Research Center            **
**                                                                    **
** (C) Copyright 1999, The Regents of the University of California    **
** All Rights Reserved.                                               **
** ****************************************************************** */

// Original implementation: Jose Abell (UANDES), Massimo Petracca (ASDEA)
// Ported to modern Eigen3 ASDPlasticMaterial3D template interface.

#ifndef NoTensionLinearIsotropic3D_EL_H
#define NoTensionLinearIsotropic3D_EL_H

#include "../ElasticityBase.h"
#include "../AllASDModelParameterTypes.h"

class NoTensionLinearIsotropic3D_EL : public ElasticityBase<NoTensionLinearIsotropic3D_EL>
{
public:
    static constexpr const char* NAME = "NoTensionLinearIsotropic3D_EL";

    NoTensionLinearIsotropic3D_EL()
      : ElasticityBase<NoTensionLinearIsotropic3D_EL>::ElasticityBase()
    {
    }

    ELASTICITY_MATRIX
    {
        double E  = GET_PARAMETER_VALUE(YoungsModulus);
        double nu = GET_PARAMETER_VALUE(PoissonsRatio);

        EE_MATRIX.setZero();
        double lambda = (nu * E) / ((1.0 + nu) * (1.0 - 2.0 * nu));
        double mu     = E / (2.0 * (1.0 + nu));

        EE_MATRIX(0, 0) = EE_MATRIX(1, 1) = EE_MATRIX(2, 2) = 2.0 * mu + lambda;
        EE_MATRIX(0, 1) = EE_MATRIX(1, 0) = EE_MATRIX(0, 2) = EE_MATRIX(2, 0) = EE_MATRIX(1, 2) = EE_MATRIX(2, 1) = lambda;
        EE_MATRIX(3, 3) = mu;
        EE_MATRIX(4, 4) = mu;
        EE_MATRIX(5, 5) = mu;

        // Mean compressive pressure p = -trace(sigma)/3; soften when in tension (p < 0)
        double p = -stress.meanStress();
        if (p < 0.0) {
            EE_MATRIX *= 1.0e-5;
        }

        return EE_MATRIX;
    }

    using parameters_t = std::tuple<YoungsModulus, PoissonsRatio>;
};

#endif
