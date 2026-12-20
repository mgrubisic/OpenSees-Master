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
// Description: Predictor sign-tracking helper for arc-length / minimum
// unbalanced displacement norm continuation integrators, including the
// cumulative Clarke-Hancock determinant rule.
//
// Ported from OpenSees/xara into OpenSees-Master.
//
#ifndef TrackSign_h
#define TrackSign_h

#include <cmath>
#include <LinearSOE.h>

struct TrackSign {
    enum class Type {
        None,                 // no sign tracking; always return +1
        Determinant,          // cumulative Clarke-Hancock determinant rule
        DeterminantOpenSees,  // reproduce classic OpenSees determinant multiplier
        DeltaLambdaStep       // sign of previous accumulated load step
    };

    explicit TrackSign(Type type = Type::DeltaLambdaStep)
      : type(type),
        lastSign(1),
        lastDetSign(1),
        last_det(0.0),
        last_dlambda(0.0),
        haveLastDet(false),
        haveLastStep(false)
    {
    }

    double newStep(LinearSOE &soe, double dlambda) {
        const int inputSign = signNonZero(dlambda);
        int multiplier = 1;

        switch (type) {
        case Type::None:
            break;

        case Type::DeltaLambdaStep: {
            const int targetSign =
                (haveLastStep && last_dlambda != 0.0)
                ? signNonZero(last_dlambda)
                : inputSign;
            multiplier = targetSign * inputSign;
            lastSign = targetSign;
            break;
        }

        case Type::Determinant: {
            // Cumulative Clarke-Hancock rule:
            //   s_i = s_{i-1} * sign(det K_i) * sign(det K_{i-1})
            const double det = soe.getDeterminant();
            const int detSign = determinantSign(det);

            if (!haveLastDet) {
                lastSign = inputSign;
            } else if (detSign != lastDetSign) {
                lastSign = -lastSign;
            }

            last_det = det;
            lastDetSign = detSign;
            haveLastDet = true;

            multiplier = lastSign * inputSign;
            break;
        }

        case Type::DeterminantOpenSees: {
            const double det = soe.getDeterminant();
            const int detSign = openSeesSign(det);
            const int prevDetSign = haveLastDet ? lastDetSign : 1;

            multiplier = detSign * prevDetSign;

            last_det = det;
            lastDetSign = detSign;
            haveLastDet = true;

            lastSign = signNonZero(dlambda * multiplier);
            break;
        }
        }

        last_dlambda = dlambda * multiplier;
        haveLastStep = true;
        return static_cast<double>(multiplier);
    }

    double update(LinearSOE &soe, double ddlambda) {
        (void)soe;
        last_dlambda += ddlambda;
        haveLastStep = true;
        if (type == Type::DeltaLambdaStep && last_dlambda != 0.0)
            lastSign = signNonZero(last_dlambda);
        return 1.0;
    }

    double lastStepDeltaLambda() const { return last_dlambda; }
    double lastDeterminant() const { return last_det; }
    int currentPredictorSign() const { return lastSign; }
    int currentDetSign() const { return lastDetSign; }
    bool hasLastDet() const { return haveLastDet; }

    void restoreState(int sign, int detSign, double detVal, double dlam,
                      bool hasDet, bool hasStep) {
        lastSign = sign;
        lastDetSign = detSign;
        last_det = detVal;
        last_dlambda = dlam;
        haveLastDet = hasDet;
        haveLastStep = hasStep;
    }

private:
    static int signNonZero(double x) { return x < 0.0 ? -1 : 1; }
    static int openSeesSign(double det) { return det < 0.0 ? -1 : 1; }

    int determinantSign(double det) const {
        if (det < 0.0) return -1;
        if (det > 0.0) return 1;
        return haveLastDet ? lastDetSign : 1;
    }

    Type type;
    int lastSign;
    int lastDetSign;
    double last_det;
    double last_dlambda;
    bool haveLastDet;
    bool haveLastStep;
};

#endif
