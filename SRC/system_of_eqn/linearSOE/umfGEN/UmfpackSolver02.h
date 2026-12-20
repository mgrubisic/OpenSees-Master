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
// Description: This file contains the class definition for UmfpackSolver02.
// It solves a SparseGenCSC system by calling UMFPACK, caching the numeric
// factorization across solves until the matrix changes, and optionally
// computing the matrix determinant for bifurcation / sign tracking.
//
// Ported from OpenSees/xara into OpenSees-Master.
//
#ifndef UmfpackSolver02_h
#define UmfpackSolver02_h

#include <LinearSOESolver.h>
#include "../../../../OTHER/UMFPACK/umfpack.h"

#include <array>

class Channel;
class FEM_ObjectBroker;
class SparseGenCSC;
class Vector;

class UmfpackSolver02 : public LinearSOESolver
{
public:
    explicit UmfpackSolver02(bool doDet = false);
    ~UmfpackSolver02() override;

    UmfpackSolver02(const UmfpackSolver02 &) = delete;
    UmfpackSolver02 &operator=(const UmfpackSolver02 &) = delete;
    UmfpackSolver02(UmfpackSolver02 &&) = delete;
    UmfpackSolver02 &operator=(UmfpackSolver02 &&) = delete;

    int solve(void) override;
    int solve(const Vector &B, Vector &X);
    int setSize(void) override;

    int setLinearSOE(SparseGenCSC &theSOE);

    double getDeterminant(void) override;
    bool requireDeterminant(void) { doDeterminant = true; return true; }

    int reset(void) override {
        this->clearNumeric();
        return 0;
    }

    int sendSelf(int commitTag, Channel &theChannel) override;
    int recvSelf(int commitTag, Channel &theChannel,
                 FEM_ObjectBroker &theBroker) override;

private:
    void clearSymbolic();
    void clearNumeric();

    void *symbolic;
    void *numeric;
    std::array<double, UMFPACK_CONTROL> control;
    std::array<double, UMFPACK_INFO> info;
    SparseGenCSC *theSOE;
    double determinant;
    bool doDeterminant;
};

#endif
