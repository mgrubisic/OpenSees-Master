//===----------------------------------------------------------------------===//
//
//                                   xara
//                              https://xara.so
//
//===----------------------------------------------------------------------===//
//
// Copyright (c) 2026, OpenSees/Xara Developers
// All rights reserved.  No warranty, explicit or implicit, is provided.
//
// This source code is licensed under the BSD 2-Clause License.
// See LICENSE file or https://opensource.org/licenses/BSD-2-Clause
//
//===----------------------------------------------------------------------===//
//
// Ported from OpenSees/xara into OpenSees-Master.
//
#include <UmfpackSolver02.h>
#include <SparseGenCSC.h>

#include <Channel.h>
#include <FEM_ObjectBroker.h>
#include <ID.h>
#include <OPS_Globals.h>
#include <Vector.h>
#include <classTags.h>
#include <elementAPI.h>

#include <cstring>
#include <limits>

void* OPS_UmfpackSolver02()
{
    bool doDet = false;
    std::size_t maxScatterBytes = SparseGenCSC::DefaultScatterCacheSize;

    while (OPS_GetNumRemainingInputArgs() > 0) {
        const char *opt = OPS_GetString();
        if (strcmp(opt, "-det") == 0 || strcmp(opt, "-determinant") == 0 ||
            strcmp(opt, "det") == 0) {
            doDet = true;
        } else if (strcmp(opt, "-maxScatterBytes") == 0 ||
                   strcmp(opt, "-scatterCache") == 0) {
            if (OPS_GetNumRemainingInputArgs() < 1) {
                opserr << "WARNING UmfPack02: -maxScatterBytes requires an integer value\n";
                return nullptr;
            }
            int numData = 1;
            int bytes = 0;
            if (OPS_GetIntInput(&numData, &bytes) < 0 || bytes < 0) {
                opserr << "WARNING UmfPack02: invalid -maxScatterBytes value\n";
                return nullptr;
            }
            maxScatterBytes = static_cast<std::size_t>(bytes);
        } else if (strcmp(opt, "-factorOnce") == 0 || strcmp(opt, "-FactorOnce") == 0) {
            // Numeric factorization is cached automatically until A changes.
        } else {
            opserr << "WARNING UmfPack02: unknown option \"" << opt
                   << "\" (expected -det, -determinant, or -maxScatterBytes)\n";
            return nullptr;
        }
    }

    UmfpackSolver02 *theSolver = new UmfpackSolver02(doDet);
    return new SparseGenCSC(*theSolver, maxScatterBytes);
}

UmfpackSolver02::UmfpackSolver02(bool doDet)
  : LinearSOESolver(SOLVER_TAGS_UmfpackSolver02),
    symbolic(nullptr),
    numeric(nullptr),
    control(),
    info(),
    theSOE(nullptr),
    determinant(0.0),
    doDeterminant(doDet)
{
}

UmfpackSolver02::~UmfpackSolver02()
{
    this->clearSymbolic();
    this->clearNumeric();
}

int
UmfpackSolver02::solve(void)
{
    if (theSOE == nullptr)
        return -1;

    return this->solve(theSOE->getB(), theSOE->X);
}

int
UmfpackSolver02::solve(const Vector &B, Vector &X)
{
    if (theSOE == nullptr)
        return -1;

    const int size = X.Size();
    const int nnz = static_cast<int>(theSOE->getRowIndices().size());
    if (size == 0 || nnz == 0)
        return 0;

    if (symbolic == nullptr)
        return -1;

    if (B.Size() != size || static_cast<int>(theSOE->getPointers().size()) != size + 1)
        return -1;

    int status;
    if (numeric == nullptr) {
        status = umfpack_di_numeric(theSOE->getPointers().data(),
                                    theSOE->getRowIndices().data(),
                                    theSOE->getValues().data(),
                                    symbolic,
                                    &numeric,
                                    control.data(), info.data());
        if (status != UMFPACK_OK) {
            this->clearNumeric();
            return -1;
        }
    }

    status = umfpack_di_solve(UMFPACK_A,
                              theSOE->getPointers().data(),
                              theSOE->getRowIndices().data(),
                              theSOE->getValues().data(),
                              &X(0),
                              &const_cast<Vector &>(B)(0),
                              numeric,
                              control.data(), info.data());

    if (doDeterminant)
        umfpack_di_get_determinant(&determinant, nullptr, numeric, info.data());

    return status == UMFPACK_OK ? 0 : -1;
}

int
UmfpackSolver02::setSize(void)
{
    this->clearNumeric();
    this->clearSymbolic();
    umfpack_di_defaults(control.data());
    control[UMFPACK_PIVOT_TOLERANCE] = 1.0;
    control[UMFPACK_STRATEGY] = UMFPACK_STRATEGY_SYMMETRIC;

    if (theSOE == nullptr) {
        return -1;
    }

    const int size = theSOE->getX().Size();
    const int nnz = static_cast<int>(theSOE->Ai.size());
    if (size == 0 || nnz == 0)
        return 0;

    if (static_cast<int>(theSOE->getPointers().size()) != size + 1)
        return -1;

    const int status = umfpack_di_symbolic(size, size,
                                           theSOE->getPointers().data(),
                                           theSOE->getRowIndices().data(),
                                           theSOE->getValues().data(),
                                           &symbolic,
                                           control.data(),
                                           info.data());
    if (status != UMFPACK_OK) {
        this->clearSymbolic();
        return -1;
    }

    return 0;
}

int
UmfpackSolver02::setLinearSOE(SparseGenCSC &soe)
{
    theSOE = &soe;
    return 0;
}

double
UmfpackSolver02::getDeterminant(void)
{
    return doDeterminant ? determinant : std::numeric_limits<double>::quiet_NaN();
}

void
UmfpackSolver02::clearSymbolic()
{
    if (symbolic != nullptr) {
        umfpack_di_free_symbolic(&symbolic);
    }
    symbolic = nullptr;
}

void
UmfpackSolver02::clearNumeric()
{
    if (numeric != nullptr) {
        umfpack_di_free_numeric(&numeric);
    }
    numeric = nullptr;
}

int
UmfpackSolver02::sendSelf(int commitTag, Channel &theChannel)
{
    ID data(1);
    data(0) = doDeterminant ? 1 : 0;
    if (theChannel.sendID(0, commitTag, data) < 0) {
        opserr << "UmfpackSolver02::sendSelf() - failed to send ID\n";
        return -1;
    }
    return 0;
}

int
UmfpackSolver02::recvSelf(int commitTag, Channel &theChannel,
                          FEM_ObjectBroker &theBroker)
{
    ID data(1);
    if (theChannel.recvID(0, commitTag, data) < 0) {
        opserr << "UmfpackSolver02::recvSelf() - failed to recv ID\n";
        return -1;
    }
    doDeterminant = (data(0) != 0);
    return 0;
}
