//===----------------------------------------------------------------------===//
//
//                                   xara
//                             https://xara.dev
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
// Description: Standardized bitmask enum of material parameter identifiers
// for DDM sensitivity and parameter updating across nD materials.
//
// Ported from OpenSees/xara into OpenSees-Master.
//
#ifndef MaterialParameters_h
#define MaterialParameters_h

enum class MaterialParameters : int {
    Density         = 1 << 0,  // rho
    YoungModulus    = 1 << 1,  // E
    PoissonRatio    = 1 << 2,  // nu
    ShearModulus    = 1 << 3,  // G
    BulkModulus     = 1 << 4,  // K

    YieldStress     = 1 << 10, // Fy
    HardenLinearIso = 1 << 11, // Hiso
    HardenLinearKin = 1 << 12, // Hkin

    CapXo           = 1 << 13, // initial hydrostatic intercept
    CapPo           = 1 << 14, // tensile cutoff in stress-trace units
    CapD            = 1 << 15,
    CapW            = 1 << 16,
    CapR            = 1 << 17,
    CapLambda       = 1 << 18, // failure-envelope amplitude (gamma)
    CapTheta        = 1 << 19,
    CapBeta         = 1 << 20,
    CapAlpha        = 1 << 21,
    CapTolerance    = 1 << 22,
    CapIsModified   = 1 << 23  // read-only flag for cap formulation
};

#endif
