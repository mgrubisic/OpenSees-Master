#pragma once

#include <TotalLagrangianHex.hpp>

class TotalLagrangianFD8NodeBrick
  : public OpenSeesTLHex::TotalLagrangianHex<8, 2, ELE_TAG_TotalLagrangianFD8NodeBrick> {
  public:
    TotalLagrangianFD8NodeBrick();
    TotalLagrangianFD8NodeBrick(int tag,
                                int n1, int n2, int n3, int n4,
                                int n5, int n6, int n7, int n8,
                                NDMaterial &theMaterial,
                                double b1 = 0.0, double b2 = 0.0, double b3 = 0.0);
    ~TotalLagrangianFD8NodeBrick() override = default;

    const char *getClassType() const override { return "TotalLagrangianFD8NodeBrick"; }
};
