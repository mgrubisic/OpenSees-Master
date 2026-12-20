#pragma once

#include <TotalLagrangianHex.hpp>

class TotalLagrangianFD20NodeBrick
  : public OpenSeesTLHex::TotalLagrangianHex<20, 3, ELE_TAG_TotalLagrangianFD20NodeBrick> {
  public:
    TotalLagrangianFD20NodeBrick();
    TotalLagrangianFD20NodeBrick(int tag,
                                 const std::array<int, 20> &nodes,
                                 NDMaterial &theMaterial,
                                 double b1 = 0.0, double b2 = 0.0, double b3 = 0.0);
    ~TotalLagrangianFD20NodeBrick() override = default;

    const char *getClassType() const override { return "TotalLagrangianFD20NodeBrick"; }
};
