#==============================================================================
#
#        OpenSees -- Open System For Earthquake Engineering Simulation
#                Pacific Earthquake Engineering Research Center
#
#==============================================================================
target_sources(OPS_Element
    PRIVATE
        GaussNURBS.cpp
        Plane/GaussTriangle.cpp
    PUBLIC
        GaussLegendre1D.hpp
        GaussLobatto1D.hpp
        GaussQuadratureND.hpp
        GaussNURBS.h
        Plane/GaussTriangle.h
        Plane/LegendreFixedQuadrilateral.h
        Frame/FrameQuadrature.hpp
)

target_include_directories(OPS_Element PUBLIC
    ${CMAKE_CURRENT_LIST_DIR}
    ${CMAKE_CURRENT_LIST_DIR}/..
)
