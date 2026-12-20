#==============================================================================
#
#        OpenSees -- Open System For Earthquake Engineering Simulation
#                Pacific Earthquake Engineering Research Center
#
#==============================================================================

target_sources(OPS_Element
  PRIVATE
    BasicFrame3d.cpp
    MixedFrame3d.cpp
    PrismFrame3d.cpp
    OpenSeesFrameCommands.cpp
  PUBLIC
    BasicFrame3d.h
    FiniteElement.h
    FiniteElement.tpp
    MixedFrame3d.h
    PrismFrame3d.h
    Shape.h
    ShearFrame3d.h
    ShearFrame3d.tpp
    for_int.tpp
    Exact/ExactFrame3d.h
    Exact/ExactFrame3d.tpp
    Exact/ExactInterpolation.h
    Force/ForceFrame3d.h
    Force/ForceFrame3d.tpp
    Force/ForceInterpolation.h
)

target_include_directories(OPS_Element PUBLIC
  ${CMAKE_CURRENT_LIST_DIR}
  ${CMAKE_CURRENT_LIST_DIR}/Exact
  ${CMAKE_CURRENT_LIST_DIR}/Force
  ${CMAKE_CURRENT_LIST_DIR}/../Loads
  ${CMAKE_CURRENT_LIST_DIR}/../../interpolate
  ${CMAKE_CURRENT_LIST_DIR}/../../coordTransformation/Frame
  ${CMAKE_CURRENT_LIST_DIR}/../../coordTransformation/Frame/Isometry
  ${CMAKE_CURRENT_LIST_DIR}/../../
)
