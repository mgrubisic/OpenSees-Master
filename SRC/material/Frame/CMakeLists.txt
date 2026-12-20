#==============================================================================
#
#        OpenSees -- Open System For Earthquake Engineering Simulation
#                Pacific Earthquake Engineering Research Center
#
#==============================================================================

target_sources(OPS_Material
  PRIVATE
    ElasticLinearFrameSection3d.cpp
    FrameFiberSection3d.cpp
    FrameSectionAdapter.cpp
    OpenSeesFrameSectionCommands.cpp
  PUBLIC
    FrameSection.h
    FrameSection.tpp
    ElasticLinearFrameSection3d.h
    FrameFiberSection3d.h
    FrameSectionAdapter.h
)

target_include_directories(OPS_Material PUBLIC ${CMAKE_CURRENT_LIST_DIR})
target_include_directories(OPS_Element PUBLIC ${CMAKE_CURRENT_LIST_DIR})
