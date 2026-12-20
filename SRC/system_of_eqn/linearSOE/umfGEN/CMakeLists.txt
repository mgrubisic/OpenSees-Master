#==============================================================================
# 
#        OpenSees -- Open System For Earthquake Engineering Simulation
#                Pacific Earthquake Engineering Research Center
#
#==============================================================================
target_sources(OPS_SysOfEqn
    PRIVATE
        UmfpackGenLinSOE.cpp
        UmfpackGenLinSolver.cpp
        SparseGenCSC.cpp
        UmfpackSolver02.cpp

    PUBLIC
        UmfpackGenLinSOE.h
        UmfpackGenLinSolver.h
        SparseGenCSC.h
        UmfpackSolver02.h

)

target_include_directories(OPS_SysOfEqn PUBLIC ${CMAKE_CURRENT_LIST_DIR})

