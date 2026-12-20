//===----------------------------------------------------------------------===//
//
//        OpenSees - Open System for Earthquake Engineering Simulation
//
//===----------------------------------------------------------------------===//
//
// Description: SensitiveResponse template extending GenericResponse<T> with
// DDM response sensitivity forwarding (getResponseSensitivity).
//
// Written: Claudio M. Perez (March 2024), ported from OpenSees/xara.
//
#ifndef SensitiveResponse_h
#define SensitiveResponse_h

#include <GenericResponse.h>

template <typename T>
class SensitiveResponse : public GenericResponse<T>
{
public:
    using GenericResponse<T>::GenericResponse;

    int getResponseSensitivity(int gradNumber) override
    {
        return this->theObject.getResponseSensitivity(this->responseID, gradNumber, this->myInfo);
    }
};

#endif
