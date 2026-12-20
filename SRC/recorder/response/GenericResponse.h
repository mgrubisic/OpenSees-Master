//===----------------------------------------------------------------------===//
//
//        OpenSees - Open System for Earthquake Engineering Simulation
//
//===----------------------------------------------------------------------===//
//
// Description: GenericResponse template creating Response objects for any
// class implementing getResponse(int responseID, Information &info).
//
// Written: Claudio M. Perez (March 2024), ported from OpenSees/xara.
//
#ifndef GenericResponse_h
#define GenericResponse_h

#include <Response.h>

class ID;
class Vector;
class Matrix;

template <typename T>
class GenericResponse : public Response
{
public:
    GenericResponse(T &obj, int id)                    : Response(),    theObject(obj), responseID(id) {}
    GenericResponse(T &obj, int id, int val)           : Response(val), theObject(obj), responseID(id) {}
    GenericResponse(T &obj, int id, double val)        : Response(val), theObject(obj), responseID(id) {}
    GenericResponse(T &obj, int id, const ID &val)     : Response(val), theObject(obj), responseID(id) {}
    GenericResponse(T &obj, int id, const Vector &val) : Response(val), theObject(obj), responseID(id) {}
    GenericResponse(T &obj, int id, const Matrix &val) : Response(val), theObject(obj), responseID(id) {}

    GenericResponse(T *obj, int id)                    : Response(),    theObject(*obj), responseID(id) {}
    GenericResponse(T *obj, int id, int val)           : Response(val), theObject(*obj), responseID(id) {}
    GenericResponse(T *obj, int id, double val)        : Response(val), theObject(*obj), responseID(id) {}
    GenericResponse(T *obj, int id, const ID &val)     : Response(val), theObject(*obj), responseID(id) {}
    GenericResponse(T *obj, int id, const Vector &val) : Response(val), theObject(*obj), responseID(id) {}
    GenericResponse(T *obj, int id, const Matrix &val) : Response(val), theObject(*obj), responseID(id) {}

    ~GenericResponse() override = default;

    int getResponse(void) override
    {
        return theObject.getResponse(responseID, myInfo);
    }

protected:
    T &theObject;
    const int responseID;
};

#endif
