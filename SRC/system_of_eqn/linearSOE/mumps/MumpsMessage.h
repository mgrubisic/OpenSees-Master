#pragma once

#include <OPS_Stream.h>
#include "MumpsOptions.h"

static inline void 
WriteMumpsMessage(OPS_Stream& s, 
                  const DMUMPS_STRUC_C &id, 
                  const MumpsUserOptions& options)
{

  int info  = id.infog[0];
  int info2 = id.infog[1];

  s << " Error " << info << " returned in substitution dmumps\n";
  switch(info) {
  case -2:
    s << "nz " << info2 << " out of range\n";
    break;
  case -5:
    s << " out of memory allocation error\n";
    break;
  case -6:  
    s << " Matrix is singular; check model\n";
    break;
  case -7:
    s << " out of memory allocation error\n";
    break;
  case -8:
    s << "Work array too small. Increase ICNTL14; "
      << "current value is " << id.icntl[13]
      << "\n";
    break;
  case -9:
    s << "Work array too small; use -ICNTL14 option, the default is -ICNTL 20 make 20 larger\n";
    break;
  case -10:  
    s << " cause: Matrix is Singular Numerically\n";
    break;
  case -13:
    s << " out of memory wanted " << info2 << " (if < 0 mult absolute by 1 million)\n";
    break;
  default:
    s << " mumps returned infog[0] and infog[1] error codes: " << info << " and " << info2;
  }
}