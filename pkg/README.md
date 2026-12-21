# openseespy-grit

**Documentation: [opensees.grit.hr](https://opensees.grit.hr)**

| | |
|---|---|
| Build date | @BUILD_DATE@ |
| Package version | @VERSION@ |
| `OPS_VERSION` | `@OPS_VERSION@` |
| Source code | https://github.com/mgrubisic/OpenSees-Master |

OpenSeesPy built from the fork https://github.com/mgrubisic/OpenSees-Master.
Wheels are provided for Windows (x86_64) and Linux (manylinux_2_28, x86_64),
Python 3.11 to 3.15.

## Installation

```
pip install openseespy-grit
```

## Usage

```python
import openseespy
import openseespy.opensees as ops
from openseespy.units.kN_m import m, cm, mm, kN, MPa, GPa, t, s, g
from openseespy.solvers import (
    analyze_load_control,
    analyze_displacement_control,
    analyze_transient,
    analyze_arc_length,
)

print(openseespy.__version__, openseespy.__build_date__)
ops.wipe()
```

This package uses the same import name (`openseespy`) as the official
`openseespy` package, so the two should not be installed in the same environment.

## License

See `COPYRIGHT` (OpenSees, The Regents of the University of California).
