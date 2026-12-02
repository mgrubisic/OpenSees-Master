# openseespy-grit

**Dokumentacija: [opensees.grit.hr](https://opensees.grit.hr)**

| | |
|---|---|
| Datum builda | @BUILD_DATE@ |
| Verzija paketa | @VERSION@ |
| `OPS_VERSION` | `3.8.5-grit` |
| Izvorni kod | https://github.com/mgrubisic/OpenSees-Master |

OpenSeesPy izgrađen iz forka https://github.com/mgrubisic/OpenSees-Master.
Wheelovi za Windows (x86_64) i Linux (manylinux_2_28, x86_64), Python 3.11 – 3.15.

```python
import openseespy
import openseespy.opensees as ops

print(openseespy.__version__, openseespy.__build_date__)
ops.wipe()
```

Paket koristi isti uvozni naziv (`openseespy`) kao službeni paket `openseespy`,
pa ih ne treba instalirati u isto okruženje.

Licenca: vidi `COPYRIGHT` (OpenSees, The Regents of the University of California).
