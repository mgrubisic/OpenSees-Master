# openseespy-grit

OpenSeesPy izgrađen iz forka https://github.com/mgrubisic/OpenSees-Master
(`OPS_VERSION` = `3.8.5-grit`). Wheelovi za Windows (x86_64) i Linux
(manylinux_2_28, x86_64), Python 3.11 – 3.15.

```python
import openseespy.opensees as ops
ops.wipe()
```

Paket koristi isti uvozni naziv (`openseespy`) kao službeni paket `openseespy`,
pa ih ne treba instalirati u isto okruženje.

Licenca: vidi `COPYRIGHT` (OpenSees, The Regents of the University of California).
