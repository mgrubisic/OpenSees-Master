"""CLI inspection utility: ``python -m openseespy.units [system]``."""
import sys
from .units import get_system, list_systems


def main() -> None:
    if len(sys.argv) < 2:
        print("Available openseespy.units systems:")
        for name, desc in list_systems().items():
            print(f"  {name:10s} : {desc}")
        return

    name = sys.argv[1]
    u = get_system(name)
    print(f"System '{u.name}': {u.description}")
    print(f"  Base: L0 = {u.length_m} m, F0 = {u.force_N} N, T0 = {u.time_s} s, M0 = {u.BASE_MASS_KG} kg")
    for key in ("mm", "cm", "m", "N", "kN", "MN", "Pa", "kPa", "MPa", "GPa", "kg", "t", "kg_m3", "kN_m3", "s", "g"):
        print(f"  {key:8s} = {u[key]:.10g}")


if __name__ == "__main__":
    main()
