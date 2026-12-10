"""CLI launcher: ``python -m opensees_stko.edp_monitor [suite_dir]``."""
import os
import sys

if len(sys.argv) > 1 and os.path.isdir(sys.argv[1]):
    os.chdir(sys.argv[1])

from .STKOEdpMonitorMain import run

if __name__ == "__main__":
    run()
