"""Make rcs_stats and rcs_perts importable from the parent directory."""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
