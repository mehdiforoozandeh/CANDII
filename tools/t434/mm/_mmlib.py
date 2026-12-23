# (Written by Claude for Max 2026-12-01)
"""Import line calib's mmlib (scripts/mmlib, a sibling of this package), unchanged. It is owned by line calib; this
package only calls it."""
import os
import sys

try:
    import tools.t434.mmlib  # noqa: F401
except ImportError:  # the package's parent folder (scripts/) is not on sys.path
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    import tools.t434.mmlib  # noqa: F401

from tools.t434.mmlib import formula as F  # noqa: E402,F401
from tools.t434.mmlib import mixture as M  # noqa: E402,F401
from tools.t434.mmlib import score as S  # noqa: E402,F401
