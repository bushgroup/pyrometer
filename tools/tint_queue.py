"""Renamed: `tools/flight_queue.py`. This shim warns and runs it.

    uv run tools/flight_queue.py <file> [more ...] --out summary.csv ...

Same arguments, same output, same exit status (lab record, task 255).
"""

import os
import sys
import warnings

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from flight_queue import main                                   # noqa: E402

if __name__ == "__main__":
    warnings.warn("tools/tint_queue.py is deprecated: use "
                  "tools/flight_queue.py", DeprecationWarning)
    sys.exit(main())
