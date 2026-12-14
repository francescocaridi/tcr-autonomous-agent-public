"""D18: read-only file evidence for the Cycle 2 report erratum.

Prints sha256, size and mtime (UTC) for each path given on the command line.
No labels are read, no statistic is computed, and nothing is written.
"""
import sys
import os
import hashlib
from datetime import datetime, timezone

for p in sys.argv[1:]:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    st = os.stat(p)
    mt = datetime.fromtimestamp(st.st_mtime, tz=timezone.utc).isoformat()
    print(p)
    print("  sha256:", h.hexdigest())
    print("  size_bytes:", st.st_size)
    print("  mtime_utc:", mt)
