"""Write the first k records of a case or reference file (int64 n header + doubles)."""
import struct, sys
import numpy as np
src, dst, width, k = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
with open(src, "rb") as f:
    (n,) = struct.unpack("<q", f.read(8)); d = np.frombuffer(f.read(), dtype="<f8").reshape(n, width)
with open(dst, "wb") as f:
    f.write(struct.pack("<q", min(k, n))); f.write(d[:k].tobytes())
