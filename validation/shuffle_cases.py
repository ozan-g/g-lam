"""Write a randomly permuted copy of a case file (int64 n + n records of w doubles)."""
import struct, sys
import numpy as np
src, dst, w = sys.argv[1], sys.argv[2], int(sys.argv[3])
d = open(src, "rb").read(); n = struct.unpack("<q", d[:8])[0]
a = np.frombuffer(d[8:], "<f8").reshape(n, w)[np.random.default_rng(5).permutation(n)]
open(dst, "wb").write(struct.pack("<q", n) + a.astype("<f8").tobytes())
