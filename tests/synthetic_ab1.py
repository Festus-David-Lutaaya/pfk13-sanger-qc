"""Write small synthetic ABIF (.ab1) Sanger traces for testing.

The traces contain only the tags the pipeline reads (PBAS2, PCON2, PLOC2,
FWO_1, DATA9-12, plus a sample name). They are generated from the bundled
reference, so no real sample data is needed.
"""
import struct

import numpy as np

SPACING = 12          # scans between peaks
SIGMA = 2.2           # peak width (scans)
HEIGHT = 1000.0       # primary peak height
ORDER = "GATC"        # dye order, as on ABI 3730 / BigDye v3.1


def _entry(name, number, elemtype, elemsize, data):
    return dict(name=name.encode(), number=number, elemtype=elemtype,
                elemsize=elemsize, n=len(data) // elemsize, data=data)


def make_trace(seq, qual, mixed=None, noise=0.03, seed=0):
    """Return (calls, qual, ploc, channels) for a base sequence.

    mixed: {read_index: (secondary_base, ratio)} adds a secondary peak."""
    rng = np.random.default_rng(seed)
    mixed = mixed or {}
    n = len(seq)
    ploc = np.arange(n) * SPACING + 20
    length = int(ploc[-1] + 30)
    x = np.arange(length)
    chans = {b: rng.uniform(0, noise * HEIGHT, length) for b in ORDER}
    for i, b in enumerate(seq):
        peak = np.exp(-0.5 * ((x - ploc[i]) / SIGMA) ** 2)
        chans[b] += HEIGHT * peak
        if i in mixed:
            sb, r = mixed[i]
            chans[sb] += HEIGHT * r * peak
    return seq, np.asarray(qual, dtype=int), ploc, chans


def write_ab1(path, calls, qual, ploc, chans, sample_name="synthetic"):
    entries = []
    for i, b in enumerate(ORDER):
        d = np.clip(np.round(chans[b]), 0, 32767).astype(">i2").tobytes()
        entries.append(_entry("DATA", 9 + i, 4, 2, d))
    entries.append(_entry("FWO_", 1, 2, 1, ORDER.encode()))
    entries.append(_entry("PBAS", 1, 2, 1, calls.encode()))
    entries.append(_entry("PBAS", 2, 2, 1, calls.encode()))
    entries.append(_entry("PCON", 1, 2, 1, bytes(int(q) for q in qual)))
    entries.append(_entry("PCON", 2, 2, 1, bytes(int(q) for q in qual)))
    entries.append(_entry("PLOC", 1, 4, 2, np.asarray(ploc, ">i2").tobytes()))
    entries.append(_entry("PLOC", 2, 4, 2, np.asarray(ploc, ">i2").tobytes()))
    sn = sample_name.encode()
    entries.append(_entry("SMPL", 1, 18, 1, bytes([len(sn)]) + sn))

    # layout: 128-byte header, then data blocks, then the directory
    body = b""
    offset = 128
    for e in entries:
        if len(e["data"]) > 4:
            e["offset"] = offset + len(body)
            body += e["data"]
    dir_offset = offset + len(body)
    directory = b""
    for e in entries:
        size = len(e["data"])
        if size > 4:
            off = struct.pack(">i", e["offset"])
        else:
            off = e["data"].ljust(4, b"\0")
        directory += struct.pack(">4sihhii", e["name"], e["number"], e["elemtype"],
                                 e["elemsize"], e["n"], size) + off + struct.pack(">i", 0)
    header = b"ABIF" + struct.pack(">h", 101) + struct.pack(
        ">4sihhiiii", b"tdir", 1, 1023, 28, len(entries), len(directory), dir_offset, 0)
    header = header.ljust(128, b"\0")
    with open(path, "wb") as fh:
        fh.write(header + body + directory)
