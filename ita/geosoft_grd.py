"""Reader for Geosoft binary grids (.grd, format v2): uncompressed (ES = 1, 2, 4, 8) or zlib block-compressed (ES + 1024).

Header (512 bytes): ES, SF, NE, NV, KX (int32); DE, DV, X0, Y0, ROT, ZBASE, ZMULT (float64).
Value = raw / ZMULT + ZBASE. SF (sign flag): 0 unsigned, 1 signed, 2 floating point, 3 colour (unsupported).
KX = 1: vectors are rows (elements along X); KX = -1: vectors are columns (elements along Y).
Compressed: at offset 512, identifier, type, number of blocks, vectors per block (int32), then the block offset table
(int64) and the block sizes (int32); each block = 16-byte header + zlib stream.
Dummies follow Geosoft: -1e32 (float), -2147483647 (int32), 4294967295 (uint32), -32767 (int16), 65535 (uint16),
-127 (int8), 255 (uint8).

Output convention: ``z`` has row 0 = NORTH (image order), float32; (x0, y0) is the SW node; nodes are cell centres.
Cross-checked node by node against ``harmonica.load_oasis_montaj_grid`` (see CROSSCHECK.md and tests/).
"""
import struct
import zlib

import numpy as np

_DTYPE = {(1, 0): 'u1', (1, 1): 'i1', (2, 0): '<u2', (2, 1): '<i2', (4, 0): '<u4', (4, 1): '<i4', (4, 2): '<f4', (8, 2): '<f8'}
_DUMMY = {'u1': 255, 'i1': -127, '<u2': 65535, '<i2': -32767, '<u4': 4294967295, '<i4': -2147483647}


def read_header(d):
    es, sf, ne, nv, kx = struct.unpack('<5i', d[:20])
    de, dv, x0, y0, rot, zb, zm = struct.unpack('<7d', d[20:76])
    return dict(es=es, sf=sf, ne=ne, nv=nv, kx=kx, de=de, dv=dv, x0=x0, y0=y0, rot=rot, zbase=zb, zmult=zm)


def read_grd(path):
    with open(path, 'rb') as f:
        d = f.read()
    h = read_header(d)
    es, sf, ne, nv, kx = h['es'], h['sf'], h['ne'], h['nv'], h['kx']
    comp = es > 1024
    esz = es - 1024 if comp else es
    if sf == 3:
        raise NotImplementedError('colour grids (SF = 3) are not supported')
    if h['rot'] != 0:
        raise NotImplementedError('rotated grids are not supported (ROT = %g)' % h['rot'])
    if kx not in (1, -1):
        raise ValueError('invalid KX = %d' % kx)
    # older float grids may carry SF = 1 with ES = 4/8; floats only exist at 4 and 8 bytes
    dtype = _DTYPE.get((esz, sf)) or {4: '<f4', 8: '<f8'}.get(esz)
    if dtype is None:
        raise ValueError('unsupported ES/SF = %d/%d' % (es, sf))
    if comp:
        _, _, nb, _ = struct.unpack('<4i', d[512:528])
        off = struct.unpack('<%dq' % nb, d[528:528 + 8 * nb])
        sz = struct.unpack('<%di' % nb, d[528 + 8 * nb:528 + 12 * nb])
        raw = b''.join(zlib.decompress(d[o + 16:o + s]) for o, s in zip(off, sz))
    else:
        raw = d[512:512 + ne * nv * esz]
    a = np.frombuffer(raw, dtype)[:ne * nv].reshape(nv, ne).astype(np.float64)   # row 0 = first vector (south / west)
    bad = (a <= -1e32) if dtype in ('<f4', '<f8') else (a == _DUMMY[dtype])
    a = a / h['zmult'] + h['zbase']
    a[bad] = np.nan
    if kx == 1:
        dx, dy = h['de'], h['dv']
    else:                                   # vectors are columns: transpose to (rows, cols); DE is the Y spacing
        a = a.T
        dx, dy = h['dv'], h['de']
    ny, nx = a.shape
    return dict(z=a[::-1].astype(np.float32), ne=ne, nv=nv, nx=nx, ny=ny, dx=dx, dy=dy, x0=h['x0'], y0=h['y0'],
                rot=h['rot'], kx=kx, es=es, sf=sf, comp=comp)   # z: row 0 = north


def write_grd(path, z_north_up, x0, y0, dx, dy, compress=True, kx=1, dtype='<f4', zbase=0.0, zmult=1.0, vectors_per_block=4):
    """Minimal Geosoft v2 writer (used by the tests). NaN -> dummy. z_north_up: row 0 = north."""
    a = np.asarray(z_north_up, np.float64)[::-1]           # row 0 = south
    if kx == -1:
        a = a.T                                            # vectors are columns
    nv, ne = a.shape
    dt = np.dtype(dtype)
    if dt.kind == 'f':
        raw = np.where(np.isfinite(a), (a - zbase) * zmult, -1e32).astype(dt)
        sf = 2
    else:
        dum = _DUMMY[dtype if dtype in _DUMMY else dt.str]
        raw = np.where(np.isfinite(a), np.rint((a - zbase) * zmult), dum).astype(dt)
        sf = 1 if dt.kind == 'i' else 0
    esz = dt.itemsize
    de, dv = (dx, dy) if kx == 1 else (dy, dx)
    hdr = struct.pack('<5i', esz + (1024 if compress else 0), sf, ne, nv, kx) + struct.pack('<7d', de, dv, x0, y0, 0.0, zbase, zmult)
    hdr = hdr.ljust(512, b'\0')
    if not compress:
        body = raw.tobytes()
    else:
        rows = [raw[i:i + vectors_per_block].tobytes() for i in range(0, nv, vectors_per_block)]
        blocks = [struct.pack('<4i', 0, 0, 0, 0) + zlib.compress(r) for r in rows]
        nb = len(blocks)
        start = 512 + 16 + 12 * nb
        offs, o = [], start
        for b in blocks:
            offs.append(o)
            o += len(b)
        body = struct.pack('<4i', 0, 1, nb, vectors_per_block) + struct.pack('<%dq' % nb, *offs) + \
            struct.pack('<%di' % nb, *[len(b) for b in blocks]) + b''.join(blocks)
    with open(path, 'wb') as f:
        f.write(hdr + body)
