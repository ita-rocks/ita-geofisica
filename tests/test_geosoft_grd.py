"""Geosoft GRD reader: round trip and node-by-node agreement with harmonica.load_oasis_montaj_grid."""
import numpy as np
import pytest

from ita.geosoft_grd import read_grd, write_grd

CASES = [dict(compress=True, kx=1, dtype='<f4'), dict(compress=False, kx=1, dtype='<f4'), dict(compress=True, kx=-1, dtype='<f4'),
         dict(compress=False, kx=1, dtype='<f8'), dict(compress=True, kx=1, dtype='<i2', zbase=-500.0, zmult=10.0),
         dict(compress=False, kx=-1, dtype='<i4', zbase=100.0, zmult=1000.0)]


def _grid(ny=37, nx=53, seed=0):
    rng = np.random.default_rng(seed)
    z = rng.normal(0, 200, (ny, nx)).round(1)
    z[:3, :5] = np.nan                        # dummy block in the NW corner
    z[-1, -1] = np.nan
    return z


@pytest.mark.parametrize('kw', CASES)
def test_roundtrip_and_orientation(tmp_path, kw):
    z = _grid(); f = str(tmp_path / 'g.grd')
    write_grd(f, z, 183200.0, 7648500.0, 100.0, 125.0, **kw)
    g = read_grd(f)
    assert g['z'].shape == z.shape and (g['dx'], g['dy']) == (100.0, 125.0) and (g['x0'], g['y0']) == (183200.0, 7648500.0)
    assert np.array_equal(np.isnan(g['z']), np.isnan(z))
    tol = 0.5 / kw.get('zmult', 1.0) + 1e-3
    assert np.nanmax(np.abs(g['z'] - z)) <= tol
    assert np.isnan(g['z'][0, 0])             # row 0 is north: the NW dummy block stays at the top-left


@pytest.mark.parametrize('kw', CASES)
def test_against_harmonica(tmp_path, kw):
    hm = pytest.importorskip('harmonica')
    z = _grid(seed=3); f = str(tmp_path / 'g.grd')
    write_grd(f, z, 183200.0, 7648500.0, 100.0, 125.0, **kw)
    g = read_grd(f); h = hm.load_oasis_montaj_grid(f)
    hv = h.values[::-1]                       # harmonica: northing ascending
    assert hv.shape == g['z'].shape
    assert np.array_equal(np.isnan(hv), np.isnan(g['z']))
    assert np.nanmax(np.abs(hv - g['z'])) <= 1e-4 * max(1.0, np.nanmax(np.abs(hv)))
    assert float(h.easting[0]) == g['x0'] and float(h.northing[0]) == g['y0']
    assert float(h.easting[1] - h.easting[0]) == g['dx'] and float(h.northing[1] - h.northing[0]) == g['dy']


def test_rotated_grid_is_refused(tmp_path):
    import struct
    f = tmp_path / 'r.grd'; write_grd(str(f), _grid(), 0.0, 0.0, 10.0, 10.0, compress=False)
    b = bytearray(f.read_bytes()); b[52:60] = struct.pack('<d', 30.0); f.write_bytes(bytes(b))
    with pytest.raises(NotImplementedError):
        read_grd(str(f))
