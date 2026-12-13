#!/usr/bin/env python3
"""
ita.mag · implementação de referência do pipeline magnético/gama da Itá.

Faz, sobre um XYZ/CSV de aerolevantamento (formato GeoSGB/Geosoft ou CSV):

  1. leitura em fluxo (duas passagens) com mapeamento de canais;
  2. reprojeção para SIRGAS 2000 / UTM 23S (Krüger, 6ª ordem; SAD-69 por
     translação geocêntrica do IBGE, R.PR 01/2005);
  3. remoção do campo de referência IGRF-14/DGRF na data e altura de cada ponto
     (via ppigrf), com diagnóstico "IGRF do arquivo − IGRF-14";
  4. grade por média em célula + preenchimento por curvatura mínima com tensão
     (SOR em 9 cores), máscara por distância ao dado;
  5. FFT 2D (extensão espelhada + taper cosseno): ∂x, ∂y, ∂z, gradiente
     horizontal total, ASA 3D, tilt calculada sobre a ASA, continuação ascendente;
  6. saídas: GeoTIFF (EPSG:31983, se tifffile estiver instalado), grades ESRI
     ASCII (.asc), lineage.json com SHA-256 do arquivo de entrada e parâmetros.
  7. opcional: separação das linhas de voo, nivelamento por linhas de controle
     (DC ou DC + inclinação, CGLS), micronivelamento direcional, NSS a partir do
     tensor gradiente por FFT, deconvolução de Euler em janelas e sutura de duas
     grades (DC + plano, mistura com pesos de borda, camada de incerteza da sutura).

Uso:
  python -m ita.mag synth --out prisma.xyz           # gera o XYZ sintético de teste
  python -m ita.mag process prisma.xyz --cell 100 --out saida/
  python -m ita.mag process bruto.xyz --level dc --micro --euler-si 1 --out saida/
  python -m ita.mag stitch A.xyz B.xyz --out sutura/  # A é a referência
  python -m ita.mag selftest                          # roda as verificações
  pytest tests/                                       # mesmas verificações via pytest

Dependências: numpy; scipy (opcional, não obrigatório); ppigrf (para IGRF);
pyproj (opcional, só para validar a reprojeção); tifffile (opcional, GeoTIFF).
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import math
import os
import re
import sys
import time

import numpy as np

D2R = math.pi / 180.0

# --------------------------------------------------------------------------- geodésia
ELL = {"GRS80": (6378137.0, 1 / 298.257222101), "GRS67": (6378160.0, 1 / 298.25)}


def _tm_coefs(a, f):
    n = f / (2 - f)
    n2, n3, n4, n5, n6 = n**2, n**3, n**4, n**5, n**6
    A = a / (1 + n) * (1 + n2 / 4 + n4 / 64 + n6 / 256)
    al = [0, n / 2 - 2 * n2 / 3 + 5 * n3 / 16 + 41 * n4 / 180 - 127 * n5 / 288 + 7891 * n6 / 37800,
          13 * n2 / 48 - 3 * n3 / 5 + 557 * n4 / 1440 + 281 * n5 / 630 - 1983433 * n6 / 1935360,
          61 * n3 / 240 - 103 * n4 / 140 + 15061 * n5 / 26880 + 167603 * n6 / 181440,
          49561 * n4 / 161280 - 179 * n5 / 168 + 6601661 * n6 / 7257600,
          34729 * n5 / 80640 - 3418889 * n6 / 1995840, 212378941 * n6 / 319334400]
    be = [0, n / 2 - 2 * n2 / 3 + 37 * n3 / 96 - n4 / 360 - 81 * n5 / 512 + 96199 * n6 / 604800,
          n2 / 48 + n3 / 15 - 437 * n4 / 1440 + 46 * n5 / 105 - 1118711 * n6 / 3870720,
          17 * n3 / 480 - 37 * n4 / 840 - 209 * n5 / 4480 + 5569 * n6 / 90720,
          4397 * n4 / 161280 - 11 * n5 / 504 - 830251 * n6 / 7257600,
          4583 * n5 / 161280 - 108847 * n6 / 3991680, 20648693 * n6 / 638668800]
    de = [0, 2 * n - 2 * n2 / 3 - 2 * n3 + 116 * n4 / 45 + 26 * n5 / 45 - 2854 * n6 / 675,
          7 * n2 / 3 - 8 * n3 / 5 - 227 * n4 / 45 + 2704 * n5 / 315 + 2323 * n6 / 945,
          56 * n3 / 15 - 136 * n4 / 35 - 1262 * n5 / 105 + 73814 * n6 / 2835,
          4279 * n4 / 630 - 332 * n5 / 35 - 399572 * n6 / 14175,
          4174 * n5 / 315 - 144838 * n6 / 6237, 601676 * n6 / 22275]
    return A, al, be, de, 2 * math.sqrt(n) / (1 + n)


def tm_fwd(lat, lon, lon0, ell="GRS80", k0=0.9996, E0=5e5, N0=1e7):
    """lat/lon (graus, arrays) → E, N (m). Mercator transversa por série de Krüger."""
    A, al, _, _, e = _tm_coefs(*ELL[ell])
    phi = np.radians(lat)
    dl = np.radians(np.asarray(lon) - lon0)
    s = np.sin(phi)
    t = np.sinh(np.arctanh(s) - e * np.arctanh(e * s))
    xi1 = np.arctan2(t, np.cos(dl))
    eta1 = np.arctanh(np.sin(dl) / np.sqrt(1 + t * t))
    xi, eta = xi1.copy(), eta1.copy()
    for j in range(1, 7):
        xi = xi + al[j] * np.sin(2 * j * xi1) * np.cosh(2 * j * eta1)
        eta = eta + al[j] * np.cos(2 * j * xi1) * np.sinh(2 * j * eta1)
    return E0 + k0 * A * eta, N0 + k0 * A * xi


def tm_inv(E, N, lon0, ell="GRS80", k0=0.9996, E0=5e5, N0=1e7):
    A, _, be, de, _ = _tm_coefs(*ELL[ell])
    xi = (np.asarray(N, float) - N0) / (k0 * A)
    eta = (np.asarray(E, float) - E0) / (k0 * A)
    xi1, eta1 = xi.copy(), eta.copy()
    for j in range(1, 7):
        xi1 = xi1 - be[j] * np.sin(2 * j * xi) * np.cosh(2 * j * eta)
        eta1 = eta1 - be[j] * np.cos(2 * j * xi) * np.sinh(2 * j * eta)
    chi = np.arcsin(np.sin(xi1) / np.cosh(eta1))
    phi = chi.copy()
    for j in range(1, 7):
        phi = phi + de[j] * np.sin(2 * j * chi)
    return np.degrees(phi), lon0 + np.degrees(np.arctan2(np.sinh(eta1), np.cos(xi1)))


def ll2utm(lat, lon, zone=23):
    return tm_fwd(lat, lon, zone * 6 - 183)


def utm2ll(E, N, zone=23):
    return tm_inv(E, N, zone * 6 - 183)


def _geod2ecef(lat, lon, h, ell):
    a, f = ELL[ell]
    e2 = f * (2 - f)
    p, l = np.radians(lat), np.radians(lon)
    Nn = a / np.sqrt(1 - e2 * np.sin(p) ** 2)
    return (Nn + h) * np.cos(p) * np.cos(l), (Nn + h) * np.cos(p) * np.sin(l), (Nn * (1 - e2) + h) * np.sin(p)


def _ecef2geod(x, y, z, ell):
    a, f = ELL[ell]
    e2 = f * (2 - f)
    lon = np.arctan2(y, x)
    p = np.hypot(x, y)
    lat = np.arctan2(z, p * (1 - e2))
    for _ in range(6):
        Nn = a / np.sqrt(1 - e2 * np.sin(lat) ** 2)
        h = p / np.cos(lat) - Nn
        lat = np.arctan2(z, p * (1 - e2 * Nn / (Nn + h)))
    return np.degrees(lat), np.degrees(lon)


SAD69_SIRGAS = (-67.35, 3.88, -38.22)  # IBGE R.PR 01/2005 (realização Doppler/GPS)


def sad69_to_sirgas(lat, lon):
    x, y, z = _geod2ecef(lat, lon, 0.0, "GRS67")
    return _ecef2geod(x + SAD69_SIRGAS[0], y + SAD69_SIRGAS[1], z + SAD69_SIRGAS[2], "GRS80")


CRS = {
    "ll-sirgas": lambda a, b: (b, a),
    "ll-sad69": lambda a, b: sad69_to_sirgas(b, a),
    "utm23-sirgas": lambda a, b: utm2ll(a, b, 23),
    "utm22-sirgas": lambda a, b: utm2ll(a, b, 22),
    "utm23-sad69": lambda a, b: sad69_to_sirgas(*tm_inv(a, b, -45, "GRS67")),
    "utm22-sad69": lambda a, b: sad69_to_sirgas(*tm_inv(a, b, -51, "GRS67")),
}

# --------------------------------------------------------------------------- IGRF


def igrf_F(lat, lon, h_km, t_dec):
    """Intensidade total IGRF-14 (nT) por ponto, via ppigrf (coordenadas geodésicas)."""
    try:
        import ppigrf
    except ImportError as e:  # pragma: no cover
        raise SystemExit("ppigrf não instalado: pip install ppigrf (ou use --mode file)") from e
    lat, lon, h_km, t_dec = map(np.atleast_1d, (lat, lon, h_km, t_dec))
    out = np.empty(lat.shape, float)
    # agrupa por época (dia) para vetorizar
    keys = np.round(t_dec, 4)
    for k in np.unique(keys):
        sel = keys == k
        y = int(k)
        date = dt.datetime(y, 1, 1) + dt.timedelta(days=(k - y) * ((dt.datetime(y + 1, 1, 1) - dt.datetime(y, 1, 1)).days))
        Be, Bn, Bu = ppigrf.igrf(lon[sel], lat[sel], h_km[sel], date)
        Be, Bn, Bu = (np.ravel(np.asarray(v)) for v in (Be, Bn, Bu))
        out[sel] = np.sqrt(Be**2 + Bn**2 + Bu**2)
    return out


def igrf_ID(lat, lon, h_km, t_dec):
    """Inclinação e declinação (graus) do IGRF-14 num ponto (para o tensor/NSS)."""
    import ppigrf
    y = int(t_dec)
    date = dt.datetime(y, 1, 1) + dt.timedelta(days=(t_dec - y) * 365.25)
    Be, Bn, Bu = (float(np.ravel(np.asarray(v))[0]) for v in ppigrf.igrf(lon, lat, h_km, date))
    return math.degrees(math.atan2(-Bu, math.hypot(Be, Bn))), math.degrees(math.atan2(Be, Bn))


def igrf_lattice_F(lat, lon, h_km, t_dec, step=0.02):
    """IGRF numa grade de 0,02°, 2 alturas e as épocas extremas (linear em t)."""
    la0, la1, lo0, lo1 = lat.min() - step, lat.max() + step, lon.min() - step, lon.max() + step
    ny = max(2, int(math.ceil((la1 - la0) / step)) + 1)
    nx = max(2, int(math.ceil((lo1 - lo0) / step)) + 1)
    gla = la0 + np.arange(ny) * (la1 - la0) / (ny - 1)
    glo = lo0 + np.arange(nx) * (lo1 - lo0) / (nx - 1)
    h0, h1 = float(h_km.min()), float(h_km.max())
    if h1 < h0 + 0.05:
        h1 = h0 + 0.5
    t0, t1 = float(t_dec.min()), float(t_dec.max())
    ts = [t0] + [e for e in range(int(math.ceil(t0 / 5) * 5), int(math.ceil(t1)) + 1, 5) if t0 < e < t1] + [t1 if t1 > t0 else t0 + 0.01]
    LA, LO = np.meshgrid(gla, glo, indexing="ij")
    F = np.empty((len(ts), 2, ny, nx))
    for it, t in enumerate(ts):
        for ih, hh in enumerate((h0, h1)):
            F[it, ih] = igrf_F(LA.ravel(), LO.ravel(), np.full(LA.size, hh), np.full(LA.size, t)).reshape(ny, nx)
    fj = np.clip((lat - la0) / (gla[1] - gla[0]), 0, ny - 1.000001)
    fi = np.clip((lon - lo0) / (glo[1] - glo[0]), 0, nx - 1.000001)
    j, i = fj.astype(int), fi.astype(int)
    fj, fi = fj - j, fi - i
    wh = np.clip((h_km - h0) / (h1 - h0), -2, 3)
    k = np.zeros(lat.shape, int)
    for q in range(len(ts) - 2):
        k = np.where(t_dec > ts[q + 1], q + 1, k)
    tsa = np.array(ts)
    wt = np.clip((t_dec - tsa[k]) / (tsa[k + 1] - tsa[k]), 0, 1)

    def bil(A):
        return (A[..., j, i] * (1 - fi) + A[..., j, i + 1] * fi) * (1 - fj) + (A[..., j + 1, i] * (1 - fi) + A[..., j + 1, i + 1] * fi) * fj

    Bv = bil(F)  # (nt, 2, n)
    n = np.arange(lat.size)
    v0 = Bv[k, 0, n] + wh * (Bv[k, 1, n] - Bv[k, 0, n])
    v1 = Bv[k + 1, 0, n] + wh * (Bv[k + 1, 1, n] - Bv[k + 1, 0, n])
    return v0 + wt * (v1 - v0)


def dec_year(s):
    s = str(s).strip()
    m = re.match(r"^(\d{4})[/\-.](\d{1,2})[/\-.](\d{1,2})$", s) or None
    if m:
        y, mo, d = map(int, m.groups())
    else:
        m = re.match(r"^(\d{1,2})[/\-.](\d{1,2})[/\-.](\d{4})$", s)
        if m:
            d, mo, y = map(int, m.groups())
        else:
            m = re.match(r"^(\d{4})(\d{2})(\d{2})$", s)
            if m:
                y, mo, d = map(int, m.groups())
            else:
                try:
                    v = float(s)
                    return v if 1900 < v < 2100 else math.nan
                except ValueError:
                    return math.nan
    t0 = dt.datetime(y, 1, 1)
    return y + (dt.datetime(y, mo, d) - t0).total_seconds() / (dt.datetime(y + 1, 1, 1) - t0).total_seconds()

# --------------------------------------------------------------------------- leitura


CH = {
    "x": r"^(x|east|easting|utme|utm_e|x_utm|xutm|e|este|coordx|x_m)$", "y": r"^(y|north|northing|utmn|utm_n|y_utm|yutm|n|norte|coordy|y_m)$",
    "lon": r"^(long|lon|longitude|long_wgs84|lon_wgs84|longwgs|long_sirgas|longsirgas|x_long)$", "lat": r"^(lat|latitude|lat_wgs84|latwgs|lat_sirgas|latsirgas|y_lat)$",
    "magigrf": r"^(magigrf|mag_igrf|magigr|igrfmag|tmi_res|res_mag|mag_res|campo_anomalo|ama|cma|mag_anom|anom_mag|magres)$",
    "magtot": r"^(magniv|magcor|magmic|mag_niv|mag_cor|mag_mic|magnivel|tmi|mag_nivelado|magcorr|magbruto|mag|mag_tot|total_field|f_obs)$",
    "igrf": r"^(igrf|igrf_nt|campo_igrf|igrfval|dgrf)$", "alt": r"^(gpsalt|altgps|alt_gps|gps_alt|altura_gps|gpsz|alt_wgs84|altitude|alt|h_gps|baro|altbaro|barom)$",
    "date": r"^(date|data|dia|fdate|flight_date)$",
    "line": r"^(line|linha|line_no|lineno|linenum|flight|flt|voo|flightline|line_id)$",
    "eth": r"^(eth|e_th|th|thc|eth_cor|thorio|th_ppm|ethcor)$", "k": r"^(k|kperc|k_perc|kc|k_cor|potassio|k_pct|kcor)$",
    "eu": r"^(eu|e_u|u|uc|eu_cor|uranio|u_ppm|eucor)$", "ct": r"^(ct|tc|ctcor|ct_cor|contagem_total|ctc)$",
}
NUM = re.compile(r"^[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?$")


def _tok(line, d):
    return [s.strip() for s in line.split(d)] if d else line.split()


def sniff(path):
    with open(path, "r", encoding="latin-1") as fh:
        head = fh.read(262144)
    lines = head.splitlines()
    header, delim, rows, comments = None, None, [], []
    for l in lines:
        if not l.strip():
            continue
        if l.lstrip().startswith("/"):
            comments.append(l)
            continue
        if re.match(r"^\s*(line|tie|trend)\s+\S+", l, re.I):
            continue
        if delim is None:
            delim = ";" if ";" in l else ("," if l.count(",") > 1 else "")
        t = _tok(l, delim or None)
        if header is None and sum(bool(NUM.match(x)) for x in t) < len(t) / 2:
            header = t
            continue
        rows.append(t)
        if len(rows) >= 8:
            break
    n = len(rows[0]) if rows else 0
    if header is None:
        for c in reversed(comments):
            t = c.lstrip("/ ").split()
            if len(t) == n and not any(NUM.match(x) for x in t):
                header = t
                break
    if not header or len(header) != n:
        header = [f"C{i + 1}" for i in range(n)]
    mp = {k: next((i for i, h in enumerate(header) if re.match(r, h.strip("\"' "), re.I)), -1) for k, r in CH.items()}
    for p in ("magniv", "magcor", "magmic", "tmi", "mag", "magbruto"):
        idx = [i for i, h in enumerate(header) if h.lower() == p]
        if idx:
            mp["magtot"] = idx[0]
            break
    crs = None
    if mp["lat"] >= 0 and mp["lon"] >= 0:
        crs = "ll-sirgas"
    elif mp["x"] >= 0 and rows:
        X, Y = float(rows[0][mp["x"]]), float(rows[0][mp["y"]])
        crs = "utm23-sirgas" if 1e5 < X < 9e5 and 6e6 < Y < 1e7 else "ll-sirgas"
    kind = "mag" if (mp["magigrf"] >= 0 or mp["magtot"] >= 0) else "gama"
    return dict(header=header, map=mp, delim=delim or None, crs=crs, kind=kind)


def _val(s):
    if s in ("*", ""):
        return math.nan
    try:
        v = float(s)
    except ValueError:
        return math.nan
    return math.nan if (not math.isfinite(v) or v <= -9999 or abs(v) >= 1e20) else v


def read_points(path, sn, crs_key=None, crop=None):
    """Lê o arquivo inteiro, devolve dicionário de colunas (float) e SHA-256."""
    h = hashlib.sha256()
    with open(path, "rb") as fb:
        for chunk in iter(lambda: fb.read(1 << 20), b""):
            h.update(chunk)
    mp, d = sn["map"], sn["delim"]
    crs_key = crs_key or sn["crs"]
    ia, ib = (mp["lon"], mp["lat"]) if crs_key.startswith("ll") else (mp["x"], mp["y"])
    want = {k: v for k, v in mp.items() if v >= 0}
    cols = {k: [] for k in want}
    blocks = 0
    bid, bkind, bnames, bk = [], [], [], -1
    with open(path, "r", encoding="latin-1") as fh:
        for l in fh:
            if not l.strip() or l.lstrip().startswith("/"):
                continue
            mb = re.match(r"^\s*(line|tie|trend)\s+(\S+)", l, re.I)
            if mb:
                blocks += 1
                bk += 1
                bnames.append((mb.group(1).lower(), mb.group(2)))
                continue
            t = _tok(l.rstrip("\n"), d)
            if len(t) <= max(ia, ib) or not NUM.match(t[ia]):
                continue
            bid.append(bk)
            for k, i in want.items():
                cols[k].append(t[i] if k == "date" else _val(t[i]))
    out = {k: (np.array(v, dtype=object) if k == "date" else np.array(v, float)) for k, v in cols.items()}
    out["_block"] = np.array(bid, int)
    a, b = out["lon" if crs_key.startswith("ll") else "x"], out["lat" if crs_key.startswith("ll") else "y"]
    ok = np.isfinite(a) & np.isfinite(b)
    lat, lon = CRS[crs_key](a[ok], b[ok])
    lat, lon = np.asarray(lat), np.asarray(lon)
    for k in out:
        out[k] = out[k][ok]
    if crop:
        s = (lat >= crop[0]) & (lat <= crop[1]) & (lon >= crop[2]) & (lon <= crop[3])
        lat, lon = lat[s], lon[s]
        for k in out:
            out[k] = out[k][s]
    out["_lat"], out["_lon"] = lat, lon
    out["_blocks"] = bnames
    return out, h.hexdigest(), blocks

# --------------------------------------------------------------------------- grade


def nearest_fill(val, has):
    """Distância de chamfer (células) e valor do vizinho mais próximo (dois varrimentos)."""
    ny, nx = val.shape
    D = np.where(has, 0.0, 1e9)
    V = np.where(has, val, np.nan)
    r2 = math.sqrt(2)
    # varrimentos em Python puro seriam lentos; usa scipy se disponível
    try:
        from scipy import ndimage
        dist, (iy, ix) = ndimage.distance_transform_edt(~has, return_indices=True)
        return dist, val[iy, ix]
    except ImportError:  # pragma: no cover
        for y in range(ny):
            for x in range(nx):
                for dy, dx, w in ((0, -1, 1), (-1, 0, 1), (-1, -1, r2), (-1, 1, r2)):
                    yy, xx = y + dy, x + dx
                    if 0 <= yy < ny and 0 <= xx < nx and D[yy, xx] + w < D[y, x]:
                        D[y, x], V[y, x] = D[yy, xx] + w, V[yy, xx]
        for y in range(ny - 1, -1, -1):
            for x in range(nx - 1, -1, -1):
                for dy, dx, w in ((0, 1, 1), (1, 0, 1), (1, 1, r2), (1, -1, r2)):
                    yy, xx = y + dy, x + dx
                    if 0 <= yy < ny and 0 <= xx < nx and D[yy, xx] + w < D[y, x]:
                        D[y, x], V[y, x] = D[yy, xx] + w, V[yy, xx]
        return D, V


def tension_fill(u, fixed, active, T=0.25, iters=120, omega=1.6):
    """(1−T)∇⁴u − T∇²u = 0 nas células livres; SOR com ordenação em 9 cores (x mod 3, y mod 3),
    para que nenhuma célula da mesma cor esteja no estêncil de 13 pontos."""
    ny, nx = u.shape
    yy, xx = np.mgrid[0:ny, 0:nx]
    free = (~fixed) & active
    masks = [free & (xx % 3 == a) & (yy % 3 == b) for b in range(3) for a in range(3)]
    den = 20 * (1 - T) + 4 * T
    for _ in range(iters):
        for m in masks:
            p1 = np.pad(u, 1, mode="edge")
            p2 = np.pad(u, 2, mode="edge")
            s4 = p1[1:-1, :-2] + p1[1:-1, 2:] + p1[:-2, 1:-1] + p1[2:, 1:-1]
            sd = p1[:-2, :-2] + p1[:-2, 2:] + p1[2:, :-2] + p1[2:, 2:]
            sf = p2[2:-2, :-4] + p2[2:-2, 4:] + p2[:-4, 2:-2] + p2[4:, 2:-2]
            nv = ((1 - T) * (8 * s4 - 2 * sd - sf) + T * s4) / den
            u[m] += omega * (nv[m] - u[m])
    return u


def grid_points(E, N, V, cell, max_gap, tension=0.25):
    gx0 = math.floor(E.min() / cell) * cell + cell / 2
    gy1 = math.ceil(N.max() / cell) * cell - cell / 2
    nx = int(math.floor((E.max() - gx0) / cell + 0.5)) + 1
    ny = int(math.floor((gy1 - N.min()) / cell + 0.5)) + 1
    cx = np.round((E - gx0) / cell).astype(int)
    cy = np.round((gy1 - N) / cell).astype(int)
    ok = (cx >= 0) & (cy >= 0) & (cx < nx) & (cy < ny) & np.isfinite(V)
    S = np.zeros(ny * nx)
    C = np.zeros(ny * nx)
    np.add.at(S, cy[ok] * nx + cx[ok], V[ok])
    np.add.at(C, cy[ok] * nx + cx[ok], 1)
    has = (C > 0).reshape(ny, nx)
    val = np.where(has, S.reshape(ny, nx) / np.maximum(C.reshape(ny, nx), 1), 0.0)
    D, NV = nearest_fill(val, has)
    u = np.where(has, val, NV).astype(float)
    mg = max_gap / cell
    mask = D <= mg
    dd = D[mask & (D > 0)]
    p95 = np.quantile(dd, 0.95) if dd.size else 1.0
    iters = int(round(min(300, max(30, 20 + 4 * (2 * p95) ** 2))))
    tension_fill(u, has, D <= mg + 2, tension, iters)
    return dict(nx=nx, ny=ny, x0=gx0, y0=gy1, cell=cell, full=u, mask=mask, n_data=int(has.sum()), iters=iters)

def despike(g, thr=5000.0, k=10.0, win=5, mad_win=9, grow=1, iters=200):
    """Remove isolated grid spikes before any FFT operator (opcional; desligado no baseline publicado).
    Célula marcada se |g − mediana(win×win)| > thr E > k × MAD local (mediana de |resíduo| em mad_win×mad_win);
    a marca é dilatada por `grow` células e preenchida por curvatura mínima com tensão (tension_fill),
    a partir da mediana local. NaN permanecem NaN. Devolve (grade limpa, máscara das células trocadas).
    Motivo: um degrau de ~10⁵ nT entre células vizinhas gera anéis de Gibbs que atravessam a grade inteira
    nas derivadas por FFT (ver CROSSCHECK.md, GeoSGB 3069 linha 1126)."""
    from scipy import ndimage
    fin = np.isfinite(g)
    f = np.where(fin, g, 0.0).astype(np.float64)
    med = ndimage.median_filter(f, win)
    r = np.abs(f - med)
    mad = ndimage.median_filter(r, mad_win)
    flag = fin & (r > thr) & (r > k * np.maximum(mad, 1e-9))
    if grow:
        flag = ndimage.binary_dilation(flag, iterations=grow) & fin
    if not flag.any():
        return np.array(g, copy=True), flag
    u = np.where(flag, med, f)
    lab, _ = ndimage.label(ndimage.binary_dilation(flag, iterations=8))
    for sl in ndimage.find_objects(lab):            # preenche só a caixa de cada aglomerado (rápido)
        sub = u[sl]
        tension_fill(sub, ~flag[sl], ndimage.binary_dilation(flag[sl], iterations=2), 0.25, iters)
        u[sl] = sub
    out = np.where(fin, u, np.nan)
    return out.astype(np.asarray(g).dtype), flag


# --------------------------------------------------------------------------- FFT


def _pow2(n):
    p = 1
    while p < n:
        p <<= 1
    return p


def spectrum(g, cell):
    ny, nx = g.shape
    pad = max(16, round(0.15 * max(nx, ny)))
    W, H = _pow2(nx + 2 * pad), _pow2(ny + 2 * pad)
    px, py = (W - nx) // 2, (H - ny) // 2
    mean = float(np.nanmean(g))

    def refl(i, n):
        p = 2 * n
        i = np.mod(i, p)
        return np.where(i < n, i, p - 1 - i)

    sy, sx = np.arange(H) - py, np.arange(W) - px
    iy, ix = refl(sy, ny), refl(sx, nx)
    dy = np.where(sy < 0, -sy, np.where(sy >= ny, sy - ny + 1, 0)) / py
    dx = np.where(sx < 0, -sx, np.where(sx >= nx, sx - nx + 1, 0)) / px
    d = np.maximum(dy[:, None], dx[None, :])
    w = np.where(d <= 0, 1.0, np.where(d >= 1, 0.0, 0.5 * (1 + np.cos(np.pi * np.clip(d, 0, 1)))))
    ext = (g[np.ix_(iy, ix)] - mean) * w
    F = np.fft.fft2(ext)
    fx = np.fft.fftfreq(W, d=cell)
    fy = np.fft.fftfreq(H, d=cell)
    kx = 2 * np.pi * fx[None, :]
    ky = -2 * np.pi * fy[:, None]  # linha cresce para o sul
    k = np.hypot(kx, ky)
    return dict(F=F, kx=kx, ky=ky, k=k, px=px, py=py, nx=nx, ny=ny, mean=mean)


def apply_op(S, mult):
    r = np.real(np.fft.ifft2(S["F"] * mult))
    return r[S["py"]:S["py"] + S["ny"], S["px"]:S["px"] + S["nx"]]


def derivs(g, cell):
    S = spectrum(g, cell)
    return S, apply_op(S, 1j * S["kx"]), apply_op(S, 1j * S["ky"]), apply_op(S, S["k"])


def mag_products(T, cell, up=0.0, inc=None, dec=None, d_up=0.0):
    """d_up > 0: derivadas, ASA, tilt e NSS sobre o campo continuado para cima d_up metros (e^(-|k|h) no mesmo espectro),
    para atenuar o ruído entre linhas antes que |k| o amplifique. Padrão operacional: 100 m."""
    S = spectrum(T, cell)
    w = np.exp(-S["k"] * d_up) if d_up > 0 else 1.0
    dx, dy, dz = apply_op(S, 1j * S["kx"] * w), apply_op(S, 1j * S["ky"] * w), apply_op(S, S["k"] * w)
    Tf = apply_op(S, w) + S["mean"] if d_up > 0 else T
    thd = np.hypot(dx, dy)
    asa = np.sqrt(dx**2 + dy**2 + dz**2)
    SA = spectrum(asa, cell)
    wa = np.exp(-SA["k"] * d_up) if d_up > 0 else 1.0
    ax, ay, az = apply_op(SA, 1j * SA["kx"] * wa), apply_op(SA, 1j * SA["ky"] * wa), apply_op(SA, SA["k"] * wa)
    tilt = np.arctan2(az, np.hypot(ax, ay))
    out = dict(tmi=T, dz=dz, thd=thd, asa=asa, tiltasa=tilt)
    if up > 0:
        out["up"] = apply_op(S, np.exp(-S["k"] * up)) + S["mean"]
    if inc is not None and dec is not None:
        out["nss"] = nss(Tf, cell, inc, dec)
    return out

# --------------------------------------------------------------------------- linhas de voo e nivelamento


def detect_lines(E, N, block=None, blocks=None, line_col=None, turn_deg=45.0, jump=5.0, min_pts=5):
    """Separa os pontos em linhas de voo. Ordem de preferência: coluna LINE/FLIGHT, blocos
    `Line`/`Tie` do XYZ Geosoft, mudança de rumo (> turn_deg) ou salto (> jump × passo mediano).
    Devolve (lid, lines): lid[i] = índice da linha do ponto i (−1 = descartado);
    lines[k] = dict(name, kind 'line'|'tie', idx, az, length)."""
    n = len(E)
    step = np.hypot(np.diff(E), np.diff(N))
    med = float(np.median(step[step > 0])) if n > 1 and (step > 0).any() else 1.0
    if line_col is not None and np.isfinite(line_col).any():
        src = "coluna"
        brk = np.r_[True, line_col[1:] != line_col[:-1]]
        names = [f"{line_col[i]:g}" for i in np.flatnonzero(brk)]
        bk = [None] * len(names)
    elif block is not None and blocks and (block >= 0).any():
        src = "blocos"
        brk = np.r_[True, block[1:] != block[:-1]]
        st = np.flatnonzero(brk)
        names = [blocks[block[i]][1] if block[i] >= 0 else f"S{q}" for q, i in enumerate(st)]
        bk = [blocks[block[i]][0] if block[i] >= 0 else None for i in st]
    else:
        src = "rumo"
        brk = np.zeros(n, bool)
        brk[0] = True
        s0 = 0
        for i in range(1, n):
            if step[i - 1] > jump * med:
                brk[i] = True
                s0 = i
                continue
            if i - s0 >= 10:
                ref = math.atan2(E[i - 1] - E[s0], N[i - 1] - N[s0])
                hd = math.atan2(E[i] - E[i - 1], N[i] - N[i - 1])
                dh = abs((hd - ref + math.pi) % (2 * math.pi) - math.pi)
                if dh > turn_deg * D2R:
                    brk[i] = True
                    s0 = i
        names = [f"S{q + 1}" for q in range(int(brk.sum()))]
        bk = [None] * len(names)
    st = np.flatnonzero(brk)
    en = np.r_[st[1:], n]
    lid = np.full(n, -1, int)
    lines = []
    for q, (a, b) in enumerate(zip(st, en)):
        if b - a < min_pts:
            continue
        idx = np.arange(a, b)
        L = float(np.hypot(np.diff(E[idx]), np.diff(N[idx])).sum())
        if L < 3 * med:
            continue
        az = math.degrees(math.atan2(E[b - 1] - E[a], N[b - 1] - N[a])) % 180.0
        lid[idx] = len(lines)
        lines.append(dict(name=names[q], kind=bk[q], idx=idx, az=az, length=L))
    # direção dominante (ângulo dobrado, ponderado pelo comprimento) das linhas que não são "tie"
    ref = [q for q in lines if q["kind"] != "tie"] or lines
    c = sum(q["length"] * math.cos(2 * q["az"] * D2R) for q in ref)
    s = sum(q["length"] * math.sin(2 * q["az"] * D2R) for q in ref)
    az0 = (math.degrees(math.atan2(s, c)) / 2) % 180.0
    has_tie = any(q["kind"] == "tie" for q in lines)
    for q in lines:
        d = abs((q["az"] - az0 + 90) % 180 - 90)
        if not has_tie:
            q["kind"] = "line" if d < 30 else ("tie" if d > 60 else "line")
        elif q["kind"] != "tie":
            q["kind"] = "line"
    # espaçamento entre linhas: mediana da distância perpendicular entre centros de linhas vizinhas
    pa = np.array([math.cos(az0 * D2R), -math.sin(az0 * D2R)])
    cen = np.array([[E[q["idx"]].mean(), N[q["idx"]].mean()] for q in lines if q["kind"] == "line"])
    sp = float("nan")
    if len(cen) > 2:
        u = np.sort(cen @ pa)
        du = np.diff(u)
        du = du[du > 0.2 * med]
        sp = float(np.median(du)) if du.size else float("nan")
    return lid, dict(lines=lines, az=az0, spacing=sp, source=src, step=med)


def find_intersections(E, N, V, lines):
    """Cruzamentos linha × controle (segmento contra segmento). Devolve um dict de arrays:
    il, it (índices em `lines`), sl (km ao longo da linha, a partir do meio), vl, vt, e, n."""
    cum = {}
    bb = {}
    for k, q in enumerate(lines):
        i = q["idx"]
        cs = np.r_[0.0, np.cumsum(np.hypot(np.diff(E[i]), np.diff(N[i])))]
        cum[k] = cs
        bb[k] = (E[i].min(), E[i].max(), N[i].min(), N[i].max())
    Li = [k for k, q in enumerate(lines) if q["kind"] == "line"]
    Ti = [k for k, q in enumerate(lines) if q["kind"] == "tie"]
    out = {k: [] for k in ("il", "it", "sl", "vl", "vt", "e", "n")}
    for t in Ti:
        ti = lines[t]["idx"]
        tx0, tx1, ty0, ty1 = bb[t]
        tA, tB = ti[:-1], ti[1:]
        for l in Li:
            lx0, lx1, ly0, ly1 = bb[l]
            if lx1 < tx0 or lx0 > tx1 or ly1 < ty0 or ly0 > ty1:
                continue
            li = lines[l]["idx"]
            lA, lB = li[:-1], li[1:]
            sl_ = (np.maximum(E[lA], E[lB]) >= tx0 - 1) & (np.minimum(E[lA], E[lB]) <= tx1 + 1) & (np.maximum(N[lA], N[lB]) >= ty0 - 1) & (np.minimum(N[lA], N[lB]) <= ty1 + 1)
            st_ = (np.maximum(E[tA], E[tB]) >= lx0 - 1) & (np.minimum(E[tA], E[tB]) <= lx1 + 1) & (np.maximum(N[tA], N[tB]) >= ly0 - 1) & (np.minimum(N[tA], N[tB]) <= ly1 + 1)
            ja, jb = np.flatnonzero(sl_), np.flatnonzero(st_)
            if not ja.size or not jb.size:
                continue
            ax, ay = E[lA[ja]][:, None], N[lA[ja]][:, None]
            rx, ry = (E[lB[ja]] - E[lA[ja]])[:, None], (N[lB[ja]] - N[lA[ja]])[:, None]
            cx, cy = E[tA[jb]][None, :], N[tA[jb]][None, :]
            sx, sy = (E[tB[jb]] - E[tA[jb]])[None, :], (N[tB[jb]] - N[tA[jb]])[None, :]
            den = rx * sy - ry * sx
            with np.errstate(divide="ignore", invalid="ignore"):
                tt = ((cx - ax) * sy - (cy - ay) * sx) / den
                uu = ((cx - ax) * ry - (cy - ay) * rx) / den
            hit = (np.abs(den) > 1e-9) & (tt >= -1e-9) & (tt <= 1 + 1e-9) & (uu >= -1e-9) & (uu <= 1 + 1e-9)
            seen = []
            for p, r in zip(*np.nonzero(hit)):
                a_, t_ = ja[p], jb[r]
                tv, uv = float(tt[p, r]), float(uu[p, r])
                xe, yn = E[lA[a_]] + tv * (E[lB[a_]] - E[lA[a_]]), N[lA[a_]] + tv * (N[lB[a_]] - N[lA[a_]])
                if any(abs(xe - q0) < 1 and abs(yn - q1) < 1 for q0, q1 in seen):
                    continue
                seen.append((xe, yn))
                vl = V[lA[a_]] + tv * (V[lB[a_]] - V[lA[a_]])
                vt = V[tA[t_]] + uv * (V[tB[t_]] - V[tA[t_]])
                if not (np.isfinite(vl) and np.isfinite(vt)):
                    continue
                cs = cum[l]
                s_ = cs[a_] + tv * (cs[a_ + 1] - cs[a_])
                out["il"].append(l)
                out["it"].append(t)
                out["sl"].append((s_ - cs[-1] / 2) / 1000.0)
                out["vl"].append(vl)
                out["vt"].append(vt)
                out["e"].append(xe)
                out["n"].append(yn)
    return {k: np.array(v, int if k in ("il", "it") else float) for k, v in out.items()}


def cgls(rows, cols, vals, b, n, iters=400, tol=1e-12):
    """Mínimos quadrados esparsos min ||A x − b|| por gradientes conjugados (CGLS)."""
    m = len(b)

    def A(x):
        return np.bincount(rows, vals * x[cols], minlength=m)

    def At(y):
        return np.bincount(cols, vals * y[rows], minlength=n)

    x = np.zeros(n)
    r = b.astype(float).copy()
    s = At(r)
    p = s.copy()
    g = s @ s
    g0 = g
    for _ in range(iters):
        if g <= tol * g0 or g == 0:
            break
        q = A(p)
        al = g / (q @ q)
        x += al * p
        r -= al * q
        s = At(r)
        gn = s @ s
        p = s + (gn / g) * p
        g = gn
    return x


def tie_level(E, N, V, lines, linear=False, robust=True, damp=1e-3, damp_slope=0.1):
    """Nivelamento por linhas de controle. Incógnitas: deslocamento DC por linha (e, se `linear`,
    uma inclinação em nT/km ao longo da linha) e DC por controle; vínculo de calibre: média dos DC
    das linhas de controle = 0. Resolve por CGLS e, se `robust`, repete uma vez sem os cruzamentos
    com |resíduo| > max(3σ robusto, 0,5 nT). Devolve (V corrigido, estatísticas, cruzamentos)."""
    X = find_intersections(E, N, V, lines)
    nl = len(lines)
    stats_ = dict(n_lines=sum(q["kind"] == "line" for q in lines), n_ties=sum(q["kind"] == "tie" for q in lines), n_int=int(X["il"].size), linear=bool(linear))
    if X["il"].size < 2:
        stats_.update(ok=False, reason="menos de 2 cruzamentos")
        return V.copy(), stats_, X
    d = X["vl"] - X["vt"]
    nunk = nl * (2 if linear else 1)
    ties = [k for k, q in enumerate(lines) if q["kind"] == "tie"]

    def solve(keep):
        k = np.flatnonzero(keep)
        m = k.size
        r_, c_, v_ = [np.arange(m), np.arange(m)], [X["il"][k], X["it"][k]], [np.ones(m), -np.ones(m)]
        if linear:
            r_.append(np.arange(m))
            c_.append(nl + X["il"][k])
            v_.append(X["sl"][k])
        b = list(-d[k])
        row = m
        # calibre
        r_.append(np.full(len(ties), row))
        c_.append(np.array(ties, int))
        v_.append(np.full(len(ties), 10.0 / max(1, len(ties))))
        b.append(0.0)
        row += 1
        # amortecimento
        r_.append(row + np.arange(nl))
        c_.append(np.arange(nl))
        v_.append(np.full(nl, damp))
        b += [0.0] * nl
        row += nl
        if linear:
            r_.append(row + np.arange(nl))
            c_.append(nl + np.arange(nl))
            v_.append(np.full(nl, damp_slope))
            b += [0.0] * nl
            row += nl
        x = cgls(np.concatenate(r_), np.concatenate(c_), np.concatenate(v_), np.array(b), nunk)
        return x

    def corr(x, il, it, sl):
        c = x[il] - x[it]
        if linear:
            c = c + x[nl + il] * sl
        return c

    keep = np.ones(d.size, bool)
    x = solve(keep)
    res = d + corr(x, X["il"], X["it"], X["sl"])
    nrej = 0
    if robust and d.size > 8:
        med = np.median(res)
        sr = 1.4826 * np.median(np.abs(res - med))
        keep = np.abs(res - med) <= max(3 * sr, 0.5)
        nrej = int((~keep).sum())
        if nrej:
            x = solve(keep)
            res = d + corr(x, X["il"], X["it"], X["sl"])
    Vc = V.astype(float).copy()
    for k, q in enumerate(lines):
        i = q["idx"]
        if q["kind"] == "line" and linear:
            cs = np.r_[0.0, np.cumsum(np.hypot(np.diff(E[i]), np.diff(N[i])))]
            Vc[i] += x[k] + x[nl + k] * (cs - cs[-1] / 2) / 1000.0
        else:
            Vc[i] += x[k]
    rms = lambda a: float(np.sqrt(np.mean(a**2))) if a.size else float("nan")
    stats_.update(ok=True, rms_before=rms(d), rms_after=rms(res), rms_after_kept=rms(res[keep]), mean_abs_before=float(np.mean(np.abs(d))), mean_abs_after=float(np.mean(np.abs(res))),
                  max_abs_before=float(np.max(np.abs(d))), max_abs_after=float(np.max(np.abs(res))), rejected=nrej, reduction_pct=float(100 * (1 - rms(res) / rms(d))) if rms(d) > 0 else 0.0,
                  shifts_lines=[float(x[k]) for k, q in enumerate(lines) if q["kind"] == "line"], shifts_ties=[float(x[k]) for k in ties],
                  slopes_lines=[float(x[nl + k]) for k, q in enumerate(lines) if q["kind"] == "line"] if linear else None)
    X["res"] = res
    X["d"] = d
    return Vc, stats_, X


def decorrugate(g, cell, az_deg, line_sp, lam_c=None, order=4, cos_pow=2, amp=None):
    """Micronivelamento (decorrugação): resíduo r = F⁻¹[H·D·F(g)], com H = passa-alta de Butterworth
    no número de onda perpendicular às linhas (corte λc, padrão 4 × espaçamento) e D = |cos θ|^p,
    θ = ângulo entre k e a direção perpendicular às linhas (só passa feições alongadas ao longo das
    linhas). O resíduo é subtraído só onde |r| ≤ A (peso 1), com rampa até 2A (peso 0), A = 3 σ
    robusto de r se não for dado. Devolve (grade corrigida, resíduo subtraído, info)."""
    lam_c = lam_c or 4.0 * line_sp
    S = spectrum(g, cell)
    a = az_deg * D2R
    kp = S["kx"] * math.cos(a) - S["ky"] * math.sin(a)
    kc = 2 * math.pi / lam_c
    with np.errstate(divide="ignore", invalid="ignore"):
        H = 1.0 / (1.0 + (kc / np.abs(kp)) ** (2 * order))
        cs = np.abs(kp) / S["k"]
    H = np.where(np.isfinite(H), H, 0.0)
    cs = np.where(S["k"] > 0, cs, 0.0)
    r = apply_op(S, H * cs**cos_pow)
    sr = 1.4826 * float(np.median(np.abs(r - np.median(r))))
    A = amp if amp else 3.0 * sr
    w = np.clip(2.0 - np.abs(r) / max(A, 1e-12), 0.0, 1.0)
    rr = w * r
    return g - rr, rr, dict(lam_c=lam_c, order=order, cos_pow=cos_pow, amp=A, sigma_r=sr, frac_full=float((w >= 1).mean()), rms_removed=float(np.sqrt(np.mean(rr**2))))

def corrugation_rms(e, cell, az_deg, lam_c, order=4, cos_pow=2, mask=None):
    """RMS da parte de `e` na banda do filtro de decorrugação (métrica de listras)."""
    S = spectrum(np.where(mask, e, 0.0) if mask is not None else e, cell)
    a = az_deg * D2R
    kp = S["kx"] * math.cos(a) - S["ky"] * math.sin(a)
    with np.errstate(divide="ignore", invalid="ignore"):
        H = 1.0 / (1.0 + ((2 * math.pi / lam_c) / np.abs(kp)) ** (2 * order))
        cs = np.abs(kp) / S["k"]
    H = np.where(np.isfinite(H), H, 0.0)
    cs = np.where(S["k"] > 0, cs, 0.0)
    r = apply_op(S, H * cs**cos_pow)
    return float(np.sqrt(np.mean((r[mask] if mask is not None else r) ** 2)))

# --------------------------------------------------------------------------- sutura de levantamentos


def _dist_out(mask):
    """Distância (células) de cada célula ao exterior da máscara (borda da grade conta como exterior)."""
    pm = np.pad(mask, 1, constant_values=False)
    D, _ = nearest_fill(np.zeros(pm.shape), ~pm)
    return D[1:-1, 1:-1]


def resample_to(G, a, x0, y0, nx, ny, cell):
    """Bilinear de uma grade (G, a) para outra geometria; máscara pelo vizinho mais próximo."""
    X = x0 + np.arange(nx) * cell
    Y = y0 - np.arange(ny) * cell
    fx = (X - G["x0"]) / G["cell"]
    fy = (G["y0"] - Y) / G["cell"]
    FX, FY = np.meshgrid(fx, fy)
    ok = (FX >= 0) & (FY >= 0) & (FX <= G["nx"] - 1) & (FY <= G["ny"] - 1)
    ix = np.clip(np.floor(FX).astype(int), 0, G["nx"] - 2)
    iy = np.clip(np.floor(FY).astype(int), 0, G["ny"] - 2)
    tx, ty = FX - ix, FY - iy
    v = (a[iy, ix] * (1 - tx) + a[iy, ix + 1] * tx) * (1 - ty) + (a[iy + 1, ix] * (1 - tx) + a[iy + 1, ix + 1] * tx) * ty
    mx = np.clip(np.round(FX).astype(int), 0, G["nx"] - 1)
    my = np.clip(np.round(FY).astype(int), 0, G["ny"] - 1)
    m = ok & G["mask"][my, mx] & np.isfinite(v)
    return np.where(m, v, np.nan), m


def box_mean(v, m, r):
    """Média móvel quadrada de raio r (células) só sobre as células com m verdadeiro."""
    def integ(a):
        S = np.zeros((a.shape[0] + 1, a.shape[1] + 1))
        S[1:, 1:] = a.cumsum(0).cumsum(1)
        return S
    w = m.astype(float)
    S, C = integ(np.where(m, v, 0.0)), integ(w)
    ny, nx = v.shape
    j, i = np.mgrid[0:ny, 0:nx]
    a, b, c, d = np.maximum(0, i - r), np.minimum(nx, i + r + 1), np.maximum(0, j - r), np.minimum(ny, j + r + 1)
    s = S[d, b] - S[c, b] - S[d, a] + S[c, a]
    n = C[d, b] - C[c, b] - C[d, a] + C[c, a]
    return np.where(n > 0, s / np.maximum(n, 1), 0.0)


def stitch(GA, A, GB, B, plane=True, cell=None):
    """Sutura de duas grades (A = referência). Ajusta B a A por DC (+ plano, se `plane`) na
    sobreposição, mistura com pesos de borda (feathering: wA = dA/(dA+dB), d = distância à borda da
    própria máscara) e devolve a camada de incerteza da sutura: |A − B'| na sobreposição; fora dela,
    |resíduo| (suavizado) da sobreposição mais próxima × e^(−d/L) e, do lado de B, somado em quadratura com o
    erro de extrapolação do plano (covariância do ajuste). O resíduo propagado para fora é antes suavizado
    por média móvel de raio L/2."""
    cell = cell or min(GA["cell"], GB["cell"])
    ex = lambda G: (G["x0"], G["x0"] + (G["nx"] - 1) * G["cell"], G["y0"] - (G["ny"] - 1) * G["cell"], G["y0"])
    a0, a1, a2, a3 = ex(GA)
    b0, b1, b2, b3 = ex(GB)
    xl, xr, yb, yt = min(a0, b0), max(a1, b1), min(a2, b2), max(a3, b3)
    x0 = math.floor(xl / cell) * cell + (GA["x0"] % cell)
    if x0 > xl:
        x0 -= cell
    y0 = math.ceil(yt / cell) * cell + (GA["y0"] % cell) - cell
    if y0 < yt:
        y0 += cell
    nx = int(math.ceil((xr - x0) / cell)) + 1
    ny = int(math.ceil((y0 - yb) / cell)) + 1
    a, ma = resample_to(GA, A, x0, y0, nx, ny, cell)
    b, mb = resample_to(GB, B, x0, y0, nx, ny, cell)
    ov = ma & mb
    if ov.sum() < 10:
        raise ValueError("sobreposição insuficiente entre as grades (< 10 células)")
    X = x0 + np.arange(nx) * cell
    Y = y0 - np.arange(ny) * cell
    XX, YY = np.meshgrid(X, Y)
    xc, yc = float(XX[ov].mean()), float(YY[ov].mean())
    d = (a - b)[ov]
    M = np.c_[np.ones(d.size), (XX[ov] - xc) / 1000, (YY[ov] - yc) / 1000] if plane else np.ones((d.size, 1))
    coef, *_ = np.linalg.lstsq(M, d, rcond=None)
    Mall = np.stack([np.ones_like(XX), (XX - xc) / 1000, (YY - yc) / 1000], -1)[..., : M.shape[1]]
    pl = Mall @ coef
    b2 = b + pl
    res = (a - b2)[ov]
    s2 = float((res**2).sum() / max(1, res.size - M.shape[1]))
    cov = s2 * np.linalg.inv(M.T @ M)
    sig_pl = np.sqrt(np.einsum("...i,ij,...j->...", Mall, cov, Mall))
    dA, dB = _dist_out(ma), _dist_out(mb)
    wA = np.where(ov, dA / np.maximum(dA + dB, 1e-9), np.where(ma, 1.0, 0.0))
    m = ma | mb
    out = np.where(m, wA * np.nan_to_num(a) + (1 - wA) * np.nan_to_num(b2), np.nan)
    R = np.where(ov, np.abs(a - b2), 0.0)
    L = max(2.0 * float(np.mean(np.minimum(dA, dB)[ov])), 2.0)  # largura típica da sobreposição (células)
    Do, Rn = nearest_fill(box_mean(R, ov, max(1, int(round(L / 2)))), ov)
    w = np.exp(-Do / L)
    U = np.where(ov, R, np.where(ma, Rn * w, np.sqrt((Rn * w) ** 2 + sig_pl**2)))
    U = np.where(m, U, np.nan)
    rms = lambda q: float(np.sqrt(np.mean(q**2)))
    st = dict(n_overlap=int(ov.sum()), overlap_km2=float(ov.sum() * cell * cell / 1e6), mean_diff_before=float(d.mean()), rms_diff_before=rms(d), rms_after_dc=rms(d - d.mean()), rms_after=rms(res),
              coef=[float(c) for c in coef], plane=bool(plane), L_cells=L, sigma_fit=math.sqrt(s2))
    G = dict(nx=nx, ny=ny, x0=x0, y0=y0, cell=cell, mask=m, full=np.where(m, out, np.nanmean(out)))
    return G, out, U, st

# --------------------------------------------------------------------------- NSS e Euler


def gradient_tensor(T, cell, inc, dec):
    """Tensor gradiente magnético a partir do ΔT, por FFT: B_pq = F⁻¹[Θp Θq / Θf · F(ΔT)],
    Θx = i kx (leste), Θy = i ky (norte), Θz = |k| (z para baixo), Θf = i(fE kx + fN ky) + fD |k|.
    Só exige a direção do campo principal (não a da magnetização). Devolve dict xx, xy, xz, yy, yz, zz (nT/m)."""
    S = spectrum(T, cell)
    fN, fE, fD = _dircos(inc, dec)
    kx, ky, k = S["kx"], S["ky"], S["k"]
    th = dict(x=1j * kx, y=1j * ky, z=k + 0j)
    thf = 1j * (fE * kx + fN * ky) + fD * k
    thf = np.where(k > 0, thf, 1.0)
    base = dict(S)
    base["F"] = S["F"] / thf
    return {p + q: apply_op(base, th[p] * th[q]) for p, q in ("xx", "xy", "xz", "yy", "yz", "zz")}


def nss(T, cell, inc, dec):
    """Força de fonte normalizada: μ = √(−λ2² − λ1·λ3), λ1 ≥ λ2 ≥ λ3 autovalores do tensor gradiente."""
    G = gradient_tensor(T, cell, inc, dec)
    M = np.stack([np.stack([G["xx"], G["xy"], G["xz"]], -1), np.stack([G["xy"], G["yy"], G["yz"]], -1), np.stack([G["xz"], G["yz"], G["zz"]], -1)], -2)
    lam = np.linalg.eigvalsh(M)  # crescente
    l3, l2, l1 = lam[..., 0], lam[..., 1], lam[..., 2]
    return np.sqrt(np.maximum(0.0, -l2**2 - l1 * l3))


def euler(T, cell, x0, y0, si=1.0, win=10, step=None, tol=0.15, mask=None, pre_up=0.0):
    """Deconvolução de Euler padrão em janelas móveis: (x−x0)Tx + (y−y0)Ty + (z−z0)Tz = N(B − T),
    z para baixo. N = índice estrutural (0 contato … 3 esfera; para N = 0 a incógnita B é trocada por
    uma constante). Se pre_up > 0, a grade é antes continuada para cima por pre_up metros (reduz o ruído
    de interpolação entre linhas) e o plano de observação passa a z = −pre_up; a profundidade continua
    medida a partir do plano original. Aceita soluções com z0 > 0, σz/z0 ≤ tol e (x0, y0) dentro da
    janela. Devolve array (n, 7): E, N, profundidade abaixo do plano de observação, σz, B, i, j."""
    ny, nx = T.shape
    z_obs = 0.0
    if pre_up and pre_up > 0:
        S0 = spectrum(T, cell)
        T = apply_op(S0, np.exp(-S0["k"] * pre_up)) + S0["mean"]
        z_obs = -float(pre_up)
    _, dx, dy, dz = derivs(T, cell)
    step = step or max(1, win // 2)
    out = []
    X = x0 + np.arange(nx) * cell
    Y = y0 - np.arange(ny) * cell
    for j in range(0, ny - win + 1, step):
        for i in range(0, nx - win + 1, step):
            s = np.s_[j:j + win, i:i + win]
            m = np.ones((win, win), bool) if mask is None else mask[s]
            if m.sum() < 0.8 * win * win:
                continue
            xc, yc = X[i + win // 2], Y[j + win // 2]
            xx, yy = np.meshgrid(X[i:i + win] - xc, Y[j:j + win] - yc)
            tx, ty, tz, t = dx[s][m], dy[s][m], dz[s][m], T[s][m]
            xx, yy = xx[m], yy[m]
            col4 = np.full(t.size, float(si)) if si > 0 else np.ones(t.size)
            Am = np.c_[tx, ty, tz, col4]
            b = xx * tx + yy * ty + z_obs * tz + (si * t if si > 0 else 0.0)
            AtA = Am.T @ Am
            try:
                sol = np.linalg.solve(AtA, Am.T @ b)
            except np.linalg.LinAlgError:
                continue
            r = b - Am @ sol
            s2 = float(r @ r) / max(1, t.size - 4)
            try:
                C = s2 * np.linalg.inv(AtA)
            except np.linalg.LinAlgError:
                continue
            ex, ny_, z0 = sol[0], sol[1], sol[2]
            sz = math.sqrt(max(0.0, C[2, 2]))
            if z0 <= 0 or z0 <= z_obs or sz / z0 > tol or abs(ex) > win * cell / 2 or abs(ny_) > win * cell / 2:
                continue
            out.append((xc + ex, yc + ny_, z0, sz, sol[3], i + win // 2, j + win // 2))
    return np.array(out).reshape(-1, 7)

# --------------------------------------------------------------------------- prisma


def _dircos(inc, dec, az=0.0):
    i, d, a = inc * D2R, dec * D2R, az * D2R
    return math.cos(i) * math.cos(d - a), math.cos(i) * math.sin(d - a), math.sin(i)


def _mbox(x0, y0, z0, x1, y1, z1, x2, y2, m, f, M):
    ma, mb, mc = m
    fa, fb, fc = f
    fm1, fm2, fm3 = ma * fb + mb * fa, ma * fc + mc * fa, mb * fc + mc * fb
    fm4, fm5, fm6 = ma * fa, mb * fb, mc * fc
    al = (x1 - x0, x2 - x0)
    be = (y1 - y0, y2 - y0)
    h = z1 - z0
    t = 0.0
    for i in range(2):
        for j in range(2):
            sg = 1 if i == j else -1
            r0sq = al[i] ** 2 + be[j] ** 2 + h * h
            r0 = np.sqrt(r0sq)
            r0h = r0 * h
            ab = al[i] * be[j]
            tl = fm3 * np.log((r0 - al[i]) / (r0 + al[i])) / 2 + fm2 * np.log((r0 - be[j]) / (r0 + be[j])) / 2 - fm1 * np.log(r0 + h)
            ta = -fm4 * np.arctan2(ab, al[i] ** 2 + r0h + h * h) - fm5 * np.arctan2(ab, r0sq + r0h - al[i] ** 2) + fm6 * np.arctan2(ab, r0h)
            t = t + sg * (tl + ta)
    return t * M * 1e-7 * 1e9


def prism_T(xn, ye, zd, P):
    """ΔT (nT) de um prisma vertical: x norte, y leste, z para baixo (m), M em A/m."""
    m, f = _dircos(P["mi"], P["md"]), _dircos(P["fi"], P["fd"])
    a = _mbox(xn, ye, zd, P["n1"], P["e1"], P["top"], P["n2"], P["e2"], m, f, P["M"])
    b = _mbox(xn, ye, zd, P["n1"], P["e1"], P["bot"], P["n2"], P["e2"], m, f, P["M"])
    return a - b


def prism_dipoles(xn, ye, zd, P, n=14, nz=36):
    m, f = np.array(_dircos(P["mi"], P["md"])), np.array(_dircos(P["fi"], P["fd"]))
    xs = P["n1"] + (np.arange(n) + 0.5) * (P["n2"] - P["n1"]) / n
    ys = P["e1"] + (np.arange(n) + 0.5) * (P["e2"] - P["e1"]) / n
    zs = P["top"] + (np.arange(nz) + 0.5) * (P["bot"] - P["top"]) / nz
    X, Y, Z = np.meshgrid(xs, ys, zs, indexing="ij")
    vol = (P["n2"] - P["n1"]) / n * (P["e2"] - P["e1"]) / n * (P["bot"] - P["top"]) / nz
    r = np.stack([xn - X, ye - Y, zd - Z])
    rn = np.sqrt((r**2).sum(0))
    md = (m[:, None, None, None] * r).sum(0) / rn
    B = 3 * md * r / rn - m[:, None, None, None]
    return float((1e-7 * P["M"] * vol * (B * f[:, None, None, None]).sum(0) / rn**3).sum() * 1e9)


TEST_BODY = dict(E=250000.0, N=7950000.0, half=500.0, top=500.0, bot=1500.0, chi=0.15, F=23300.0, I=-28.0, D=-20.0, alt=100.0)


def test_prism(B=TEST_BODY, local=True):
    M = B["chi"] * B["F"] * 1e-9 / (4 * math.pi * 1e-7)
    c = (0.0, 0.0) if local else (B["N"], B["E"])
    return dict(n1=c[0] - B["half"], n2=c[0] + B["half"], e1=c[1] - B["half"], e2=c[1] + B["half"], top=B["top"], bot=B["bot"], M=M, mi=B["I"], md=B["D"], fi=B["I"], fd=B["D"])


def synth_xyz(path, B=TEST_BODY, half=10000, sp=400, ds=20, epoch=2006.0, noise=0.2, seed=7, ext=None, line_dc=0.0, line_slope=0.0, line_wob=0.0, ref_epoch=None, dc=0.0, err_seed=11):
    """Gera um aerolevantamento sintético (Geosoft XYZ).
    ext = (e0, e1, n0, n1) em metros relativos ao corpo (padrão ±half).
    line_dc, line_slope: σ de um erro de nível por linha/controle (nT) e de uma deriva só nas linhas (nT/km),
    somados a MAGNIV e MAGIGRF (para testar o nivelamento).
    line_wob: σ (nT) de uma ondulação lenta ao longo de cada linha (3 senoides, λ 2,5–6 km), que
    o nivelamento por controle a 4 km não remove (para testar o micronivelamento).
    ref_epoch, dc: MAGIGRF passa a ser MAGNIV − IGRF(ref_epoch) + dc, e a coluna IGRF traz IGRF(ref_epoch):
    simula um levantamento reduzido com o IGRF de outra época e com deslocamento de base (para a sutura)."""
    rng = np.random.default_rng(seed)
    erng = np.random.default_rng(err_seed)
    P = test_prism(B)
    e0, e1, n0, n1 = ext if ext else (-half, half, -half, half)
    rows = []
    blocks = []
    ln = 1000
    for k, e in enumerate(np.arange(e0, e1 + 1e-6, sp)):
        n = np.arange(0, (n1 - n0) / ds + 1) * ds + n0
        if k % 2:
            n = n[::-1]
        blocks.append((f"Line L{ln}", np.full(n.size, e), n))
        ln += 10
    tl = 9000
    for nn in np.arange(n0 + 2000, n1 - 2000 + 1e-6, 4000):
        e = np.arange(0, (e1 - e0) / ds + 1) * ds + e0
        blocks.append((f"Tie T{tl}", e, np.full(e.size, nn)))
        tl += 10
    gps = 900.0 + B["alt"]
    with open(path, "w") as fh:
        fh.write("/ Itá · aerolevantamento SINTÉTICO de teste (prisma de Bhattacharyya). Não é dado real.\n")
        fh.write(f"/ corpo {2 * B['half']:.0f} x {2 * B['half']:.0f} m, topo {B['top'] - B['alt']:.0f} m abaixo do terreno; chi={B['chi']}; I {B['I']}, D {B['D']}\n")
        if line_dc or line_slope or line_wob:
            fh.write(f"/ erro de nível introduzido: DC σ {line_dc} nT, deriva σ {line_slope} nT/km, ondulação σ {line_wob} nT por linha (teste de nivelamento)\n")
        if ref_epoch is not None:
            fh.write(f"/ MAGIGRF reduzido com IGRF de {ref_epoch} e deslocado {dc} nT (teste de sutura)\n")
        fh.write("/ X Y LONG LAT FIDUCIAL ALTURA GPSALT MAGNIV IGRF MAGIGRF DATA\n")
        fid = 0
        for name, e, n in blocks:
            fh.write(name + "\n")
            E, N = B["E"] + e, B["N"] + n
            lat, lon = utm2ll(E, N, 23)
            T = prism_T(n, e, 0.0, P) + noise * rng.standard_normal(e.size)
            if line_dc or line_slope or line_wob:
                cs = np.r_[0.0, np.cumsum(np.hypot(np.diff(e), np.diff(n)))]
                T = T + line_dc * erng.standard_normal() + (line_slope * erng.standard_normal() * (cs - cs[-1] / 2) / 1000.0 if name.startswith("Line") else 0.0)
                if line_wob and name.startswith("Line"):
                    for _ in range(3):
                        lam, ph, am = erng.uniform(2500, 6000), erng.uniform(0, 2 * math.pi), line_wob * erng.standard_normal()
                        T = T + am * np.sin(2 * math.pi * cs / lam + ph)
            Fi = igrf_F(lat, lon, np.full(e.size, gps / 1000), np.full(e.size, epoch))
            Fr = Fi if ref_epoch is None else igrf_F(lat, lon, np.full(e.size, gps / 1000), np.full(e.size, ref_epoch))
            Ta = T + Fi - Fr + dc
            for q in range(e.size):
                fh.write(f"{E[q]:.1f} {N[q]:.1f} {lon[q]:.6f} {lat[q]:.6f} {fid} {B['alt']:.1f} {gps:.1f} {T[q] + Fi[q]:.3f} {Fr[q]:.3f} {Ta[q]:.3f} 2006/01/01\n")
                fid += 1
    return path

# --------------------------------------------------------------------------- pipeline


def process(path, cell=100.0, max_gap=None, mode="auto", epoch=2006.0, alt=1000.0, crs=None, up=200.0, crop=None, tension=0.25, log=print,
            level="none", micro=False, micro_lam=None, micro_amp=None, line_az=None, euler_si=None, euler_win=10, euler_tol=0.15, euler_up=200.0, nss_layer=True, d_up=0.0):
    """level: 'none' | 'dc' | 'linear' (nivelamento por linhas de controle, antes da grade);
    micro: micronivelamento da grade; euler_si: índice estrutural (None desliga Euler)."""
    t0 = time.time()
    sn = sniff(path)
    mp = sn["map"]
    pts, sha, blocks = read_points(path, sn, crs, crop)
    lat, lon = pts["_lat"], pts["_lon"]
    log(f"{os.path.basename(path)} · {len(lat)} pontos · {blocks} blocos Line/Tie · SHA-256 {sha}")
    max_gap = max_gap or 6 * cell
    meta = dict(file=os.path.abspath(path), sha256=sha, n_points=int(len(lat)), cell_m=cell, max_gap_m=max_gap, crs_in=crs or sn["crs"], crs_out="EPSG:31983", tension=tension, kind=sn["kind"])
    E, N = ll2utm(lat, lon, 23)
    layers = {}
    info = None

    def lines_info():
        lc = pts.get("line") if mp.get("line", -1) >= 0 else None
        return detect_lines(E, N, pts["_block"], pts["_blocks"], lc)[1]

    if sn["kind"] == "mag":
        if mode == "auto":
            mode = "recalc" if mp["magtot"] >= 0 else ("rebuild" if mp["magigrf"] >= 0 and mp["igrf"] >= 0 else "file")
        meta["mode"] = mode
        t = np.array([dec_year(s) for s in pts["date"]]) if mp["date"] >= 0 else np.full(len(lat), epoch)
        t = np.where(np.isfinite(t), t, epoch)
        h = pts["alt"] / 1000 if mp["alt"] >= 0 else np.full(len(lat), alt / 1000)
        h = np.where(np.isfinite(h), h, alt / 1000)
        if mode == "file":
            v = pts["magigrf"] if mp["magigrf"] >= 0 else pts["magtot"]
        else:
            Fi = igrf_lattice_F(lat, lon, h, t)
            v = (pts["magtot"] - Fi) if mode == "recalc" else (pts["magigrf"] + pts["igrf"] - Fi)
            if mp["igrf"] >= 0:
                dI = pts["igrf"] - Fi
                meta["igrf_file_minus_igrf14_nT"] = dict(mean=float(np.nanmean(dI)), std=float(np.nanstd(dI)), min=float(np.nanmin(dI)), max=float(np.nanmax(dI)))
                log(f"IGRF do arquivo − IGRF-14: média {np.nanmean(dI):.2f} nT, desvio {np.nanstd(dI):.2f} nT")
            meta["epoch"] = [float(t.min()), float(t.max())]
        if level and level != "none":
            info = lines_info()
            v, lst, _ = tie_level(E, N, v, info["lines"], linear=(level == "linear"))
            meta["levelling"] = {k: lst[k] for k in lst if not k.startswith(("shifts", "slopes"))}
            meta["levelling"].update(line_source=info["source"], line_az_deg=info["az"], line_spacing_m=info["spacing"])
            if lst.get("ok"):
                log(f"Nivelamento ({level}): {lst['n_lines']} linhas, {lst['n_ties']} controles, {lst['n_int']} cruzamentos · RMS do mis-tie {lst['rms_before']:.2f} → {lst['rms_after']:.2f} nT ({lst['reduction_pct']:.1f}% menor)")
            else:
                log("Nivelamento não aplicado: " + lst.get("reason", ""))
        G = grid_points(E, N, v, cell, max_gap, tension)
        log(f"Grade {G['nx']} × {G['ny']} · célula {cell} m · {G['iters']} iterações")
        if micro:
            info = info or lines_info()
            az = info["az"] if line_az is None else line_az
            sp = info["spacing"] if math.isfinite(info["spacing"]) else 4 * cell
            g2, rr, mi = decorrugate(G["full"], cell, az, sp, lam_c=micro_lam, amp=micro_amp)
            G["full"] = g2
            meta["microlevelling"] = dict(mi, line_az_deg=az, line_spacing_m=sp)
            log(f"Micronivelamento: λc {mi['lam_c']:.0f} m, |cos θ|^{mi['cos_pow']}, limite {mi['amp']:.2f} nT · RMS removido {mi['rms_removed']:.3f} nT")
        inc = dec = None
        if nss_layer:
            try:
                inc, dec = igrf_ID(float(np.mean(lat)), float(np.mean(lon)), float(np.median(h)), float(np.median(t)))
                meta["field_dir_deg"] = dict(I=inc, D=dec)
            except ImportError:
                inc = dec = None
        layers = mag_products(G["full"], cell, up, inc, dec, d_up)
        if euler_si is not None:
            Ssol = euler(G["full"], cell, G["x0"], G["y0"], si=euler_si, win=euler_win, tol=euler_tol, mask=G["mask"], pre_up=euler_up)
            meta["euler"] = dict(si=euler_si, window_cells=euler_win, tol=euler_tol, pre_up_m=euler_up, n=int(len(Ssol)), depth_median_m=float(np.median(Ssol[:, 2])) if len(Ssol) else None)
            G["euler"] = Ssol
            log(f"Euler: N = {euler_si}, janela {euler_win} células, tolerância {euler_tol:.0%} · {len(Ssol)} soluções")
    else:
        G = None
        for c in ("eth", "k", "eu", "ct"):
            if mp[c] >= 0:
                g = grid_points(E, N, pts[c], cell, max_gap, tension)
                G = G or g
                layers[c] = g["full"]
        if "eth" in layers and "k" in layers:
            layers["ratio"] = np.where(layers["k"] > 0.05, layers["eth"] / np.maximum(layers["k"], 1e-9), np.nan)
    for k in layers:
        layers[k] = np.where(G["mask"], layers[k], np.nan)
    meta.update(grid=dict(nx=G["nx"], ny=G["ny"], x0_center=G["x0"], y0_center_top=G["y0"], cell=cell), seconds=round(time.time() - t0, 2))
    return G, layers, meta


def write_outputs(out, G, layers, meta):
    os.makedirs(out, exist_ok=True)
    files = []
    for k, a in layers.items():
        p = os.path.join(out, f"{k}.asc")
        with open(p, "w") as fh:
            fh.write(f"ncols {G['nx']}\nnrows {G['ny']}\nxllcorner {G['x0'] - G['cell'] / 2:.3f}\nyllcorner {G['y0'] - (G['ny'] - 0.5) * G['cell']:.3f}\ncellsize {G['cell']}\nNODATA_value -99999\n")
            np.savetxt(fh, np.where(np.isfinite(a), a, -99999), fmt="%.6g")
        files.append(p)
        try:
            import tifffile
            tp = os.path.join(out, f"{k}.tif")
            x0, y0 = G["x0"] - G["cell"] / 2, G["y0"] + G["cell"] / 2
            geokeys = (1, 1, 0, 3, 1024, 0, 1, 1, 1025, 0, 1, 1, 3072, 0, 1, 31983)
            tifffile.imwrite(tp, np.where(np.isfinite(a), a, -99999).astype("float32"), extratags=[(33550, "d", 3, (G["cell"], G["cell"], 0.0)), (33922, "d", 6, (0, 0, 0, x0, y0, 0)), (34735, "H", len(geokeys), geokeys), (42113, "s", 0, "-99999")])
            files.append(tp)
        except ImportError:
            pass
    if G.get("euler") is not None and len(G["euler"]):
        p = os.path.join(out, "euler.csv")
        with open(p, "w") as fh:
            fh.write("E_m,N_m,prof_m,sigma_z_m,B_nT\n")
            for r in G["euler"]:
                fh.write(f"{r[0]:.1f},{r[1]:.1f},{r[2]:.1f},{r[3]:.1f},{r[4]:.3f}\n")
        files.append(p)
    meta["outputs"] = [os.path.basename(f) for f in files]
    with open(os.path.join(out, "lineage.json"), "w") as fh:
        json.dump(meta, fh, indent=2, ensure_ascii=False)
    return files

# --------------------------------------------------------------------------- verificações


def asa_centroid(a, offx, offy, mask=None):
    v = np.where(mask, a, np.nan) if mask is not None else a
    w = v - 0.5 * np.nanmax(v)
    w = np.where(np.isfinite(w) & (w > 0), w, 0)
    return float((w * offx).sum() / w.sum()), float((w * offy).sum() / w.sum())


def selftest(verbose=True, tmpdir=None):
    import tempfile
    R = []

    def ok(name, cond, det):
        R.append((name, bool(cond), det))
        if verbose:
            print(("OK  " if cond else "FAIL"), name, "|", det)

    # UTM contra pyproj (se houver)
    ref = [(-19.65, -46.94, 296590.823, 7826090.613), (-17.8, -48.2, 160715.372, 8029042.96), (-20.3, -45.0, 500000.0, 7755320.127), (-18.55, -47.37, 249837.6, 7947316.205)]
    la, lo, E0, N0 = (np.array(c) for c in zip(*ref))
    E, N = ll2utm(la, lo)
    la2, lo2 = utm2ll(E, N)
    du = float(np.max(np.hypot(E - E0, N - N0)))
    ok("UTM 23S contra pyproj (valores fixos)", du < 0.005 and np.max(np.abs(la2 - la)) < 1e-9, f"máx {du * 1000:.2f} mm")
    # IGRF: referência da literatura
    Fs = igrf_F(np.array([-19.65, -18.93]), np.array([-46.94, -46.85]), np.array([0.8, 0.8]), np.array([2005.5, 2005.5]))
    ok("IGRF-14 Serra Negra 2005,5 vs Louro (2013) 23.370 nT", abs(Fs[1] - 23370) < 50, f"F = {Fs[1]:.0f} nT (Δ {Fs[1] - 23370:.0f})")
    # prisma: fórmula fechada × dipolos
    B = TEST_BODY
    P = test_prism(B)
    pts = [(0, 0), (1500, 0), (0, -1800), (-2500, 2500), (600, 1300)]
    a = np.array([prism_T(x, y, 0.0, P) for x, y in pts])
    b = np.array([prism_dipoles(x, y, 0.0, P) for x, y in pts])
    ok("Prisma: fórmula fechada × soma de dipolos", np.max(np.abs(a - b)) / np.max(np.abs(a)) < 0.01, f"máx |Δ| {np.max(np.abs(a - b)):.3f} nT de {np.max(np.abs(a)):.0f} nT")
    # grade analítica: FFT, continuação, ASA
    cell, n = 100.0, 161
    off = (np.arange(n) - 80) * cell
    OE, ON = np.meshgrid(off, -off)  # linha 0 = norte
    T0 = prism_T(ON, OE, 0.0, P)
    Tup = prism_T(ON, OE, -200.0, P)
    Tz = (prism_T(ON, OE, 5.0, P) - prism_T(ON, OE, -5.0, P)) / 10
    L = mag_products(T0, cell, 200.0)
    sl = np.s_[20:-20, 20:-20]
    eU = np.sqrt(((L["up"] - Tup)[sl] ** 2).sum() / (Tup[sl] ** 2).sum())
    eZ = np.sqrt(((L["dz"] - Tz)[sl] ** 2).sum() / (Tz[sl] ** 2).sum())
    ok("Continuação ascendente +200 m (FFT) × modelo direto", eU < 0.02, f"erro RMS {eU * 100:.2f}%")
    ok("∂T/∂z (FFT) × diferença finita", eZ < 0.05, f"erro RMS {eZ * 100:.2f}%")
    im = np.unravel_index(np.argmax(L["asa"]), L["asa"].shape)
    oa = (OE[im], ON[im])
    cen_a = asa_centroid(L["asa"], OE, ON)
    tm = np.unravel_index(np.argmax(T0), T0.shape)
    ok("ASA sobre o corpo (modelo analítico)", abs(oa[0]) <= B["half"] + cell and abs(oa[1]) <= B["half"] + cell and math.hypot(*cen_a) <= 0.5 * B["half"],
       f"máx ASA a {math.hypot(*oa):.0f} m do centro; centroide a {math.hypot(*cen_a):.0f} m; máx TMI a {math.hypot(OE[tm], ON[tm]):.0f} m")
    # pipeline completo sobre XYZ sintético
    d = tmpdir or tempfile.mkdtemp()
    f = synth_xyz(os.path.join(d, "prisma_teste.xyz"), half=7000, ds=25)
    G, Ls, meta = process(f, cell=100, max_gap=600, up=200, log=(lambda s: None))
    A = np.where(G["mask"], Ls["asa"], np.nan)
    ix = np.unravel_index(np.nanargmax(A), A.shape)
    gx = G["x0"] + np.arange(G["nx"]) * G["cell"] - B["E"]
    gy = G["y0"] - np.arange(G["ny"]) * G["cell"] - B["N"]
    GX, GY = np.meshgrid(gx, gy)
    dpk = math.hypot(GX[ix], GY[ix])
    cen = asa_centroid(A, GX, GY, np.isfinite(A))
    dca = math.hypot(cen[0] - cen_a[0], cen[1] - cen_a[1])
    ok("ASA sobre o corpo · pipeline completo (XYZ sintético)", abs(GX[ix]) <= B["half"] + 100 and abs(GY[ix]) <= B["half"] + 100 and dca <= 150 and abs(meta["igrf_file_minus_igrf14_nT"]["mean"]) < 0.5,
       f"{meta['n_points']} pontos → {G['nx']}×{G['ny']}; máx ASA a {dpk:.0f} m do centro; centroide a {dca:.0f} m do analítico; IGRF arquivo−IGRF-14 {meta['igrf_file_minus_igrf14_nT']['mean']:.3f} nT")
    for r in selftest_extra(d, G, Ls, verbose=verbose):
        R.append(r)
    return R


REMANENT = dict(mi=45.0, md=60.0)  # magnetização remanente do teste do NSS (campo: I −28°, D −20°)


def selftest_extra(d, G0, L0, verbose=True):
    """Verificações do nivelamento, micronivelamento, NSS, Euler e sutura."""
    R = []

    def ok(name, cond, det):
        R.append((name, bool(cond), det))
        if verbose:
            print(("OK  " if cond else "FAIL"), name, "|", det)

    B = TEST_BODY
    # NSS × ASA, prisma com magnetização remanente
    P = dict(test_prism(B), **REMANENT)
    cell, n = 100.0, 161
    off = (np.arange(n) - 80) * cell
    OE, ON = np.meshgrid(off, -off)
    T = prism_T(ON, OE, 0.0, P)
    L = mag_products(T, cell, 0.0, B["I"], B["D"])
    ca, cn = asa_centroid(L["asa"], OE, ON), asa_centroid(L["nss"], OE, ON)
    kn = np.unravel_index(np.argmax(L["nss"]), T.shape)
    da, dn = math.hypot(*ca), math.hypot(*cn)
    ok("NSS sobre o centro · magnetização remanente", dn <= 0.1 * B["half"] and dn <= 0.25 * da and abs(OE[kn]) <= B["half"] and abs(ON[kn]) <= B["half"],
       f"M: I {P['mi']:+.0f}°, D {P['md']:+.0f}° (campo I {B['I']}°, D {B['D']}°) · centroide do NSS a {dn:.0f} m do centro, da ASA a {da:.0f} m")
    # nivelamento por linhas de controle
    f1 = synth_xyz(os.path.join(d, "prisma_nivel.xyz"), half=7000, ds=25, line_dc=20.0, line_wob=1.0)
    G1, L1, m1 = process(f1, cell=100, max_gap=600, up=0, level="dc", log=(lambda s: None))
    lv = m1["levelling"]
    ok("Nivelamento por linhas de controle (DC)", lv["ok"] and lv["reduction_pct"] > 90,
       f"{lv['n_lines']} linhas × {lv['n_ties']} controles, {lv['n_int']} cruzamentos · RMS do mis-tie {lv['rms_before']:.2f} → {lv['rms_after']:.2f} nT ({lv['reduction_pct']:.1f}% menor)")
    # micronivelamento
    G2, L2, m2 = process(f1, cell=100, max_gap=600, up=0, level="dc", micro=True, log=(lambda s: None))
    m = G0["mask"]
    mi = m2["microlevelling"]
    b1 = corrugation_rms(G1["full"] - G0["full"], 100, mi["line_az_deg"], mi["lam_c"], mask=m)
    b2 = corrugation_rms(G2["full"] - G0["full"], 100, mi["line_az_deg"], mi["lam_c"], mask=m)
    ra = float(np.nanmax(L2["asa"]) / np.nanmax(L1["asa"]))
    ok("Micronivelamento (decorrugação)", b2 < 0.65 * b1 and abs(ra - 1) < 0.02,
       f"erro na banda de listras (λ⊥ < {mi['lam_c']:.0f} m) {b1:.2f} → {b2:.2f} nT ({100 * (1 - b2 / b1):.0f}% menor) · limite {mi['amp']:.2f} nT · máx. da ASA muda {100 * (ra - 1):+.2f}%")
    # Euler
    S = euler(G0["full"], 100, G0["x0"], G0["y0"], si=1.0, win=10, tol=0.15, mask=G0["mask"], pre_up=200.0)
    r = np.hypot(S[:, 0] - B["E"], S[:, 1] - B["N"])
    near = S[r < 1.5 * 2 * B["half"]]
    zt = B["top"]
    zm = float(np.median(near[:, 2])) if len(near) else float("nan")
    ok("Euler · topo do prisma (N = 1)", len(near) >= 5 and abs(zm - zt) <= 0.2 * zt,
       f"{len(S)} soluções, {len(near)} a menos de 1,5 km do corpo · profundidade mediana {zm:.0f} m abaixo do sensor (topo em {zt:.0f} m, {100 * (zm - zt) / zt:+.0f}%)")
    # sutura
    fa = synth_xyz(os.path.join(d, "sutura_a.xyz"), ext=(-7000, 1400, -6000, 6000), ds=25)
    fb = synth_xyz(os.path.join(d, "sutura_b.xyz"), ext=(-1400, 7000, -6000, 6000), ds=25, ref_epoch=2011.0, dc=37.0, seed=8)
    GA, LA, _ = process(fa, cell=100, max_gap=600, up=0, log=(lambda s: None))
    GB, LB, _ = process(fb, cell=100, max_gap=600, up=0, mode="file", log=(lambda s: None))
    Gs, out, U, st = stitch(GA, GA["full"], GB, GB["full"], plane=True)
    gx = Gs["x0"] + np.arange(Gs["nx"]) * Gs["cell"] - B["E"]
    gy = Gs["y0"] - np.arange(Gs["ny"]) * Gs["cell"] - B["N"]
    GX, GY = np.meshgrid(gx, gy)
    e = (out - prism_T(GY, GX, 0.0, test_prism(B)))[Gs["mask"]]
    ok("Sutura de dois levantamentos (DC + plano)", st["rms_after"] < 0.01 * st["rms_diff_before"] and abs(e.mean()) < 0.1 and np.isfinite(U[Gs["mask"]]).all(),
       f"B reduzido com IGRF de 2011 e +37 nT · diferença na sobreposição ({st['overlap_km2']:.0f} km²) {st['mean_diff_before']:.1f} ± {st['rms_diff_before']:.1f} → RMS {st['rms_after']:.2f} nT · plano {st['coef'][1]:.3f} nT/km (E), {st['coef'][2]:.3f} nT/km (N) · costura − modelo: média {e.mean():+.2f} nT")
    return R


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("process", help="processa um XYZ/CSV")
    p.add_argument("file")
    p.add_argument("--cell", type=float, default=100.0)
    p.add_argument("--max-gap", type=float, default=None, help="distância máxima ao dado para manter a célula (m); padrão 6 células")
    p.add_argument("--mode", choices=["auto", "recalc", "rebuild", "file"], default="auto", help="recalc: total − IGRF-14; rebuild: MAGIGRF + IGRF(arquivo) − IGRF-14; file: anomalia do arquivo")
    p.add_argument("--epoch", type=float, default=2006.0, help="época decimal quando não há coluna de data")
    p.add_argument("--alt", type=float, default=1000.0, help="altitude elipsoidal nominal (m) quando não há coluna GPS")
    p.add_argument("--crs", choices=list(CRS), default=None)
    p.add_argument("--up", type=float, default=200.0, help="continuação ascendente (m); 0 desliga")
    p.add_argument("--dup", type=float, default=100.0, help="derivadas sobre o campo continuado para cima (m); 0 = sem filtro")
    p.add_argument("--crop", type=float, nargs=4, metavar=("LAT0", "LAT1", "LON0", "LON1"))
    p.add_argument("--level", choices=["none", "dc", "linear"], default="none", help="nivelamento por linhas de controle")
    p.add_argument("--micro", action="store_true", help="micronivelamento (decorrugação) da grade")
    p.add_argument("--micro-lam", type=float, default=None, help="corte λc (m); padrão 4 × espaçamento entre linhas")
    p.add_argument("--micro-amp", type=float, default=None, help="limite de amplitude (nT); padrão 3 σ robusto do resíduo")
    p.add_argument("--euler-si", type=float, default=None, help="índice estrutural para Euler (0, 0,5, 1, 2, 3); omitido desliga")
    p.add_argument("--euler-win", type=int, default=10, help="janela de Euler (células)")
    p.add_argument("--euler-up", type=float, default=200.0, help="continuação para cima antes de Euler (m)")
    p.add_argument("--out", default="saida_ita")
    t = sp.add_parser("stitch", help="costura dois XYZ/CSV (o primeiro é a referência)")
    t.add_argument("a")
    t.add_argument("b")
    t.add_argument("--cell", type=float, default=100.0)
    t.add_argument("--max-gap", type=float, default=None)
    t.add_argument("--mode-a", choices=["auto", "recalc", "rebuild", "file"], default="auto")
    t.add_argument("--mode-b", choices=["auto", "recalc", "rebuild", "file"], default="auto")
    t.add_argument("--dc-only", action="store_true", help="só DC (sem plano)")
    t.add_argument("--up", type=float, default=200.0)
    t.add_argument("--out", default="saida_sutura")
    s = sp.add_parser("synth", help="gera o XYZ sintético de teste")
    s.add_argument("--out", default="prisma_teste.xyz")
    s.add_argument("--half", type=float, default=10000)
    sp.add_parser("selftest", help="roda as verificações")
    a = ap.parse_args(argv)
    if a.cmd == "synth":
        print(synth_xyz(a.out, half=a.half))
    elif a.cmd == "selftest":
        R = selftest()
        sys.exit(0 if all(r[1] for r in R) else 1)
    elif a.cmd == "stitch":
        GA, LA, ma = process(a.a, a.cell, a.max_gap, a.mode_a, up=0)
        GB, LB, mb = process(a.b, a.cell, a.max_gap, a.mode_b, up=0)
        G, out, U, st = stitch(GA, GA["full"], GB, GB["full"], plane=not a.dc_only)
        fd = ma.get("field_dir_deg") or {}
        L = mag_products(G["full"], G["cell"], a.up, fd.get("I"), fd.get("D"))
        L["sutura_incerteza"] = U
        for k in L:
            L[k] = np.where(G["mask"], L[k], np.nan)
        meta = dict(a=ma, b=mb, stitch=st, grid=dict(nx=G["nx"], ny=G["ny"], x0_center=G["x0"], y0_center_top=G["y0"], cell=G["cell"]))
        files = write_outputs(a.out, G, L, meta)
        print(f"sobreposição {st['overlap_km2']:.1f} km² · diferença {st['mean_diff_before']:.2f} ± {st['rms_diff_before']:.2f} nT → RMS {st['rms_after']:.3f} nT")
        print("saídas:", ", ".join(os.path.basename(f) for f in files))
    else:
        G, L, meta = process(a.file, a.cell, a.max_gap, a.mode, a.epoch, a.alt, a.crs, a.up, a.crop, level=a.level, micro=a.micro, micro_lam=a.micro_lam, micro_amp=a.micro_amp,
                             euler_si=a.euler_si, euler_win=a.euler_win, euler_up=a.euler_up, d_up=a.dup)
        files = write_outputs(a.out, G, L, meta)
        if meta.get("levelling", {}).get("ok"):
            lv = meta["levelling"]
            print(f"nivelamento: RMS do mis-tie {lv['rms_before']:.3f} → {lv['rms_after']:.3f} nT ({lv['reduction_pct']:.1f}%)")
        for k, v in L.items():
            print(f"{k:8s} min {np.nanmin(v):10.4g}  p50 {np.nanmedian(v):10.4g}  max {np.nanmax(v):10.4g}")
        print("saídas:", ", ".join(os.path.basename(f) for f in files))


if __name__ == "__main__":
    main()
