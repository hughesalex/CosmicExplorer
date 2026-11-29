import numpy as np, zlib, base64, itertools

D2R = np.pi / 180
OM, OL, OR = 0.31, 0.69, 9.1e-5
H0_KMS = 67.7; h = 0.677
C_KMS = 299792.458
HUBBLE_LEN = 1 / (67.7 / 3.0856775814913673e19 * 365.25 * 86400)  # ly, as in the app (YEAR_S Julian)
MPCH_LY = 3.2615637771e6 / h   # 1 Mpc/h in ly

def chi_of_z(z):
    z = np.atleast_1d(np.asarray(z, float)); out = np.empty_like(z)
    for i, zz in enumerate(z):
        x = np.linspace(0, np.log1p(zz), 2001); q = np.exp(x)
        out[i] = HUBBLE_LEN * np.trapezoid(q / np.sqrt(OR * q**4 + OM * q**3 + OL), x)
    return out

EQ2GAL = np.array([[-0.0548755604, -0.8734370902, -0.4838350155], [0.4941094279, -0.4448296300, 0.7469822445], [-0.8676661490, -0.1980763734, 0.4559837762]])
def radec(ra, dec, d):
    a, b = ra * D2R, dec * D2R
    v = np.array([np.cos(b) * np.cos(a), np.cos(b) * np.sin(a), np.sin(b)])
    return EQ2GAL @ v * d
def galLB(l, b, d):
    l, b = l * D2R, b * D2R
    return np.stack([np.cos(b) * np.cos(l) * d, np.cos(b) * np.sin(l) * d, np.sin(b) * d], -1)

def rotations24():
    out = []
    for perm in itertools.permutations(range(3)):
        for signs in itertools.product((1, -1), repeat=3):
            M = np.zeros((3, 3))
            for i in range(3): M[i, perm[i]] = signs[i]
            if np.linalg.det(M) > 0: out.append(M)
    return out

def part1by2(x):
    x = x.astype(np.uint64) & 0x3ff
    x = (x | (x << 16)) & 0x030000FF
    x = (x | (x << 8)) & 0x0300F00F
    x = (x | (x << 4)) & 0x030C30C3
    x = (x | (x << 2)) & 0x09249249
    return x

def encode(points, half, extra=None):
    """points (N,3) in ly within cube [-half, half]; extra: optional 0..3 per point.
    Returns base64 of raw-deflated [u32 n][varint morton deltas][packed 2-bit extras]."""
    q = np.clip(np.floor((points / half + 1) / 2 * 1024), 0, 1023).astype(np.uint64)
    m = part1by2(q[:, 0]) | (part1by2(q[:, 1]) << 1) | (part1by2(q[:, 2]) << 2)
    order = np.argsort(m, kind='stable'); m = m[order]
    d = np.diff(np.concatenate([[0], m.astype(np.int64)]))
    out = bytearray(np.uint32(len(m)).tobytes())
    for v in d.tolist():
        while v >= 128: out.append((v & 127) | 128); v >>= 7
        out.append(v)
    if extra is not None:
        e = np.asarray(extra)[order].astype(np.uint8)
        e = np.concatenate([e, np.zeros((-len(e)) % 4, np.uint8)]).reshape(-1, 4)
        out += bytes((e[:, 0] | (e[:, 1] << 2) | (e[:, 2] << 4) | (e[:, 3] << 6)).tolist())
    c = zlib.compressobj(9, zlib.DEFLATED, -15)
    raw = c.compress(bytes(out)) + c.flush()
    return base64.b64encode(raw).decode(), len(out), len(raw)
