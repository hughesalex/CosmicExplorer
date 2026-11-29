# 2MRS (Huchra et al. 2012) galaxies -> 3D positions for the page:
#  * redshift -> comoving distance (same cosmology as the app)
#  * squash "fingers of God" (cluster velocity dispersion smears clusters along the line of sight)
#  * fill the Galactic-plane zone of avoidance by mirroring the strips just above and below it
#  * selection function (flux limit) measured so the page can compensate brightness with distance
import numpy as np, sys, json
from scipy.spatial import cKDTree
from common import *

raw = np.fromfile(sys.argv[1], np.uint8).reshape(-1, 8)
l = raw[:, 0:2].copy().view('<u2')[:, 0] / 65535 * 360
b = raw[:, 2:4].copy().view('<i2')[:, 0] / 32767 * 90
v = raw[:, 4:6].copy().view('<u2')[:, 0].astype(float)
T = raw[:, 6].view(np.int8).astype(int)        # ZCAT type code; <= 0 means E/S0
early = T <= 0
print('galaxies', len(l), 'early fraction', early.mean())

zz = v / C_KMS
zgrid = np.linspace(0, 0.25, 2001); cgrid = chi_of_z(zgrid)
r = np.interp(zz, zgrid, cgrid)                  # ly
dirs = galLB(l, b, 1.0)
P = dirs * r[:, None]

# --- selection function n(r) (galaxies per ly^3), smoothed
edges = np.linspace(0, 8e8, 81); cnt, _ = np.histogram(r, edges)
vol = 4 / 3 * np.pi * (edges[1:]**3 - edges[:-1]**3) * 0.91  # ~91% of sky outside the ZoA mask
nr = cnt / vol; rc = 0.5 * (edges[1:] + edges[:-1])
# fit n(r) = n0 * exp(-(r/rs)^g) on 4e7..6e8 ly
from scipy.optimize import curve_fit
ok = (rc > 4e7) & (rc < 6e8) & (cnt > 0)
f = lambda x, ln0, rs, g: ln0 - (x / rs) ** g
(ln0, rs, g), _ = curve_fit(f, rc[ok], np.log(nr[ok]), p0=[np.log(nr[ok][0]), 2e8, 1.5], maxfev=20000)
print('selection fit: n0 %.3g  rs %.4g ly  g %.3f' % (np.exp(ln0), rs, g))
for x in (5e7, 1e8, 2e8, 3e8, 4e8, 5e8, 6e8): print('  r=%.0e  rel density %.3f' % (x, np.exp(-(x / rs) ** g)))

# --- fingers of God: anisotropic friends-of-friends in redshift space
nsel = np.exp(ln0 - (r / rs) ** g)
scale = (nsel / np.exp(ln0)) ** (-1 / 3)        # links grow as the sample thins
bperp = 0.45 * MPCH_LY * np.minimum(scale, 4)    # ~0.45 Mpc/h nearby
bpar = 6 * bperp
tree = cKDTree(P)
pairs = tree.query_pairs(float(bpar.max()), output_type='ndarray')
i, j = pairs[:, 0], pairs[:, 1]
dvec = P[j] - P[i]; los = (dirs[i] + dirs[j]); los /= np.linalg.norm(los, axis=1)[:, None]
dpar = np.abs((dvec * los).sum(1)); dperp = np.linalg.norm(dvec - (dvec * los).sum(1)[:, None] * los, axis=1)
bp = 0.5 * (bperp[i] + bperp[j]); bl = 0.5 * (bpar[i] + bpar[j])
link = (dperp < bp) & (dpar < bl)
i, j = i[link], j[link]
parent = np.arange(len(P))
def find(x):
    while parent[x] != x: parent[x] = parent[parent[x]]; x = parent[x]
    return x
for a, c in zip(i.tolist(), j.tolist()):
    ra, rb = find(a), find(c)
    if ra != rb: parent[ra] = rb
roots = np.array([find(x) for x in range(len(P))])
u, inv, counts = np.unique(roots, return_inverse=True, return_counts=True)
Q = P.copy(); ngroups = 0
for gi in np.nonzero(counts >= 4)[0]:
    m = np.nonzero(inv == gi)[0]; c = P[m].mean(0); rcen = np.linalg.norm(c); dc = c / rcen
    rr = r[m] - rcen
    perp = P[m] - (P[m] @ dc)[:, None] * dc
    sperp = np.sqrt(((perp - perp.mean(0)) ** 2).sum(1).mean() / 2) + 1e5
    spar = rr.std() + 1e5
    k = min(1.0, 1.3 * sperp / spar)
    newr = rcen + (r[m] - rcen) * k
    Q[m] = dirs[m] * newr[:, None]; ngroups += 1
print('groups squashed', ngroups, 'members', counts[counts >= 4].sum(), 'largest', np.sort(counts)[-8:])
r2 = np.linalg.norm(Q, axis=1)

# --- zone of avoidance fill: copy galaxies from 10<|b|<20 (same side, same l) mirrored into |b|<10
ZB = np.where((l > 30) & (l < 330), 5.0, 8.0) + 2.0   # where the survey becomes complete again
keep = np.abs(b) >= ZB
src = keep & (np.abs(b) < 2 * ZB)
bb = b[src]; lb = l[src]
bnew = np.sign(bb) * (2 * ZB[src] - np.abs(bb))     # mirror about |b| = ZB
fill = galLB(lb, bnew, r2[src])
print('kept', keep.sum(), 'zoa fill', len(fill))

pts = np.concatenate([Q[keep], fill]); cls = np.concatenate([early[keep].astype(int), 2 + early[src].astype(int)])
rr = np.linalg.norm(pts, axis=1)
RMAXR = 6.5e8
m = (rr > 5e6) & (rr < RMAXR)
pts, cls = pts[m], cls[m]
print('final', len(pts))
b64, n_raw, n_def = encode(pts, RMAXR, cls)
print('bytes raw', n_raw, 'deflated', n_def, 'b64', len(b64))
open('2mrs.b64', 'w').write(b64)
json.dump({'rs': rs, 'g': g, 'RMAX': RMAXR, 'n': int(len(pts))}, open('2mrs.json', 'w'))
np.save('2mrs_pts.npy', pts.astype(np.float32)); np.save('2mrs_cls.npy', cls)
