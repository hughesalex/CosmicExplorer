# Orient the simulated box so its big knots land on the real superclusters beyond the 2MRS
# survey depth, pick a thinned, density-biased sample of particles, encode it for the page.
import numpy as np, sys, json, itertools
from common import *

d = sys.argv[1]; L = float(sys.argv[2]); NTARGET = int(sys.argv[3])
pos = np.load(f'{d}/pos.npy').astype(np.float64); rho = np.load(f'{d}/rho.npy'); NM = rho.shape[0]
rng = np.random.default_rng(7)

def smooth(field, sig):
    k = np.fft.fftfreq(NM, L / NM) * 2 * np.pi; kz = np.fft.rfftfreq(NM, L / NM) * 2 * np.pi
    K2 = k[:, None, None]**2 + k[None, :, None]**2 + kz[None, None, :]**2
    return np.fft.irfftn(np.fft.rfftn(field) * np.exp(-0.5 * K2 * sig * sig), s=field.shape)
mean = rho.mean()
S6 = np.log(smooth(rho, 6.0) / mean + 0.05)
S15 = smooth(rho, 15.0) / mean

def lookup(F, p):  # p (...,3) Mpc/h, periodic, nearest cell (good enough after smoothing)
    i = np.floor(p / (L / NM)).astype(np.int64) % NM
    return F[i[..., 0], i[..., 1], i[..., 2]]

# targets in app coordinates (ly), converted to Mpc/h
def z2(z): return chi_of_z(z)[0]
T_pos = {
  'Shapley': radec(201.98, -31.5, 6.5e8), 'Hercules': radec(241.3, 17.7, 5.0e8),
  'SloanGW': radec(195, 3, z2(0.073)), 'Horologium': radec(49, -50, 9.0e8),
}
T_void = {'Bootes': radec(218, 46, 7.0e8)}
tp = np.array(list(T_pos.values())) / MPCH_LY; tv = np.array(list(T_void.values())) / MPCH_LY
rots = rotations24()
best = (-1e9, None, None)
O = rng.uniform(0, L, (40000, 3))
for ri, M in enumerate(rots):
    # app = M @ (p - O)  =>  p = O + M.T @ app
    pt = O[:, None, :] + (tp @ M)[None]      # (nO, nt, 3); tp @ M == (M.T @ tp.T).T
    pv = O[:, None, :] + (tv @ M)[None]
    s = lookup(S6, pt).sum(1) - 1.5 * np.log(lookup(S15, pv) + 0.05).sum(1)
    j = np.argmax(s)
    if s[j] > best[0]: best = (s[j], ri, O[j])
score, ri, O0 = best; M = rots[ri]
print('best score', score, 'rot', ri, 'origin', O0)
print('target smoothed overdensities', np.exp(lookup(S6, O0 + tp @ M)) - 0.05, 'void', lookup(S15, O0 + tv @ M))

CUTS = [float(x) for x in sys.argv[7].split(',')] if len(sys.argv) > 7 else [0.5, 1.2, 2.0]
# particles relative to the observer, in app coordinates (ly); the box is periodic, so tile it
RMAX = float(sys.argv[6]) if len(sys.argv) > 6 else 1.7e9
RIN0, RIN1 = 3.0e8, 5.5e8   # survey takes over inside; sim fades in across this shell
BIAS = float(sys.argv[4]) if len(sys.argv) > 4 else 0.9
NPS = round(len(pos) ** (1 / 3)); JIT = float(sys.argv[5]) if len(sys.argv) > 5 else 0.35
loc = np.log10(lookup(smooth(rho, 1.0), pos) / mean + 0.1)
rl = 10 ** loc; PK = float(sys.argv[8]) if len(sys.argv) > 8 else 8
# galaxies favour filaments and knots over voids, but a big cluster holds far fewer galaxies per
# unit mass than its share of dark-matter particles, so thin the cores out again
bias = np.minimum(rl, PK) ** BIAS * np.minimum(1, PK / rl) ** 0.55
rel0 = (pos - O0 + L / 2) % L - L / 2
nimg = int(np.ceil(RMAX / MPCH_LY / L + 0.5))
W, IDX, APP = [], [], []
for off in itertools.product(range(-nimg, nimg + 1), repeat=3):
    app = (rel0 + np.array(off) * L) @ M.T * MPCH_LY
    r = np.linalg.norm(app, axis=1); m = (r < RMAX) & (r > RIN0)
    if not m.any(): continue
    W.append(np.clip((r[m] - RIN0) / (RIN1 - RIN0), 0, 1) * bias[m]); IDX.append(np.nonzero(m)[0]); APP.append(app[m].astype(np.float32))
w = np.concatenate(W); idx = np.concatenate(IDX); app = np.concatenate(APP); del W, APP
p = w * NTARGET / w.sum()
keep = rng.random(len(p)) < p
pts = app[keep] + rng.normal(0, JIT * L / NPS * MPCH_LY, (keep.sum(), 3)); lc = loc[idx[keep]]   # hide the starting lattice in sparse regions
cls = np.digitize(lc, CUTS)   # 0 void/sheet ... 3 cluster core
print('kept', keep.sum(), 'class counts', np.bincount(cls), 'RMAX ly', RMAX)
b64, n_raw, n_def = encode(pts, RMAX, cls)
print('bytes raw', n_raw, 'deflated', n_def, 'b64', len(b64))
open(f'{d}/sim.b64', 'w').write(b64)
json.dump({'RMAX': RMAX, 'rot': ri, 'origin': O0.tolist(), 'L': L}, open(f'{d}/sim.json', 'w'))
np.save(f'{d}/pts.npy', pts.astype(np.float32)); np.save(f'{d}/cls.npy', cls)
