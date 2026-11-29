# Small particle-mesh N-body simulation of a LCDM universe, used to give Cosmic Explorer a
# statistically realistic cosmic web. Writes final particle positions (Mpc/h) to pos.npy.
import numpy as np, time, sys, scipy.fft as sfft

OM, OL, h, ns, sigma8, Ob = 0.31, 0.69, 0.677, 0.965, 0.81, 0.049
L = float(sys.argv[1]) if len(sys.argv) > 1 else 720.0   # box, Mpc/h
NP = int(sys.argv[2]) if len(sys.argv) > 2 else 256        # particles per side
NM = int(sys.argv[3]) if len(sys.argv) > 3 else 384        # mesh per side
SEED = int(sys.argv[4]) if len(sys.argv) > 4 else 20261129
rng = np.random.default_rng(SEED)

def Hf(a): return np.sqrt(OM / a**3 + OL)
def growth(a):
    x = np.linspace(1e-6, a, 20001); y = 1 / (x * Hf(x))**3
    return 2.5 * OM * Hf(a) * np.trapezoid(y, x)
D1 = growth(1.0)
def D(a): return growth(a) / D1
def fgrow(a): return (OM / a**3 / Hf(a)**2) ** 0.55

def T_EH(k):  # Eisenstein & Hu 1998 no-wiggle, k in h/Mpc
    om = OM * h * h; fb = Ob / OM; theta = 2.7255 / 2.7
    s = 44.5 * np.log(9.83 / om) / np.sqrt(1 + 10 * (Ob * h * h) ** 0.75)
    aG = 1 - 0.328 * np.log(431 * om) * fb + 0.38 * np.log(22.3 * om) * fb * fb
    kk = k * h
    G = OM * h * (aG + (1 - aG) / (1 + (0.43 * kk * s) ** 4))
    q = k * theta**2 / G
    L0 = np.log(2 * np.e + 1.8 * q); C0 = 14.2 + 731 / (1 + 62.5 * q)
    return L0 / (L0 + C0 * q * q)
def Pk_un(k): return k**ns * T_EH(k) ** 2
kk = np.logspace(-4, 2, 4000); W = lambda x: 3 * (np.sin(x) - x * np.cos(x)) / x**3
s8 = np.trapezoid(Pk_un(kk) * W(kk * 8) ** 2 * kk**2, kk) / (2 * np.pi**2)
A = sigma8**2 / s8
Pk = lambda k: A * Pk_un(k)

# --- initial conditions (Zel'dovich) on the particle grid
t0 = time.time()
kf = 2 * np.pi / L
k1 = np.fft.fftfreq(NP, 1 / NP) * kf; kz1 = np.fft.rfftfreq(NP, 1 / NP) * kf
KX, KY, KZ = np.meshgrid(k1, k1, kz1, indexing='ij')
K2 = KX**2 + KY**2 + KZ**2; K2[0, 0, 0] = 1
white = np.fft.rfftn(rng.standard_normal((NP, NP, NP)))
# white noise rfftn has variance NP^3 per mode; delta_k(DFT) = sqrt(P/V)*NP^3*gauss
dk = white / NP**1.5 * np.sqrt(Pk(np.sqrt(K2)) / L**3) * NP**3
dk[0, 0, 0] = 0
psi = [np.fft.irfftn(1j * Kc / K2 * dk, s=(NP, NP, NP)).astype(np.float32) for Kc in (KX, KY, KZ)]
del KX, KY, KZ, K2, white, dk
print('ICs', time.time() - t0, 'psi rms', [float(p.std()) for p in psi], flush=True)
q = (np.indices((NP, NP, NP)).reshape(3, -1).T.astype(np.float64) + 0.5) * (L / NP)
ai = 0.02
Di = D(ai)
pos = q + Di * np.stack([p.ravel() for p in psi], 1)
mom = (ai**2 * Hf(ai) * fgrow(ai) * Di) * np.stack([p.ravel() for p in psi], 1)  # p = a^2 dx/dt (H0=1)
del psi, q
pos %= L

# --- PM machinery
k1 = np.fft.fftfreq(NM, 1 / NM) * kf; kz1 = np.fft.rfftfreq(NM, 1 / NM) * kf
KX, KY, KZ = np.meshgrid(k1.astype(np.float32), k1.astype(np.float32), kz1.astype(np.float32), indexing='ij')
K2 = KX**2 + KY**2 + KZ**2; K2[0, 0, 0] = 1
sinc = lambda x: np.sinc(x / np.pi)
cell = L / NM
Wc = (sinc(KX * cell / 2) * sinc(KY * cell / 2) * sinc(KZ * cell / 2)) ** 2
GREEN = (-1.5 * OM / K2 / Wc**2).astype(np.float32)   # phi_k = GREEN * delta_k / a (smooth the CIC both ways)
GREEN[0, 0, 0] = 0
del Wc
NPART = pos.shape[0]

def cic_weights(p):
    g = p / cell - 0.5
    i0 = np.floor(g).astype(np.int64); d = (g - i0).astype(np.float32)
    return i0 % NM, d

def deposit(i0, d):
    rho = np.zeros(NM**3, np.float32)
    for ox in (0, 1):
        wx = d[:, 0] if ox else 1 - d[:, 0]; ix = (i0[:, 0] + ox) % NM
        for oy in (0, 1):
            wy = d[:, 1] if oy else 1 - d[:, 1]; iy = (i0[:, 1] + oy) % NM
            for oz in (0, 1):
                wz = d[:, 2] if oz else 1 - d[:, 2]; iz = (i0[:, 2] + oz) % NM
                rho += np.bincount((ix * NM + iy) * NM + iz, weights=wx * wy * wz, minlength=NM**3).astype(np.float32)
    return rho.reshape(NM, NM, NM)

def interp(field, i0, d):
    f = field.ravel(); out = np.zeros(i0.shape[0], np.float32)
    for ox in (0, 1):
        wx = d[:, 0] if ox else 1 - d[:, 0]; ix = (i0[:, 0] + ox) % NM
        for oy in (0, 1):
            wy = d[:, 1] if oy else 1 - d[:, 1]; iy = (i0[:, 1] + oy) % NM
            for oz in (0, 1):
                wz = d[:, 2] if oz else 1 - d[:, 2]; iz = (i0[:, 2] + oz) % NM
                out += wx * wy * wz * f[(ix * NM + iy) * NM + iz]
    return out

def accel(p, a):
    i0, d = cic_weights(p)
    rho = deposit(i0, d)
    delta = rho / (NPART / NM**3) - 1
    phik = sfft.rfftn(delta, workers=4) * GREEN / a
    acc = np.empty_like(p)
    for c, Kc in enumerate((KX, KY, KZ)):
        g = sfft.irfftn(-1j * Kc * phik, s=(NM, NM, NM), workers=4).astype(np.float32)
        acc[:, c] = interp(g, i0, d)   # g = -grad(phi)
    return acc, rho

def integ(f, a0, a1, n=200):
    x = np.linspace(a0, a1, n); return np.trapezoid(f(x), x)
drift_k = lambda a0, a1: integ(lambda a: 1 / (a**3 * Hf(a)), a0, a1)
kick_k = lambda a0, a1: integ(lambda a: 1 / (a * Hf(a)), a0, a1)

steps = list(np.exp(np.linspace(np.log(ai), np.log(0.1), 9))) + list(np.linspace(0.1, 1.0, 37)[1:])
acc, _ = accel(pos, steps[0])
for s in range(len(steps) - 1):
    a0, a1 = steps[s], steps[s + 1]; am = 0.5 * (a0 + a1)
    mom += acc * kick_k(a0, am)
    pos += mom * drift_k(a0, a1); pos %= L
    acc, rho = accel(pos, a1)
    mom += acc * kick_k(am, a1)
    print(f'step {s+1}/{len(steps)-1} a={a1:.3f} t={time.time()-t0:.0f}s max rho/mean {rho.max()/(NPART/NM**3):.0f}', flush=True)

np.save('pos.npy', pos.astype(np.float32))
np.save('rho.npy', rho)
print('done', time.time() - t0)
