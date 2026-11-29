# Quick additive-splat render of a point set to PNG, to judge the look before embedding.
import numpy as np, sys
from PIL import Image
def render(pts, out, half, size=900, slab=None, alpha=None, axes=(0, 1)):
    p = pts
    a = np.ones(len(p)) if alpha is None else alpha
    if slab is not None:
        o = 3 - sum(axes); m = np.abs(p[:, o]) < slab; p = p[m]; a = a[m]
    img = np.zeros((size, size))
    ix = ((p[:, axes[0]] / half + 1) / 2 * size).astype(int); iy = ((1 - (p[:, axes[1]] / half + 1) / 2) * size).astype(int)
    ok = (ix >= 0) & (ix < size) & (iy >= 0) & (iy < size)
    np.add.at(img, (iy[ok], ix[ok]), a[ok])
    # small blur
    k = np.array([.25, .5, .25]); img = np.apply_along_axis(lambda r: np.convolve(r, k, 'same'), 0, img); img = np.apply_along_axis(lambda r: np.convolve(r, k, 'same'), 1, img)
    img = 1 - np.exp(-img * 1.2)
    Image.fromarray((np.clip(img, 0, 1) ** 0.8 * 255).astype(np.uint8)).save(out)
if __name__ == '__main__':
    pts = np.load(sys.argv[1]); half = float(sys.argv[2])
    render(pts, sys.argv[3], half, slab=float(sys.argv[4]) if len(sys.argv) > 4 else None)
