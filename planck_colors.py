"""Screenshot-derived color scale; approximate, not the official transfer function.
Values are magnitudes in microkelvin CMB. Q/U signs are not shown.
Keep planck_palette.npy beside this module.
"""
from pathlib import Path
import numpy as np

_palette = np.load(Path(__file__).with_name('planck_palette.npy')).astype(float)
_ticks = np.array([1., 10., 100., 1000., 3000.])
_positions = np.array([0., 153., 345., 537., 628.])

def planck_rgba(values, valid=None):
    values = np.asarray(values)
    good = np.isfinite(values)
    if valid is not None:
        good &= np.asarray(valid, dtype=bool)
    magnitude = np.clip(np.abs(np.where(good, values, 1.)), 1., 3000.)
    # Match labeled positions exactly; interpolate logarithmically between ticks.
    x = np.interp(np.log10(magnitude), np.log10(_ticks), _positions)
    lower = np.floor(x).astype(int)
    upper = np.minimum(lower + 1, len(_palette)-1)
    weight = (x-lower)[..., None]
    rgb = _palette[lower]*(1-weight)+_palette[upper]*weight
    rgba = np.empty(values.shape+(4,), dtype=np.uint8)
    rgba[..., :3] = np.clip(np.rint(rgb), 0, 255).astype(np.uint8)
    rgba[..., 3] = 255
    rgba[~good] = [7, 14, 24, 255]
    return rgba
