"""Windows: pip install numpy pillow astropy astropy-healpix

Q, U and P share one screenshot-calibrated scale (1 to 3000 uK_CMB).
Values below 1, including negative Q/U, use the blue endpoint; no abs().
No coordinate rotation or isotropic beam smoothing is performed.
"""
from pathlib import Path
import argparse
import json
import numpy as np
from PIL import Image
from astropy.io import fits
from astropy_healpix import HEALPix
import astropy.units as units

# パスを直接指定して実行したい場合はここを書き換える(相対パス/絶対パスどちらも可)。
# コマンドライン引数でパスを渡した場合はそちらが優先され、この値は使われない。
path = rf"C:/Users/karen/.vscode/CMBglobe/freq_data"
FREQUENCY = "030"
FREQUENCY = "044"
FREQUENCY = "070"
DEFAULT_FITS_PATH = f"{path}/LFI_SkyMap_{FREQUENCY}-BPassCorrected-field-IQU_1024_R3.00_full.fits"
FREQUENCY = "100"
FREQUENCY = "143"
FREQUENCY = "217"
DEFAULT_FITS_PATH = f"{path}/HFI_SkyMap_{FREQUENCY}-field-IQU_2048_R3.00_full.fits"
FREQUENCY = "353"
DEFAULT_FITS_PATH = f"{path}/HFI_SkyMap_{FREQUENCY}-psb-field-IQU_2048_R3.00_full.fits"


def unit_factor(unit):
    s = str(unit).lower().replace('_', '').replace(' ', '').replace('µ', 'u').replace('μ', 'u')
    if s in ('k', 'kcmb'): return 1e6
    if s in ('mk', 'mkcmb'): return 1e3
    if s in ('uk', 'ukcmb'): return 1.
    raise ValueError(f'Unknown or missing FITS unit: {unit!r}; do not guess units.')
 
 
def read_qu(path, nside_out):
    if (not isinstance(nside_out, (int, np.integer)) or nside_out < 1
            or nside_out & (nside_out-1)):
        raise ValueError('Output NSIDE must be a positive power of two.')
    with fits.open(path, memmap=True) as hd:
        hdu = next((h for h in hd if isinstance(h, fits.BinTableHDU)
                    and {'Q_STOKES', 'U_STOKES'}.issubset(
                        s.strip().upper() for s in h.columns.names)), None)
        if hdu is None:
            raise ValueError('No binary-table HDU with Q_STOKES and U_STOKES.')
        h = hdu.header
        nside = int(h['NSIDE'])
        order = str(h['ORDERING']).strip().upper()
        if order not in ('RING', 'NESTED'): raise ValueError(order)
        if str(h.get('INDXSCHM', 'IMPLICIT')).strip().upper() != 'IMPLICIT':
            raise ValueError('Only full-sky IMPLICIT maps are supported.')
        if str(h.get('COORDSYS', '')).strip().upper() not in ('G', 'GALACTIC'):
            raise ValueError('Expected Galactic coordinates.')
        if nside < 1 or nside & (nside-1):
            raise ValueError('Input NSIDE must be a positive power of two.')
        if nside_out > nside or nside % nside_out:
            raise ValueError('Output NSIDE must be a power of two dividing input NSIDE.')
        names = {s.strip().upper(): s for s in hdu.columns.names}
        # Both components must average the same sky samples before forming P.
        joint_valid = np.ones(12*nside*nside, dtype=bool)
        for component in ('Q', 'U'):
            raw = hdu.data[names[component + '_STOKES']].reshape(-1)
            if raw.size != joint_valid.size:
                raise ValueError('Unexpected pixel count')
            for start in range(0, raw.size, 1048576):
                end = min(start+1048576, raw.size)
                part = raw[start:end]
                valid = np.isfinite(part) & (part > -1e20)
                if 'BAD_DATA' in h:
                    valid &= part != np.asarray(h['BAD_DATA'], dtype=part.dtype)
                joint_valid[start:end] &= valid
        result = []
        for component in ('Q', 'U'):
            name = names[component + '_STOKES']
            a = np.array(hdu.data[name], dtype=np.float32).ravel()
            if a.size != 12*nside*nside: raise ValueError('Unexpected pixel count')
            a[~joint_valid] = np.nan
            if order == 'RING':
                hp = HEALPix(nside=nside, order='nested')
                nested = np.empty_like(a)
                for start in range(0, len(a), 1048576):
                    idx = np.arange(start, min(start+1048576,len(a)))
                    nested[idx] = a[hp.nested_to_ring(idx)]
                a = nested
            # Local-component averaging, not exact spin-2 beam convolution.
            blocks = a.reshape(-1, (nside//nside_out)**2)
            count = np.isfinite(blocks).sum(axis=1)
            mean = np.full(len(blocks), np.nan, dtype=np.float32)
            np.divide(np.nansum(blocks, axis=1, dtype=np.float64), count,
                      out=mean, where=count > 0)
            result.append(mean * unit_factor(hdu.columns[name].unit))
        meta = {k: h.get(k) for k in ('NSIDE','ORDERING','COORDSYS','POLCCONV')}
        meta['invalid_joint_input_pixels'] = int((~joint_valid).sum())
        meta['mask_policy'] = 'Q/U common valid input pixels; honor BAD_DATA and HEALPix UNSEEN'
    return *result, meta
 
 
def colors(values, palette, component):
    values = np.asarray(values)
    palette = np.asarray(palette, dtype=float)
    good = np.isfinite(values)
    v = np.where(good, values, 0.)
    if component not in ('Q', 'U', 'P'):
        raise ValueError('Expected Q, U or P')
    # One shared mapping, including clipping, for all three components.
    # Measured labeled tick locations in the attached 904 x 144 screenshot.
    t = np.interp(np.log10(np.maximum(v, 1.)),
                  np.log10([1.,10.,100.,1000.,3000.]),
                  (np.array([38.,222.,455.,688.,798.])-38)/760)
    x = t*(len(palette)-1)
    low = np.floor(x).astype(int)
    high = np.minimum(low+1, len(palette)-1)
    rgb = palette[low]*(1-(x-low)[...,None])+palette[high]*(x-low)[...,None]
    rgba = np.empty(v.shape+(4,),dtype=np.uint8)
    rgba[...,:3] = np.rint(rgb).astype(np.uint8)
    rgba[...,3] = np.where(good,255,0)
    return rgba
 
 
def smooth_periodic(grid, fwhm_deg, width):
    """Gaussian-smooth an equirectangular (lat, lon) grid, treating longitude
    as periodic (0 and 360 degrees are the same seam) and latitude as a
    plain edge (not a true spherical convolution near the poles, but a
    reasonable approximation away from them). NaN (masked) pixels are
    handled by weight-normalizing so they do not bleed into valid pixels.
    """
    if fwhm_deg <= 0:
        return grid
    from scipy.ndimage import gaussian_filter
    deg_per_px = 360. / width  # same pixel scale along both axes
    sigma_px = (fwhm_deg / deg_per_px) / (2. * np.sqrt(2. * np.log(2.)))
    good = np.isfinite(grid)
    filled = np.where(good, grid, 0.).astype(np.float64)
    mode = ('nearest', 'wrap')  # axis0=latitude (edge), axis1=longitude (periodic)
    num = gaussian_filter(filled, sigma=sigma_px, mode=mode)
    den = gaussian_filter(good.astype(np.float64), sigma=sigma_px, mode=mode)
    with np.errstate(invalid='ignore', divide='ignore'):
        out = num / den
    out[den < 1e-6] = np.nan
    return out.astype(np.float32)
 
 
def project(q, u, nside, width, smooth_fwhm_deg=0.0):
    if not isinstance(width, (int, np.integer)) or width < 4 or width % 2:
        raise ValueError('Width must be an even integer >= 4.')
    if not np.isfinite(smooth_fwhm_deg) or smooth_fwhm_deg < 0:
        raise ValueError('Smoothing FWHM must be finite and >= 0.')
    height = width//2
    hp = HEALPix(nside=nside, order='nested')
    # Pixel centres. Galactic centre in middle; longitude increases to LEFT.
    lon = (180. - (np.arange(width)+.5)*360./width) % 360
    grids = [np.empty((height,width),dtype=np.float32) for _ in range(2)]
    for start in range(0,height,64):
        end = min(start+64,height)
        lat = 90. - (np.arange(start,end)+.5)*180./height
        ll,bb = np.meshgrid(lon,lat)
        for grid, a in zip(grids,(q,u)):
            grid[start:end] = hp.interpolate_bilinear_lonlat(ll*units.deg, bb*units.deg, a)
    if smooth_fwhm_deg > 0:
        grids = [smooth_periodic(g, smooth_fwhm_deg, width) for g in grids]
    return grids[0],grids[1],np.hypot(*grids)
 
 
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('fits', type=Path, nargs='?', default=None,
                         help='Path to the input FITS file. '
                              'If omitted, DEFAULT_FITS_PATH at the top of this script is used.')
    parser.add_argument('--out',type=Path,default=Path(__file__).parent/'textures')
    parser.add_argument('--width',type=int,default=4096)
    parser.add_argument('--nside',type=int,default=256)
    parser.add_argument('--smooth-fwhm-deg', type=float, default=0.0,
                         help='Gaussian smoothing FWHM in degrees applied to Q, U '
                              '(then P is recomputed from the smoothed Q, U). '
                              'Default 0.0 = no extra smoothing after pixel averaging. '
                              'Optional display approximation, not a spherical spin-2 beam. '
                              'The official figure smoothing parameters are unverified; '
                              'install scipy to use this option.')
    args = parser.parse_args()
 
    fits_path = args.fits if args.fits is not None else (Path(DEFAULT_FITS_PATH) if DEFAULT_FITS_PATH else None)
    if fits_path is None:
        parser.error('FITSファイルのパスが指定されていません。'
                      'コマンドライン引数で渡すか、スクリプト先頭の DEFAULT_FITS_PATH を編集してください。')
    if not fits_path.is_file():
        parser.error(f'FITSファイルが見つかりません: {fits_path}')
 
    if args.width < 4 or args.width%2: parser.error('--width must be even and >= 4')
    if args.nside < 1 or args.nside & (args.nside-1):
        parser.error('--nside must be a positive power of two')
    if not np.isfinite(args.smooth_fwhm_deg) or args.smooth_fwhm_deg < 0:
        parser.error('--smooth-fwhm-deg must be finite and >= 0')
    args.out.mkdir(parents=True,exist_ok=True)
    palette = np.load(Path(__file__).with_name('reference_palette.npy')).astype(float)
    q,u,meta = read_qu(fits_path,args.nside)
    print('Read',fits_path.name,meta,flush=True)
    grids = project(q,u,args.nside,args.width,args.smooth_fwhm_deg)
    prefix = fits_path.stem
    for name,grid in zip(('Q','U','P'),grids):
        p = args.out/f'{prefix}_{name}.png'
        Image.fromarray(colors(grid,palette,name)).save(p)
        print(p,flush=True)
    np.savez_compressed(args.out/f'{prefix}_values_uKcmb.npz',Q=grids[0],U=grids[1],P=grids[2])
    meta.update(source=str(fits_path.resolve()),output_nside=args.nside,
                width=args.width,height=args.width//2,units='uK_CMB',
                longitude='180 - 360*(column+0.5)/width; modulo 360',
                latitude='90 - 180*(row+0.5)/height',
                P_scale='screenshot tick-calibrated; log interpolation between ticks',
                QU_scale='same as P: screenshot tick-calibrated; no abs; values below 1 clipped to blue',
                smoothing=(f'Gaussian FWHM={args.smooth_fwhm_deg} deg on Q,U '
                           f'(equirectangular-plane approximation, periodic in '
                           f'longitude); P recomputed from smoothed Q,U'
                           if args.smooth_fwhm_deg > 0 else
                           'none; local-component nested pixel averaging and scalar interpolation'),
                polarization_bias='P not debiased')
    (args.out/f'{prefix}_metadata.json').write_text(json.dumps(meta,indent=2),encoding='utf-8')
 
 
if __name__ == '__main__': main()
 
