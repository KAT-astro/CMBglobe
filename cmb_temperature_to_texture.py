"""Create a CMB temperature globe texture from Planck 2018 SMICA FITS.

python cmb_temperature_to_texture.py --download
Dependencies: numpy pillow astropy astropy-healpix
The inpainted temperature field is for full-sky visualization, not an
unmasked data product for cosmological analysis. No extra smoothing is used.
"""
from pathlib import Path
import argparse
import json
import subprocess
import numpy as np
from PIL import Image
from astropy.io import fits
from astropy_healpix import HEALPix
import astropy.units as units

ROOT = Path(__file__).resolve().parent
NAME = 'COM_CMB_IQU-smica_2048_R3.00_full.fits'
URL = ('https://irsa.ipac.caltech.edu/data/Planck/release_3/all-sky-maps/'
       'maps/component-maps/cmb/' + NAME)
LIMIT = 300.0
# Published Planck CMB display palette (Andrea Zonca's paperplots repository).
PALETTE_SOURCE = 'https://github.com/zonca/paperplots/blob/master/data/Planck_Parchment_RGB.txt'
PALETTE = np.loadtxt(ROOT / 'Planck_Parchment_RGB.txt')

def temperature_colors(values):
    """Signed linear -300..+300 microkelvin; Planck Parchment blue/pale/yellow/orange/red palette."""
    values = np.asarray(values)
    good = np.isfinite(values)
    t = np.clip((np.where(good, values, 0.) + LIMIT) / (2*LIMIT), 0, 1)
    anchors = PALETTE
    rgba = np.empty(values.shape + (4,), dtype=np.uint8)
    for channel in range(3):
        rgba[..., channel] = np.rint(np.interp(t, np.linspace(0,1,len(anchors)), anchors[:,channel]))
    rgba[...,3] = np.where(good,255,0)
    return rgba

def read_temperature(path, nside_out=512):
    with fits.open(path, memmap=True) as hd:
        hdu = hd[1]
        h = hdu.header
        assert str(h['COORDSYS']).strip() in ('G','GALACTIC')
        assert str(h['ORDERING']).strip() == 'NESTED'
        nside = int(h['NSIDE'])
        assert nside_out > 0 and not nside_out & (nside_out-1)
        assert nside >= nside_out and nside % nside_out == 0
        name = 'I_STOKES_INP'
        assert str(hdu.columns[name].unit).strip().upper() in ('K_CMB','KCMB')
        a = np.array(hdu.data[name], dtype=np.float32).reshape(-1)
        assert a.size == 12*nside*nside
        invalid = ~np.isfinite(a) | (a < -1e20)
        if 'BAD_DATA' in h:
            invalid |= a == np.float32(h['BAD_DATA'])
        a[invalid] = np.nan
        blocks = a.reshape(-1, (nside//nside_out)**2)
        count = np.isfinite(blocks).sum(axis=1)
        mean = np.full(len(blocks), np.nan, dtype=np.float32)
        np.divide(np.nansum(blocks, axis=1, dtype=np.float64), count, out=mean, where=count>0)
        return mean*1e6, int(invalid.sum())

def project_temperature(a, nside=512, width=4096):
    hp = HEALPix(nside=nside, order='nested')
    height = width//2
    grid = np.empty((height,width), dtype=np.float32)
    lon = (180 - (np.arange(width)+.5)*360/width) % 360
    for start in range(0,height,64):
        end = min(start+64,height)
        lat = 90 - (np.arange(start,end)+.5)*180/height
        ll,bb = np.meshgrid(lon,lat)
        grid[start:end] = hp.interpolate_bilinear_lonlat(ll*units.deg,bb*units.deg,a)
    return grid

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('fits', nargs='?', type=Path, default=ROOT/'freq_data'/NAME)
    parser.add_argument('--download', action='store_true')
    args = parser.parse_args()
    if not args.fits.exists():
        if not args.download:
            parser.error('FITS not found; use --download to retrieve the official SMICA data.')
        args.fits.parent.mkdir(parents=True,exist_ok=True)
        part = args.fits.with_suffix('.fits.part')
        subprocess.run(['curl.exe','--fail','--location','--retry','3','--continue-at','-',
                        '--output',str(part),URL],check=True)
        with fits.open(part,memmap=True) as hd:
            assert hd[1].header['NSIDE'] == 2048
            assert 'I_STOKES_INP' in hd[1].columns.names
        part.replace(args.fits)
    a, invalid = read_temperature(args.fits)
    print('Read SMICA inpainted temperature; invalid pixels:',invalid,flush=True)
    grid = project_temperature(a)
    out = ROOT/'textures'
    out.mkdir(exist_ok=True)
    Image.fromarray(temperature_colors(grid)).save(out/'cmb_temperature.png')
    values = np.linspace(LIMIT,-LIMIT,2048)[:,None]
    bar = np.repeat(temperature_colors(values),24,axis=1)
    Image.fromarray(bar).save(out/'cmb_temperature_colorbar.png')
    metadata = dict(source_url=URL, source_file=args.fits.name, field='I_STOKES_INP',
                    description='SMICA CMB temperature anisotropy; includes inpainted regions',
                    units='microkelvin_CMB',input_nside=2048,output_nside=512,
                    projection='equirectangular; pixel centres; l=180-360*(x+.5)/width; b=90-180*(y+.5)/height',
                    width=4096,height=2048,ordering='NESTED',coordinates='Galactic',
                    color_scale=dict(type='linear',minimum=-LIMIT,maximum=LIMIT,
                                     palette='Planck Parchment RGB', palette_source=PALETTE_SOURCE),
                    processing='nested area averaging then scalar bilinear interpolation; no extra smoothing',
                    invalid_input_pixels=invalid,confidence_mask_applied=False)
    (out/'cmb_temperature_metadata.json').write_text(json.dumps(metadata,indent=2),encoding='utf-8')
    print('Saved CMB texture, matching colorbar, and metadata.',flush=True)

if __name__ == '__main__':
    main()
