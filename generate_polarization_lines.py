"""Export fixed-length polarization directions for the globe.

python generate_polarization_lines.py
Uses signed Q/U in the Planck COSMO convention, not the displayed colors.
IAU angle east of Galactic north: psi = atan2(-U, Q)/2 (modulo pi).
These are electric polarization directions, NOT magnetic-field directions.
No noise debiasing or spin-2 beam smoothing is applied.
"""
from pathlib import Path
import json
import numpy as np
from astropy.io import fits
from astropy_healpix import HEALPix
from planck_to_texture import read_qu

ROOT=Path(__file__).resolve().parent
ANGLE_REFERENCE='https://www.aanda.org/articles/aa/pdf/2016/12/aa28636-16.pdf'

def directions(lon,lat,q,u):
    psi=.5*np.arctan2(-u,q)
    cl,sl,cb,sb=np.cos(lon),np.sin(lon),np.cos(lat),np.sin(lat)
    normal=np.stack((cb*sl,sb,cb*cl),axis=-1)
    north=np.stack((-sb*sl,cb,-sb*cl),axis=-1)
    east=np.stack((cl,np.zeros_like(lon),-sl),axis=-1)
    tangent=np.cos(psi)[:,None]*north+np.sin(psi)[:,None]*east
    return np.concatenate((normal,tangent),axis=-1)

def main():
    out=ROOT/'textures'/'polarization'
    out.mkdir(exist_ok=True)
    sample=HEALPix(nside=16,order='nested')
    lon,lat=sample.healpix_to_lonlat(np.arange(sample.npix))
    hp=HEALPix(nside=256,order='nested')
    sources=[]
    for freq in ('030','044','070','100','143','217','353'):
        prefix=(f'LFI_SkyMap_{freq}-BPassCorrected-field-IQU_1024_R3.00_full' if int(freq)<100
                else f'HFI_SkyMap_{freq}{"-psb" if freq=="353" else ""}-field-IQU_2048_R3.00_full')
        sources.append((freq,ROOT/'freq_data'/(prefix+'.fits')))
    sources.append(('cmb',ROOT/'freq_data/COM_CMB_IQU-smica_2048_R3.00_full.fits'))
    for key,source in sources:
        q,u,meta=read_qu(source,256)
        convention=str(meta.get('POLCCONV') or 'COSMO').strip().upper()
        if convention!='COSMO':raise ValueError(f'Unsupported polarization convention: {convention}')
        q=hp.interpolate_bilinear_lonlat(lon,lat,q)
        u=hp.interpolate_bilinear_lonlat(lon,lat,u)
        valid=np.isfinite(q)&np.isfinite(u)&(np.hypot(q,u)>0)
        if key=='cmb':
            with fits.open(source,memmap=True) as hd:
                header=hd[1].header
                original=HEALPix(nside=int(header['NSIDE']),order=header['ORDERING'].strip().lower())
                idx=original.lonlat_to_healpix(lon,lat)
                valid &= np.asarray(hd[1].data['PMASK']).ravel()[idx]>.5
        rows=directions(lon.rad[valid],lat.rad[valid],q[valid],u[valid])
        assert np.allclose(np.sum(rows[:,:3]*rows[:,3:],axis=1),0,atol=1e-6)
        data=dict(source_file=source.name,fields=['Q_STOKES','U_STOKES'],
                  convention='COSMO; psi_IAU=0.5*atan2(-U,Q)',
                  quantity='electric polarization orientation; 180 degree ambiguity',
                  coordinates='Galactic',rows='x,y,z,tx,ty,tz unit normal and unit tangent',
                  processing='NSIDE256 local-component averaging then scalar HEALPix interpolation; no spin-2 smoothing; no SNR selection',
                  confidence_mask='PMASK > 0.5 at seed centres' if key=='cmb' else 'none',
                  reference=ANGLE_REFERENCE,segments=np.round(rows,7).tolist())
        (out/(key+'.json')).write_text(json.dumps(data,separators=(',',':')),encoding='utf-8')
        print(f'{key}: {len(rows)} polarization directions',flush=True)

if __name__=='__main__':main()
