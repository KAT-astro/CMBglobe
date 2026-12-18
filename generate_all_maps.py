"""Generate all seven frequency textures and the matching vertical colorbar.

Run: python generate_all_maps.py
To skip already complete maps: python generate_all_maps.py --missing-only
"""
from pathlib import Path
import argparse
import subprocess
import sys
import numpy as np
from PIL import Image
from planck_to_texture import colors

ROOT = Path(__file__).resolve().parent
FREQUENCIES = ('030', '044', '070', '100', '143', '217', '353')

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--missing-only', action='store_true')
    args = parser.parse_args()
    inputs = []
    for freq in FREQUENCIES:
        name = (f'LFI_SkyMap_{freq}-BPassCorrected-field-IQU_1024_R3.00_full'
                if int(freq) < 100 else
                f'HFI_SkyMap_{freq}{"-psb" if freq == "353" else ""}-field-IQU_2048_R3.00_full')
        source = ROOT / 'freq_data' / (name + '.fits')
        if not source.is_file():
            raise FileNotFoundError(source)
        inputs.append(source)
    out = ROOT / 'textures'
    out.mkdir(exist_ok=True)
    for source in inputs:
        if args.missing_only and all((out / f'{source.stem}_{c}.png').is_file() for c in 'QUP'):
            print('Already generated:', source.stem, flush=True)
            continue
        subprocess.run([sys.executable, str(ROOT / 'planck_to_texture.py'), str(source), '--out', str(out)], check=True)
    palette = np.load(ROOT / 'reference_palette.npy')
    values = np.geomspace(3000., 1., 2048)[:, None]
    bar = np.repeat(colors(values, palette, 'P'), 24, axis=1)
    Image.fromarray(bar).save(out / 'polarization_colorbar.png')
    for component in 'QU':
        assert np.array_equal(colors(values, palette, component), colors(values, palette, 'P'))
    for source in inputs:
        for component in 'QUP':
            with Image.open(out / f'{source.stem}_{component}.png') as im:
                assert im.size == (4096, 2048)
                im.verify()
    print('Verified 21 textures and shared Q/U/P colorbar.', flush=True)

if __name__ == '__main__':
    main()
