"""Export a selected PDF page or copy an image for cmbglobe.html.
Usage: python extract_planck.py input.pdf --page 5
Dependencies: python -m pip install pymupdf pillow
"""
import argparse
import shutil
import subprocess
from pathlib import Path

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source', type=Path)
    parser.add_argument('--page', type=int, default=1, help='PDF page number, starting at 1')
    parser.add_argument('--dpi', type=int, default=300)
    parser.add_argument('--output', type=Path, default=Path('freq_data'))
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    if args.source.suffix.lower() == '.pdf':
        dest = args.output / f'{args.source.stem}-page-{args.page}.png'
        if dest.exists():
            parser.error(f'Output already exists: {dest}')
        if args.page < 1 or not 36 <= args.dpi <= 1200:
            parser.error('Page must be positive; DPI must be 36-1200')
        try:
            import fitz
        except ImportError:
            poppler = shutil.which('pdftoppm')
            if not poppler:
                parser.error('Install dependencies: python -m pip install pymupdf pillow')
            subprocess.run([poppler, '-f', str(args.page), '-l', str(args.page),
                            '-r', str(args.dpi), '-singlefile', '-png',
                            str(args.source), str(dest.with_suffix(''))], check=True)
        else:
            with fitz.open(args.source) as doc:
                if args.page > len(doc):
                    parser.error(f'Page must be between 1 and {len(doc)}')
                page = doc[args.page - 1]
                page.get_pixmap(dpi=args.dpi, alpha=False).save(dest)
    else:
        from PIL import Image
        dest = args.output / f'{args.source.stem}.png'
        if dest.exists():
            parser.error(f'Output already exists: {dest}')
        with Image.open(args.source) as img:
            img.convert('RGB').save(dest)
    print(f'Saved: {dest.resolve()}')
    print('Open cmbglobe.html, load this PNG, then select the ellipse of each map.')

if __name__ == '__main__':
    main()
