from pathlib import Path

import numpy as np
from astropy import units as units
from astropy.io import fits
from astropy_healpix import HEALPix
from matplotlib import colormaps
from PIL import Image

# 使用するFITSのパスと周波数
path = r"C:/Users/karen/.vscode/CMBglobe/freq_data"
FREQUENCY = "030"
FREQUENCY = "044"
FREQUENCY = "070"
FITS_PATH = f"{path}/LFI_SkyMap_{FREQUENCY}-BPassCorrected-field-IQU_1024_R3.00_full.fits"
FREQUENCY = "100"
FREQUENCY = "143"
FREQUENCY = "217"
FITS_PATH = f"{path}/HFI_SkyMap_{FREQUENCY}-field-IQU_2048_R3.00_full.fits"
FREQUENCY = "353"
FITS_PATH = f"{path}/HFI_SkyMap_{FREQUENCY}-psb-field-IQU_2048_R3.00_full.fits"

OUTPUT = r"C:\Users\karen\.vscode\CMBglobe\freq_map_healpix"

WIDTH = 4096
HEIGHT = 2048


def find_column(hdu, component):
    """PlanckのQ/U列を名前で探す。"""
    candidates = [
        f"{component}_STOKES",
        f"{component}_POLARISATION",
        f"{component}_POLARIZATION",
        component,
    ]

    names = {
        name.upper(): name
        for name in hdu.columns.names
    }

    for candidate in candidates:
        if candidate in names:
            return names[candidate]

    raise ValueError(
        f"{component}の列がありません。列名: {hdu.columns.names}"
    )


def microkelvin_factor(hdu, name):
    """列の単位を確認してμK_CMBへの換算係数を返す。"""
    unit = (hdu.columns[name].unit or "").strip().lower()
    unit = unit.replace(" ", "").replace("_", "")

    if unit in ("k", "kcmb"):
        return 1e6

    if unit in ("uk", "ukcmb", "µk", "µkcmb", "μk", "μkcmb"):
        return 1.0

    raise ValueError(
        f"{name}の単位を確認してください: {hdu.columns[name].unit}"
    )


# 画像の左端→右端：銀経 -180° → +180°
# 画像の上端→下端：銀緯 +90° → -90°
longitude = (
    (np.arange(WIDTH) + 0.5) / WIDTH - 0.5
) * 2 * np.pi

latitude = (
    0.5 - (np.arange(HEIGHT) + 0.5) / HEIGHT
) * np.pi

longitude_quantity = np.mod(longitude, 2 * np.pi) * units.rad

q_image = np.empty((HEIGHT, WIDTH), dtype=np.float32)
u_image = np.empty((HEIGHT, WIDTH), dtype=np.float32)
valid_image = np.empty((HEIGHT, WIDTH), dtype=bool)

with fits.open(FITS_PATH, memmap=True) as hdul:
    hdu = next(
        (
            item
            for item in hdul
            if isinstance(item, fits.BinTableHDU)
            and "NSIDE" in item.header
        ),
        None,
    )

    if hdu is None:
        raise ValueError("HEALPixマップのテーブルがありません。")

    nside = int(hdu.header["NSIDE"])
    ordering = str(hdu.header.get("ORDERING", "")).strip().upper()
    indexing = str(
        hdu.header.get("INDXSCHM", "IMPLICIT")
    ).strip().upper()

    if indexing != "IMPLICIT":
        raise ValueError("このコードは全天のIMPLICITマップ用です。")

    order_lookup = {
        "RING": "ring",
        "NESTED": "nested",
        "NEST": "nested",
    }

    if ordering not in order_lookup:
        raise ValueError(f"未対応のORDERING: {ordering}")

    # ファイルの並び順をそのまま使う。
    healpix = HEALPix(
        nside=nside,
        order=order_lookup[ordering],
    )

    q_name = find_column(hdu, "Q")
    u_name = find_column(hdu, "U")

    q_values = np.asarray(hdu.data[q_name]).reshape(-1)
    u_values = np.asarray(hdu.data[u_name]).reshape(-1)

    expected_pixels = 12 * nside**2

    if (
        q_values.size != expected_pixels
        or u_values.size != expected_pixels
    ):
        raise ValueError("全天マップの画素数と一致しません。")

    q_factor = microkelvin_factor(hdu, q_name)
    u_factor = microkelvin_factor(hdu, u_name)

    print(f"NSIDE={nside}, ORDERING={ordering}")
    print(f"Q列={q_name}, U列={u_name}")

    for row, lat in enumerate(latitude):
        pixels = healpix.lonlat_to_healpix(
            longitude_quantity,
            np.full(WIDTH, lat) * units.rad,
        )

        q_row = q_values[pixels]
        u_row = u_values[pixels]

        # HEALPixのUNSEEN値と非有限値を除外。
        valid = (
            np.isfinite(q_row)
            & np.isfinite(u_row)
            & (q_row > -1e29)
            & (u_row > -1e29)
        )

        q_image[row] = np.where(valid, q_row, 0) * q_factor
        u_image[row] = np.where(valid, u_row, 0) * u_factor
        valid_image[row] = valid

        if row % 256 == 0:
            print(f"変換中: {row}/{HEIGHT}")

from planck_colors import planck_rgba

# q_image・u_imageは、すでにμK_CMBへ換算済み。
maps = {
    "Q": q_image,
    "U": u_image,
    "P": np.hypot(q_image, u_image),
}

for component, values in maps.items():
    rgba = planck_rgba(values, valid=valid_image)

    destination = f"{OUTPUT}/{component}_{FREQUENCY}.png"
    Image.fromarray(rgba).save(destination)

    print(f"保存: {destination}")