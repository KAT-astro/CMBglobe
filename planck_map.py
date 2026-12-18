"""
Planck HFI SkyMap (IQU形式) から Q, U, P(偏光強度) を取り出し、
球体テクスチャ用の正距円筒図法(equirectangular)PNG画像に変換するスクリプト。

【Windows対応版】healpyの代わりに astropy-healpix を使用しています。
healpyはLinux/Mac向けのCライブラリに依存しており、Windowsでは
`pip install healpy` が通らないことが多いため、こちらは
astropy(FITS読み込み)+ astropy-healpix(HEALPix計算)のみで完結します。

【重要・「そのままプロットするだけで論文と同じ絵になるか」について】
なりません。HFI SkyMapの生のQ_STOKES/U_STOKESを画素ごとにそのまま
プロットすると、353GHzのような高周波数チャンネルでは銀河面から
離れた領域はダスト信号よりも観測ノイズの方が大きく、
「ザラザラ(塩コショウ状)」のノイズだらけの絵になります。
論文/公式ビジュアルのような滑らかな絵は、実際には
  ・数度スケールでの平滑化(ガウシアン平滑化など)
  ・場合によっては複数周波数を使った成分分離(前景クリーニング)
などの追加処理をした上で描かれています。
このスクリプトでは前者(平滑化)を SMOOTH_FWHM_DEG で追加し、
見た目を近づけられるようにしています。ただし論文の図が具体的に
どのデータ・平滑化幅を使っているかまでは分からないため、
完全に同一の絵になる保証はありません。あくまで「近づける」ための
実用的な対応です。

【カラースケール変更版・v2】
Q, U, P すべてのマップの配色を、Planckの論文/公式ビジュアルでおなじみの
「1 〜 3×10^3 μK_cmb を対数スケールで、青→水色→白→黄→橙→赤→暗赤→
 グレー紫→白 とたどる」配色(PLANCK_POL_AMP_COLORS)に統一しました。

  ・この配色はもともと符号なし(強度・振幅)を表すためのものです。
    公式のQ/Uマップの画像(銀河面が白っぽく、放射が弱いきれいな
    パッチが青くなる、というあの独特の見た目)を再現するため、
    Q, U についても「絶対値 |Q|, |U|」を取ってからこのカラーマップ+
    対数スケールを適用する方式に変更しました。
    ※ これにより正負の符号情報は色からは分からなくなります
      (Planckの公式ビジュアルもこの描き方です)。
      符号を保持した発散配色(青=負, 赤=正, RdBu_r的なもの)で
      見たい場合は元の方式に戻せますので、必要であれば教えてください。
  ・Planck HFI の Q_STOKES/U_STOKES は多くの場合 K_cmb 単位で
    格納されているため、FITSヘッダーの TUNIT を見て自動的に
    μK_cmb に変換してからカラースケール(1〜3000 μK_cmb)に
    合わせています。

必要なライブラリ (Windowsでもそのまま入ります):
    pip install astropy astropy-healpix numpy matplotlib scipy

使い方:
    下の「設定」の FITS_PATH を自分のファイルパスに書き換えてから実行するだけ:
    python planck_qup_to_texture_win.py
"""

import numpy as np
import astropy.units as u
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from astropy.io import fits
from astropy_healpix import HEALPix
from astropy_healpix.core import nested_to_ring
from scipy.ndimage import gaussian_filter

# ============ 設定(ここを書き換える) ============
path = r"C:/Users/karen/.vscode/CMBglobe/freq_data"
FREQUENCY = "030"
FREQUENCY = "044"
FREQUENCY = "070"
FITS_PATH = f"{path}/LFI_SkyMap_{FREQUENCY}-BPassCorrected-field-IQU_1024_R3.00_full.fits"
FREQUENCY = "100"
FREQUENCY = "143"
FREQUENCY = "217"
FITS_PATH = f"{path}/HFI_SkyMap_{FREQUENCY}-field-IQU_2048_R3.00_full.fits"
# FREQUENCY = "353"
# FITS_PATH = f"{path}/HFI_SkyMap_{FREQUENCY}-psb-field-IQU_2048_R3.00_full.fits"
NSIDE_OUT = 256        # ダウングレード後の解像度。球テクスチャ用途なら256〜512で十分
XSIZE = 4096           # 出力画像の横ピクセル数(縦は自動でXSIZE/2)
OUT_PREFIX = f"planck_{FREQUENCY}GHz"

# Q, U, P 共通のカラースケール範囲。指定画像のカラーバーに合わせて
# 1 〜 3000 μK_cmb / 対数スケール(絶対値に適用)がデフォルト。
AMP_VMIN_UK = 1.0
AMP_VMAX_UK = 3000.0

# 平滑化(ガウシアン)のFWHM[度]。生データは非常にノイジーなので、
# 論文/公式ビジュアルのような滑らかな絵にするにはこの値を上げる必要がある。
# 目安: 1〜2度でもまだザラつく場合が多く、3〜10度程度必要になることが多い。
# 0 にすると平滑化なし(生の解像度のまま)。
SMOOTH_FWHM_DEG = 0
# ===================================================


# ---- 指定画像のカラーバーから実測して再現したカラーマップ ----
# (青 -> 水色 -> 白 -> 黄 -> 橙 -> 赤 -> 暗赤 -> グレー紫 -> 白)
PLANCK_POL_AMP_COLORS = [
    '#0204c7', '#0204fd', '#0205fd', '#0306fd', '#0409fe', '#040afd', '#050cfd', '#060cfd',
    '#070efd', '#080ffe', '#0912fd', '#0915fc', '#0c21fd', '#0d2cfd', '#0f3afd', '#1045fd',
    '#1254fd', '#1360fd', '#146cfd', '#1679fe', '#1786fe', '#1b92fe', '#1b9ffd', '#1cabfd',
    '#20b7fe', '#20bcfe', '#25befe', '#2ac3fd', '#2dc6fd', '#30cafe', '#35cefe', '#39d3fe',
    '#3cd7fe', '#41dbfe', '#44defd', '#49e2fe', '#4ce7fe', '#51eafd', '#59eafd', '#61eafd',
    '#6aeafc', '#73ebfc', '#7becfd', '#84ebfb', '#8cecfb', '#94edfb', '#9cecfb', '#a8eefb',
    '#b0edf9', '#baeefa', '#bfeefa', '#c0eef9', '#c3eef8', '#c6eef7', '#c8eff8', '#cceff8',
    '#cfeff8', '#d1eff7', '#d4eff6', '#d7eff6', '#d9eff6', '#ddeef6', '#e1eef2', '#e4eff5',
    '#e4eff4', '#e6f0ee', '#e7f0ec', '#e8f0ea', '#e9f0e7', '#eaf0e2', '#ebf0e0', '#edf0dc',
    '#edf0da', '#eff0d6', '#f0f1d4', '#f1f1d2', '#f1f0d1', '#f1efcc', '#f1f0c9', '#f1efc6',
    '#f2efc3', '#f2efbe', '#f3f0bb', '#f3f0b8', '#f4efb6', '#f4efb1', '#f4efaf', '#f5eeaa',
    '#f6eeaa', '#f6eda4', '#f6eda1', '#f6ed9d', '#f6ed9b', '#f6ed96', '#f5ec94', '#f6ec8e',
    '#f6eb8b', '#f6ea87', '#f6eb85', '#f7eb81', '#f7e87a', '#f7e672', '#f7e46c', '#f8e266',
    '#f8df61', '#f8dd59', '#f9da53', '#f9d74b', '#f9d648', '#f8d43e', '#f7d23b', '#f8ce30',
    '#facd2c', '#f9c926', '#f7c522', '#f7c221', '#f7be20', '#f7b91d', '#f6b41b', '#f6b119',
    '#f5ad17', '#f4aa15', '#f3a513', '#f3a111', '#f29e0f', '#f29b0d', '#f0960b', '#ec8f09',
    '#e98908', '#e68407', '#e37d06', '#e07504', '#de7104', '#db6903', '#d86503', '#d35f02',
    '#d25a01', '#d05300', '#ce4f00', '#c14900', '#b64307', '#c34207', '#c24008', '#bd3c0a',
    '#b9370d', '#b6340f', '#b43113', '#b12d15', '#ae2a16', '#ac281a', '#a7231d', '#a6221e',
    '#a11e20', '#9f1b1f', '#9c1920', '#971620', '#951520', '#8f1220', '#8c1020', '#880d20',
    '#830b21', '#7f0820', '#7b0620', '#77021f', '#730020', '#710122', '#720b2a', '#751432',
    '#761e3c', '#772746', '#78314f', '#793a57', '#794563', '#7a4d6a', '#7b5874', '#7b627d',
    '#7d6a86', '#7f7790', '#7f7f98', '#83839b', '#87879f', '#8b8ba3', '#8f8fa7', '#9393ab',
    '#9797b0', '#9a9ab3', '#9e9eb8', '#a2a2bc', '#a6a6c0', '#aaaac4', '#aeaec8', '#b2b2cb',
    '#b4b4cc', '#b6b6ce', '#b9b9d1', '#babad2', '#bdbdd5', '#bebed6', '#c1c1d9', '#c2c2da',
    '#c5c5dd', '#c6c6de', '#c9c9e1', '#cacae2', '#cccce4', '#cccde5', '#cfcfe6', '#d0d1e7',
    '#d2d3e8', '#d4d5e9', '#d6d6ea', '#d7d8eb', '#dadaec', '#dddded', '#dfdfee', '#e2e1f0',
    '#e3e3f1', '#e4e4f0', '#e5e5f0', '#e6e6f1', '#e7e7f3', '#e8e9f3', '#e9e9f4', '#eaebf4',
    '#ebecf5', '#ecedf5', '#edeef6', '#eeeff7', '#eff0f8', '#f0f1f9', '#f1f2fa', '#f1f2f9',
    '#f2f3f9', '#f2f3f9', '#f2f3f9', '#f3f4fa', '#f3f4fa', '#f6f5fa', '#f6f5fa', '#f7f5fb',
    '#f7f6fb', '#f7f6fb', '#f8f7fb', '#f8f7fb', '#f8f7fb', '#f9f8fc', '#f9f8fc', '#f9f8fc',
    '#f9f8fc', '#faf9fd', '#faf9fc', '#fbfafd', '#fbfbfc', '#fcfbfd', '#fcfbfd', '#fcfbfd',
]

PLANCK_POL_AMP_CMAP = mcolors.LinearSegmentedColormap.from_list(
    "planck_pol_amp", PLANCK_POL_AMP_COLORS, N=256
)
# 対数スケールでvminより小さい・NaNの部分は一番左(濃い青)に寄せておく
PLANCK_POL_AMP_CMAP.set_under(PLANCK_POL_AMP_COLORS[0])
PLANCK_POL_AMP_CMAP.set_bad("white")


def read_qu(fits_path):
    """Q_STOKES, U_STOKES列だけを読み込む(共分散行列などの巨大な列は読み込まない)。
    あわせて各列の単位(TUNIT)も読み取り、μK_cmbへの変換係数を返す。
    """
    with fits.open(fits_path, memmap=True) as hdul:
        data = hdul[1].data
        header = hdul[1].header
        # Planckのマップは1行に複数ピクセル分(例:1024個)が
        # 詰め込まれた形式なので .ravel() で1次元に展開する
        q = np.asarray(data["Q_STOKES"], dtype=np.float64).ravel()
        u_ = np.asarray(data["U_STOKES"], dtype=np.float64).ravel()
        ordering = str(header.get("ORDERING", "RING")).strip().upper()
        nside = int(header.get("NSIDE"))

        q_scale = get_uK_scale_factor(data, header, "Q_STOKES")
        u_scale = get_uK_scale_factor(data, header, "U_STOKES")

    q *= q_scale
    u_ *= u_scale
    return q, u_, nside, ordering


def get_uK_scale_factor(data, header, colname):
    """FITSヘッダーのTUNITから、その列をμK_cmbへ変換する倍率を推定する。
    Planck HFI SkyMapは通常 'Kcmb'(=K_cmb)単位で格納されているため
    その場合は1e6倍する。すでにμK系の単位ならそのまま(倍率1)。
    単位が読み取れない場合は安全側として Kcmb とみなし1e6倍する
    (Planck公式マップの標準的な単位のため)。
    """
    try:
        col_index = data.columns.names.index(colname) + 1  # FITSのTUNITnは1始まり
        unit_str = str(header.get(f"TUNIT{col_index}", "")).strip()
    except (ValueError, KeyError):
        unit_str = ""

    unit_lower = unit_str.lower().replace("_", "").replace(" ", "")

    if unit_lower in ("", "k", "kcmb"):
        # 単位なし、または K / Kcmb 表記 -> μKに変換
        return 1.0e6
    if "microk" in unit_lower or unit_lower.startswith("uk") or unit_lower.startswith("μk"):
        # すでにμK系
        return 1.0
    if unit_lower.startswith("mk"):
        # ミリK表記だった場合
        return 1.0e3

    print(f"  [警告] 列 {colname} の単位 '{unit_str}' を認識できなかったため、"
          f"Kcmb(標準的なPlanckの単位)とみなして1e6倍します。")
    return 1.0e6


def to_nested(arr, nside, ordering):
    """RING順ならNESTED順に並べ替える(ダウングレードを簡単にするため)"""
    if ordering == "NESTED":
        return arr
    npix = len(arr)
    nested_idx = np.arange(npix)
    ring_idx = nested_to_ring(nested_idx, nside)
    return arr[ring_idx]


def downgrade_nested(arr, nside_in, nside_out):
    """NESTED順の配列を単純平均でダウングレードする"""
    if nside_out >= nside_in:
        return arr, nside_in
    factor = (nside_in // nside_out) ** 2
    arr = arr.reshape(-1, factor).mean(axis=1)
    return arr, nside_out


def mask_unseen(arr):
    """HEALPixのUNSEEN(未観測)値や異常に大きい値をNaNに置き換える"""
    arr = arr.copy()
    arr[np.abs(arr) > 1.0e10] = np.nan
    return arr


def smooth_equirect(grid, fwhm_deg, xsize):
    """正距円筒図法の画像(緯度経度グリッド)に対して、経度方向を周期境界
    (0度と360度がつながる)として扱うガウシアン平滑化をかける。
    NaN(欠損)があっても、その周辺のみ有効値で正しく重み付け平均されるように
    マスクを考慮した平滑化にしている(NaNが周囲に染み出さない)。

    球面上で厳密なビーム平滑化(healpyのsmoothingに相当)をしたい場合は
    球面調和変換が必要になるが、ここでは「見た目をきれいにする」ための
    簡易的な平面近似(緯度方向は端で値を延長、経度方向は周期的)で十分。
    緯度の両極付近ではやや歪むが、テクスチャ用途では実用上問題ない。
    """
    if fwhm_deg <= 0:
        return grid
    deg_per_px = 360.0 / xsize  # 経度・緯度とも同じピクセルスケール
    sigma_px = (fwhm_deg / deg_per_px) / (2.0 * np.sqrt(2.0 * np.log(2.0)))

    mask = ~np.isnan(grid)
    filled = np.where(mask, grid, 0.0)
    mode = ("nearest", "wrap")  # 軸0=緯度:端をnearestで延長, 軸1=経度:周期境界
    smoothed_sum = gaussian_filter(filled, sigma=sigma_px, mode=mode)
    weight = gaussian_filter(mask.astype(np.float64), sigma=sigma_px, mode=mode)

    with np.errstate(invalid="ignore", divide="ignore"):
        result = smoothed_sum / weight
    result[weight < 1.0e-6] = np.nan
    return result


def main():
    print(f"読み込み対象: {FITS_PATH}")
    print("Q/U マップを読み込み中(共分散行列などは読み込みません)...")
    q, u_, nside_in, ordering = read_qu(FITS_PATH)
    print(f"読み込み完了: nside={nside_in}, ordering={ordering}, pixel数={len(q):,}")
    print("(Q, U は μK_cmb 単位に変換済みです)")

    q = mask_unseen(q)
    u_ = mask_unseen(u_)

    print("NESTED順に変換中...")
    q = to_nested(q, nside_in, ordering)
    u_ = to_nested(u_, nside_in, ordering)

    nside_out = NSIDE_OUT
    if nside_out < nside_in:
        print(f"nside={nside_in} -> {nside_out} にダウングレード中...")
        q, nside_out = downgrade_nested(q, nside_in, nside_out)
        u_, _ = downgrade_nested(u_, nside_in, nside_out)
    else:
        nside_out = nside_in

    hp_grid = HEALPix(nside=nside_out, order="nested")

    ysize = XSIZE // 2
    # 注意: astropy_healpixのinterpolate_bilinear_lonlatは負の経度(-180〜0度)を
    # 渡すとNaNを返すバグがあるため、経度は必ず0〜360度の範囲で渡す
    lon = np.linspace(0, 360, XSIZE, endpoint=False) * u.deg
    lat = np.linspace(90, -90, ysize) * u.deg
    lon_grid, lat_grid = np.meshgrid(lon, lat)

    # 先に Q, U を正距円筒図法グリッドへ変換してから平滑化し、
    # 平滑化した後のQ, UからPを計算する(生ノイズをそのまま2乗和すると
    # ノイズが正のバイアスとしてPに残ってしまうため)。
    print("Q マップを正距円筒図法へ変換中...")
    q_grid = hp_grid.interpolate_bilinear_lonlat(
        lon_grid.ravel(), lat_grid.ravel(), q
    ).reshape(ysize, XSIZE)

    print("U マップを正距円筒図法へ変換中...")
    u_grid = hp_grid.interpolate_bilinear_lonlat(
        lon_grid.ravel(), lat_grid.ravel(), u_
    ).reshape(ysize, XSIZE)

    if SMOOTH_FWHM_DEG > 0:
        print(f"ガウシアン平滑化中 (FWHM={SMOOTH_FWHM_DEG}度)... "
              f"生データはノイズが大きいため、これをしないと論文のような"
              f"滑らかな絵にはなりません。")
        q_grid = smooth_equirect(q_grid, SMOOTH_FWHM_DEG, XSIZE)
        u_grid = smooth_equirect(u_grid, SMOOTH_FWHM_DEG, XSIZE)
    else:
        print("SMOOTH_FWHM_DEG=0 のため平滑化はスキップします"
              "(生データそのままなのでノイズが目立つ可能性があります)。")

    print("偏光強度 P = sqrt(Q^2 + U^2) を計算中...")
    p_grid = np.sqrt(q_grid ** 2 + u_grid ** 2)

    maps = {"Q": q_grid, "U": u_grid, "P": p_grid}
    norm = mcolors.LogNorm(vmin=AMP_VMIN_UK, vmax=AMP_VMAX_UK, clip=False)
    for name, grid in maps.items():
        OUTPUT = r"C:\Users\karen\.vscode\CMBglobe\freq_map_healpix"
        
        out_path = f"{OUTPUT}/{OUT_PREFIX}_{name}_equirect.png"

        # 指定画像と同じ配色: 1〜3000 μK_cmb(絶対値)を対数スケールで
        # 青->水色->白->黄->橙->赤->暗赤->グレー紫->白 にマッピング。
        # Q, U は符号付きだが、公式ビジュアルに合わせて絶対値で塗る。
        grid_for_color = np.abs(grid) if name != "P" else grid
        rgba = PLANCK_POL_AMP_CMAP(norm(grid_for_color))
        plt.imsave(out_path, rgba, origin="upper")
        print(f"  (カラースケール: {AMP_VMIN_UK}〜{AMP_VMAX_UK} μK_cmb, 対数, Planck配色"
              f"{'' if name == 'P' else ' [絶対値]'})")

        print(f" -> {out_path} 保存完了 ({XSIZE}x{ysize}px)")

    print("完了。")


if __name__ == "__main__":
    main()