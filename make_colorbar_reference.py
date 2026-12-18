"""
Q, U, P で共通して使っているカラースケール(reference_palette.npy + ログ目盛り
1〜3000 uK_cmb)を、目盛り付きのカラーバーPNGとして書き出す確認用スクリプト。

planck_to_texture.py の colors() 関数と全く同じ較正値(タイル位置・パレット)を
使っているので、実際にQ/U/Pの画像に使われているスケールそのものが見える。

使い方:
    python make_colorbar_reference.py
    (reference_palette.npy が同じフォルダにある必要があります)
"""
from pathlib import Path
import numpy as np
from planck_to_texture import colors
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# planck_to_texture.py の colors() と同じ較正値
TICK_VALUES = [1., 10., 100., 1000., 3000.]
TICK_PIXELS = np.array([38., 222., 455., 688., 798.])
TICK_FRACS = (TICK_PIXELS - 38) / 760  # 0 ... 1 に正規化した位置

OUT_PATH = Path(__file__).with_name("colorbar_reference.png")


def main():
    palette = np.load(Path(__file__).with_name("reference_palette.npy")).astype(np.uint8)
    n = len(palette)

    # カラーバー本体の画像(横に長い1行の画像を縦に引き伸ばす)
    bar_width = 900
    bar_height = 90
    positions = np.linspace(0., 1., bar_width)
    values = 10 ** np.interp(positions, TICK_FRACS, np.log10(TICK_VALUES))
    rgba = [colors(values, palette, component) for component in ('Q', 'U', 'P')]
    assert np.array_equal(rgba[0], rgba[1]) and np.array_equal(rgba[1], rgba[2])
    bar_rgb = rgba[0][:, :3]
    bar_img = np.tile(bar_rgb[None, :, :], (bar_height, 1, 1))

    fig, ax = plt.subplots(figsize=(9, 2.0), dpi=150)
    ax.imshow(bar_img, extent=[0, 1, 0, 1], aspect="auto")

    # 目盛り線とラベル(実際にcolors()が使っている較正位置と完全に一致させる)
    tick_labels = ["1", "10", r"$10^2$", r"$10^3$", r"$3\times10^3$"]
    for frac, label in zip(TICK_FRACS, tick_labels):
        ax.axvline(frac, color="black", linewidth=0.8, alpha=0.6)
        ax.text(frac, -0.25, label, ha="center", va="top", fontsize=11,
                transform=ax.transAxes)

    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_linewidth(0.8)

    ax.set_title(
        "Q, U, P shared color scale (no abs, reference-calibrated, 1-3000 uK_cmb)\n"
        "using reference_palette.npy",
        fontsize=11,
    )
    fig.text(0.5, 0.02, "Q, U, P [uK_cmb]; values < 1 use blue; missing values transparent",
              ha="center", fontsize=10)

    plt.tight_layout(rect=[0, 0.08, 1, 1])
    plt.savefig(OUT_PATH, dpi=150)
    print(f"-> {OUT_PATH} 保存完了")


if __name__ == "__main__":
    main()
