#!/usr/bin/env python3
"""
Texas-Red 蛍光強度解析プログラム（改訂版）
Leica Thunder tile画像からTexas-Red蛍光強度を定量化し、
FCMスタイルのヒストグラムを生成する

変更点:
- ch00: 明視野 → 細胞検出（形状・数）
- ch01: Texas-Red蛍光 → 蛍光強度定量
- 統一閾値: 全画像からOtsu法で算出
- 定量単位: 細胞単位（FCMイベントに相当）

Author: Generated with Claude Code
Date: 2026-01-21
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator
import seaborn as sns
from scipy import ndimage
from scipy.signal import savgol_filter
from skimage import io, filters, measure, morphology
from pathlib import Path
from dataclasses import dataclass, field
from typing import List, Tuple, Dict
import warnings

warnings.filterwarnings('ignore')

# フォント設定
plt.rcParams['font.family'] = ['Arial', 'Helvetica', 'DejaVu Sans']
plt.rcParams['font.size'] = 10
plt.rcParams['axes.titlesize'] = 12
plt.rcParams['axes.labelsize'] = 11


@dataclass
class SliceData:
    """スライスごとの画像データを保持するクラス"""
    slice_id: str
    brightfield: np.ndarray  # ch00: 明視野
    fluorescence: np.ndarray  # ch01: Texas-Red蛍光
    brightfield_filename: str
    fluorescence_filename: str


@dataclass
class CellData:
    """個別細胞のデータを保持するクラス"""
    cell_id: int
    slice_id: str
    area: int  # ピクセル数
    centroid: Tuple[float, float]
    mean_fluorescence: float
    integrated_fluorescence: float
    max_fluorescence: int
    min_fluorescence: int


@dataclass
class SliceStatistics:
    """スライスごとのFCMスタイル統計情報"""
    slice_id: str
    n_cells: int

    # 細胞あたり蛍光強度の統計（FCMスタイル）
    mean: float
    median: float
    std: float
    geometric_mean: float
    cv: float  # Coefficient of Variation (%)

    # パーセンタイル
    p5: float
    p25: float
    p50: float
    p75: float
    p95: float

    # 閾値情報
    brightfield_threshold: int
    fluorescence_threshold: int

    # 陽性率（蛍光閾値以上の平均蛍光を持つ細胞の割合）
    positive_fraction: float

    # ヒストグラム用データ（細胞ごとの平均蛍光強度）
    cell_intensities: np.ndarray = field(default_factory=lambda: np.array([]))


def load_slice_images(data_dir: Path) -> List[SliceData]:
    """
    明視野(ch00)と蛍光(ch01)の画像ペアを読み込む

    Parameters
    ----------
    data_dir : Path
        画像ディレクトリ

    Returns
    -------
    List[SliceData]
        読み込んだスライスデータのリスト
    """
    slices = []

    # ch00ファイルを検索
    ch00_files = sorted(data_dir.glob("*_ch00.tif"))

    if not ch00_files:
        raise FileNotFoundError(f"No ch00 files found in {data_dir}")

    print(f"Found {len(ch00_files)} slice pairs:")

    for ch00_path in ch00_files:
        # 対応するch01ファイルを探す
        ch01_path = Path(str(ch00_path).replace('_ch00.tif', '_ch01.tif'))

        if not ch01_path.exists():
            print(f"  Warning: No matching ch01 for {ch00_path.name}, skipping")
            continue

        # 画像読み込み
        bf_img = io.imread(ch00_path)
        fl_img = io.imread(ch01_path)

        # RGBの場合は単一チャンネルを抽出
        if len(bf_img.shape) == 3:
            brightfield = bf_img[:, :, 0]
        else:
            brightfield = bf_img

        if len(fl_img.shape) == 3:
            fluorescence = fl_img[:, :, 0]
        else:
            fluorescence = fl_img

        # スライスID抽出
        filename = ch00_path.name
        slice_id = filename.split('_')[-2]  # 例: "s00"

        slice_data = SliceData(
            slice_id=slice_id,
            brightfield=brightfield,
            fluorescence=fluorescence,
            brightfield_filename=ch00_path.name,
            fluorescence_filename=ch01_path.name
        )
        slices.append(slice_data)

        print(f"  {slice_id}:")
        print(f"    Brightfield (ch00): {brightfield.shape}, range=[{brightfield.min()}, {brightfield.max()}]")
        print(f"    Fluorescence (ch01): {fluorescence.shape}, range=[{fluorescence.min()}, {fluorescence.max()}], mean={fluorescence.mean():.2f}")

    return slices


def calculate_unified_thresholds(slices: List[SliceData]) -> Tuple[int, int]:
    """
    全画像を結合してOtsu法で統一閾値を算出
    明視野画像はシェーディング補正後に閾値を算出

    Parameters
    ----------
    slices : List[SliceData]
        スライスデータのリスト

    Returns
    -------
    Tuple[int, int]
        (明視野閾値, 蛍光閾値)
    """
    # 全明視野画像をシェーディング補正して結合
    corrected_brightfields = []
    for s in slices:
        background = ndimage.gaussian_filter(s.brightfield.astype(float), sigma=50)
        corrected = s.brightfield.astype(float) / (background + 1) * background.mean()
        corrected = np.clip(corrected, 0, 255).astype(np.uint8)
        corrected_brightfields.append(corrected.flatten())
    all_brightfield = np.concatenate(corrected_brightfields)

    # 全蛍光画像を結合
    all_fluorescence = np.concatenate([s.fluorescence.flatten() for s in slices])

    # Otsu閾値を算出（明視野は+1で微調整）
    bf_threshold = int(filters.threshold_otsu(all_brightfield)) + 1
    fl_threshold = int(filters.threshold_otsu(all_fluorescence))

    print(f"\nUnified thresholds (Otsu on all images combined, brightfield with shading correction):")
    print(f"  Brightfield threshold: {bf_threshold}")
    print(f"  Fluorescence threshold: {fl_threshold}")

    return bf_threshold, fl_threshold


def correct_shading(image: np.ndarray, sigma: int = 50) -> np.ndarray:
    """
    ガウシアンぼかしで背景を推定し、シェーディングを補正

    Parameters
    ----------
    image : np.ndarray
        入力画像
    sigma : int
        ガウシアンぼかしのシグマ値

    Returns
    -------
    np.ndarray
        シェーディング補正後の画像
    """
    background = ndimage.gaussian_filter(image.astype(float), sigma=sigma)
    corrected = image.astype(float) / (background + 1) * background.mean()
    return np.clip(corrected, 0, 255).astype(np.uint8)


def detect_cells(brightfield: np.ndarray, threshold: int,
                 min_size: int = 70, max_size: int = 50000) -> Tuple[np.ndarray, int]:
    """
    明視野画像から細胞を検出

    Parameters
    ----------
    brightfield : np.ndarray
        明視野画像
    threshold : int
        統一閾値
    min_size : int
        最小細胞サイズ（ピクセル）
    max_size : int
        最大細胞サイズ（ピクセル）

    Returns
    -------
    Tuple[np.ndarray, int]
        (ラベル画像, 細胞数)
    """
    # シェーディング補正
    corrected = correct_shading(brightfield)

    # 閾値処理（明視野では細胞は暗く見えることが多い）
    # 両方試して細胞らしい結果を選択
    mask_dark = corrected < threshold  # 細胞が暗い場合
    mask_bright = corrected > threshold  # 細胞が明るい場合

    # 形態学的処理
    def process_mask(mask):
        # 小さなノイズを除去
        mask = morphology.remove_small_objects(mask, min_size=min_size)
        # 穴を埋める
        mask = ndimage.binary_fill_holes(mask)
        # 大きすぎるオブジェクトを除去
        labeled = measure.label(mask)
        props = measure.regionprops(labeled)
        for prop in props:
            if prop.area > max_size:
                mask[labeled == prop.label] = False
        return mask

    mask_dark_processed = process_mask(mask_dark)
    mask_bright_processed = process_mask(mask_bright)

    # 細胞数が多い方を採用（通常、細胞の方が多い）
    n_dark = measure.label(mask_dark_processed).max()
    n_bright = measure.label(mask_bright_processed).max()

    if n_dark >= n_bright:
        final_mask = mask_dark_processed
        cell_type = "dark"
    else:
        final_mask = mask_bright_processed
        cell_type = "bright"

    # ラベリング
    labeled = measure.label(final_mask)
    n_cells = labeled.max()

    return labeled, n_cells


def measure_cell_fluorescence(labeled: np.ndarray, fluorescence: np.ndarray,
                               slice_id: str) -> List[CellData]:
    """
    各細胞の蛍光強度を計測

    Parameters
    ----------
    labeled : np.ndarray
        ラベル画像
    fluorescence : np.ndarray
        蛍光画像
    slice_id : str
        スライスID

    Returns
    -------
    List[CellData]
        細胞データのリスト
    """
    cells = []
    props = measure.regionprops(labeled, intensity_image=fluorescence)

    for prop in props:
        cell = CellData(
            cell_id=prop.label,
            slice_id=slice_id,
            area=prop.area,
            centroid=prop.centroid,
            mean_fluorescence=prop.intensity_mean,
            integrated_fluorescence=prop.intensity_mean * prop.area,
            max_fluorescence=int(prop.intensity_max),
            min_fluorescence=int(prop.intensity_min)
        )
        cells.append(cell)

    return cells


def calculate_slice_statistics(cells: List[CellData], slice_id: str,
                                bf_threshold: int, fl_threshold: int) -> SliceStatistics:
    """
    スライスごとのFCMスタイル統計を計算

    Parameters
    ----------
    cells : List[CellData]
        細胞データのリスト
    slice_id : str
        スライスID
    bf_threshold : int
        明視野閾値
    fl_threshold : int
        蛍光閾値

    Returns
    -------
    SliceStatistics
        統計情報
    """
    if len(cells) == 0:
        return SliceStatistics(
            slice_id=slice_id, n_cells=0,
            mean=0, median=0, std=0, geometric_mean=0, cv=0,
            p5=0, p25=0, p50=0, p75=0, p95=0,
            brightfield_threshold=bf_threshold,
            fluorescence_threshold=fl_threshold,
            positive_fraction=0,
            cell_intensities=np.array([])
        )

    # 細胞ごとの平均蛍光強度を配列化
    intensities = np.array([c.mean_fluorescence for c in cells])

    # 基本統計
    mean_val = np.mean(intensities)
    median_val = np.median(intensities)
    std_val = np.std(intensities)

    # 幾何平均（0より大きい値のみ）
    positive = intensities[intensities > 0]
    if len(positive) > 0:
        geometric_mean = np.exp(np.mean(np.log(positive)))
    else:
        geometric_mean = 0

    # CV
    cv = (std_val / mean_val * 100) if mean_val > 0 else 0

    # パーセンタイル
    percentiles = np.percentile(intensities, [5, 25, 50, 75, 95])

    # 陽性率（蛍光閾値以上の平均蛍光を持つ細胞の割合）
    positive_cells = np.sum(intensities >= fl_threshold)
    positive_fraction = positive_cells / len(cells)

    return SliceStatistics(
        slice_id=slice_id,
        n_cells=len(cells),
        mean=mean_val,
        median=median_val,
        std=std_val,
        geometric_mean=geometric_mean,
        cv=cv,
        p5=percentiles[0],
        p25=percentiles[1],
        p50=percentiles[2],
        p75=percentiles[3],
        p95=percentiles[4],
        brightfield_threshold=bf_threshold,
        fluorescence_threshold=fl_threshold,
        positive_fraction=positive_fraction,
        cell_intensities=intensities
    )


def create_validation_images(slices: List[SliceData],
                             labeled_images: List[np.ndarray],
                             bf_threshold: int,
                             fl_threshold: int,
                             output_dir: Path) -> None:
    """
    画像認識確認用の可視化を生成
    """
    output_dir.mkdir(parents=True, exist_ok=True)
    n_slices = len(slices)

    # 1. サムネイルモンタージュ（明視野と蛍光の両方）
    print("Creating thumbnail montage...")
    fig, axes = plt.subplots(2, n_slices, figsize=(4*n_slices, 8))
    if n_slices == 1:
        axes = axes.reshape(2, 1)

    for i, s in enumerate(slices):
        # 上段: 明視野
        axes[0, i].imshow(s.brightfield, cmap='gray', vmin=0, vmax=255)
        axes[0, i].set_title(f"{s.slice_id} - Brightfield (ch00)")
        axes[0, i].axis('off')

        # 下段: 蛍光
        axes[1, i].imshow(s.fluorescence, cmap='hot', vmin=0, vmax=50)
        axes[1, i].set_title(f"{s.slice_id} - Fluorescence (ch01)")
        axes[1, i].axis('off')

    plt.suptitle(f'Thumbnail Montage\nBF threshold={bf_threshold}, FL threshold={fl_threshold}',
                 fontsize=14, fontweight='bold')
    plt.tight_layout()
    plt.savefig(output_dir / 'thumbnail_montage.png', dpi=150, bbox_inches='tight', facecolor='white')
    plt.close()

    # 2. 細胞検出結果
    print("Creating cell detection overlay...")
    fig, axes = plt.subplots(2, n_slices, figsize=(4*n_slices, 8))
    if n_slices == 1:
        axes = axes.reshape(2, 1)

    for i, (s, labeled) in enumerate(zip(slices, labeled_images)):
        n_cells = labeled.max()

        # 上段: 明視野 + 細胞境界
        axes[0, i].imshow(s.brightfield, cmap='gray', vmin=0, vmax=255)
        # 境界を描画
        boundaries = measure.find_contours(labeled > 0, 0.5)
        for boundary in boundaries:
            axes[0, i].plot(boundary[:, 1], boundary[:, 0], 'r-', linewidth=0.5)
        axes[0, i].set_title(f"{s.slice_id}: {n_cells} cells detected")
        axes[0, i].axis('off')

        # 下段: 蛍光 + 細胞マスク
        overlay = np.zeros((*s.fluorescence.shape, 3), dtype=np.float32)
        overlay[:, :, 0] = s.fluorescence / 255.0  # R: 蛍光
        overlay[:, :, 1] = (labeled > 0).astype(float) * 0.3  # G: マスク
        axes[1, i].imshow(overlay)
        axes[1, i].set_title(f"Fluorescence + Cell mask")
        axes[1, i].axis('off')

    plt.suptitle('Cell Detection Results', fontsize=14, fontweight='bold')
    plt.tight_layout()
    plt.savefig(output_dir / 'cell_detection_overlay.png', dpi=150, bbox_inches='tight', facecolor='white')
    plt.close()

    # 3. メタデータレポート
    print("Creating metadata report...")
    metadata = []
    for s, labeled in zip(slices, labeled_images):
        metadata.append({
            'slice_id': s.slice_id,
            'brightfield_file': s.brightfield_filename,
            'fluorescence_file': s.fluorescence_filename,
            'width': s.brightfield.shape[1],
            'height': s.brightfield.shape[0],
            'bf_min': int(s.brightfield.min()),
            'bf_max': int(s.brightfield.max()),
            'bf_mean': round(s.brightfield.mean(), 2),
            'fl_min': int(s.fluorescence.min()),
            'fl_max': int(s.fluorescence.max()),
            'fl_mean': round(s.fluorescence.mean(), 2),
            'bf_threshold': bf_threshold,
            'fl_threshold': fl_threshold,
            'n_cells_detected': int(labeled.max())
        })

    df = pd.DataFrame(metadata)
    df.to_csv(output_dir / 'image_metadata.csv', index=False)
    print(f"  Saved: {output_dir / 'image_metadata.csv'}")


def create_fcm_histogram(stats: SliceStatistics, output_path: Path,
                         log_scale: bool = True) -> None:
    """
    FCMスタイルのヒストグラムを生成（細胞単位）
    """
    fig, ax = plt.subplots(figsize=(8, 6))

    intensities = stats.cell_intensities

    if len(intensities) == 0:
        ax.text(0.5, 0.5, 'No cells detected', ha='center', va='center', fontsize=14)
        ax.set_title(f'{stats.slice_id} - No Data')
        plt.savefig(output_path, dpi=300, bbox_inches='tight', facecolor='white')
        plt.close()
        return

    # ヒストグラム作成
    if log_scale:
        # 対数スケール用ビン
        min_val = max(0.1, intensities[intensities > 0].min() if np.any(intensities > 0) else 0.1)
        max_val = max(intensities.max(), 1)
        bins = np.logspace(np.log10(min_val), np.log10(max_val + 1), 50)

        # 0の値を別途カウント
        zero_count = np.sum(intensities == 0)
        positive_intensities = intensities[intensities > 0]

        if len(positive_intensities) > 0:
            counts, bin_edges = np.histogram(positive_intensities, bins=bins)
            bin_centers = (bin_edges[:-1] + bin_edges[1:]) / 2

            # 密度正規化
            total = len(intensities)
            density = counts / total

            ax.bar(bin_centers, density, width=np.diff(bin_edges), alpha=0.6,
                   color='red', edgecolor='darkred', linewidth=0.5)

            ax.set_xscale('log')
            ax.set_xlim(min_val * 0.5, max_val * 2)
    else:
        counts, bins = np.histogram(intensities, bins=50, range=(0, max(intensities.max(), 1)))
        bin_centers = (bins[:-1] + bins[1:]) / 2
        density = counts / len(intensities)

        ax.bar(bin_centers, density, width=np.diff(bins)[0], alpha=0.6,
               color='red', edgecolor='darkred', linewidth=0.5)

    # 閾値ライン
    if stats.fluorescence_threshold > 0:
        ax.axvline(x=stats.fluorescence_threshold, color='blue', linestyle='--',
                   linewidth=1.5, label=f'FL Threshold={stats.fluorescence_threshold}')

    # 統計値アノテーション
    textstr = '\n'.join([
        f'N cells = {stats.n_cells:,}',
        f'Mean = {stats.mean:.2f}',
        f'Median = {stats.median:.2f}',
        f'Geo.Mean = {stats.geometric_mean:.2f}',
        f'CV = {stats.cv:.1f}%',
        f'Positive = {stats.positive_fraction*100:.1f}%'
    ])
    props = dict(boxstyle='round', facecolor='wheat', alpha=0.8)
    ax.text(0.95, 0.95, textstr, transform=ax.transAxes, fontsize=10,
            verticalalignment='top', horizontalalignment='right', bbox=props)

    ax.set_xlabel('Mean Fluorescence Intensity per Cell')
    ax.set_ylabel('Fraction of Cells')
    ax.set_title(f'FCM-Style Histogram - {stats.slice_id}')
    if stats.fluorescence_threshold > 0:
        ax.legend(loc='upper left')

    plt.tight_layout()
    plt.savefig(output_path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.close()


def create_overlay_histogram(stats_list: List[SliceStatistics],
                             output_path: Path, log_scale: bool = True) -> None:
    """
    オーバーレイ比較ヒストグラムを生成
    """
    fig, ax = plt.subplots(figsize=(10, 6))

    colors = plt.cm.Set1(np.linspace(0, 1, len(stats_list)))

    all_intensities = []
    for stats in stats_list:
        if len(stats.cell_intensities) > 0:
            all_intensities.extend(stats.cell_intensities)

    if len(all_intensities) == 0:
        ax.text(0.5, 0.5, 'No data', ha='center', va='center', fontsize=14)
        plt.savefig(output_path, dpi=300, bbox_inches='tight', facecolor='white')
        plt.close()
        return

    all_intensities = np.array(all_intensities)

    if log_scale:
        min_val = max(0.1, all_intensities[all_intensities > 0].min() if np.any(all_intensities > 0) else 0.1)
        max_val = all_intensities.max()
        bins = np.logspace(np.log10(min_val), np.log10(max_val + 1), 50)
    else:
        bins = np.linspace(0, all_intensities.max(), 50)

    for stats, color in zip(stats_list, colors):
        intensities = stats.cell_intensities
        if len(intensities) == 0:
            continue

        positive = intensities[intensities > 0]
        if len(positive) == 0:
            continue

        counts, _ = np.histogram(positive, bins=bins)
        density = counts / len(intensities)
        bin_centers = (bins[:-1] + bins[1:]) / 2

        # スムージング
        if len(density) > 5:
            try:
                smoothed = savgol_filter(density, window_length=5, polyorder=2)
                smoothed = np.maximum(smoothed, 0)
            except:
                smoothed = density
        else:
            smoothed = density

        ax.plot(bin_centers, smoothed, linewidth=2,
                label=f'{stats.slice_id} (N={stats.n_cells}, Mean={stats.mean:.1f})', color=color)

    if log_scale:
        ax.set_xscale('log')

    ax.set_xlabel('Mean Fluorescence Intensity per Cell')
    ax.set_ylabel('Fraction of Cells')
    ax.set_title('Overlay Comparison - All Slices (Cell-based)')
    ax.legend(loc='upper right')
    ax.grid(True, alpha=0.3)

    plt.tight_layout()
    plt.savefig(output_path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.close()


def create_statistics_comparison(stats_list: List[SliceStatistics],
                                 output_path: Path) -> None:
    """
    統計比較バーチャートを生成
    """
    fig, axes = plt.subplots(2, 2, figsize=(12, 10))

    slice_ids = [s.slice_id for s in stats_list]
    x = np.arange(len(slice_ids))
    width = 0.6

    # 1. 細胞数
    ax1 = axes[0, 0]
    n_cells = [s.n_cells for s in stats_list]
    bars = ax1.bar(x, n_cells, width, color='#2E86AB')
    ax1.set_xlabel('Slice')
    ax1.set_ylabel('Number of Cells')
    ax1.set_title('Cell Count')
    ax1.set_xticks(x)
    ax1.set_xticklabels(slice_ids)
    for bar, n in zip(bars, n_cells):
        ax1.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 0.5,
                f'{n}', ha='center', va='bottom', fontsize=9)

    # 2. Mean / Median / Geometric Mean
    ax2 = axes[0, 1]
    means = [s.mean for s in stats_list]
    medians = [s.median for s in stats_list]
    geo_means = [s.geometric_mean for s in stats_list]

    bar_width = 0.25
    ax2.bar(x - bar_width, means, bar_width, label='Mean', color='#2E86AB')
    ax2.bar(x, medians, bar_width, label='Median', color='#A23B72')
    ax2.bar(x + bar_width, geo_means, bar_width, label='Geo.Mean', color='#F18F01')

    ax2.set_xlabel('Slice')
    ax2.set_ylabel('Fluorescence Intensity')
    ax2.set_title('Central Tendency (per Cell)')
    ax2.set_xticks(x)
    ax2.set_xticklabels(slice_ids)
    ax2.legend()

    # 3. CV (%)
    ax3 = axes[1, 0]
    cvs = [s.cv for s in stats_list]
    bars = ax3.bar(x, cvs, width, color='#28A745')
    ax3.set_xlabel('Slice')
    ax3.set_ylabel('CV (%)')
    ax3.set_title('Coefficient of Variation')
    ax3.set_xticks(x)
    ax3.set_xticklabels(slice_ids)
    for bar, cv in zip(bars, cvs):
        ax3.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 0.5,
                f'{cv:.1f}%', ha='center', va='bottom', fontsize=9)

    # 4. 陽性率
    ax4 = axes[1, 1]
    pos_fracs = [s.positive_fraction * 100 for s in stats_list]
    bars = ax4.bar(x, pos_fracs, width, color='#DC3545')
    ax4.set_xlabel('Slice')
    ax4.set_ylabel('Positive Fraction (%)')
    ax4.set_title(f'Positive Cells (FL >= threshold)')
    ax4.set_xticks(x)
    ax4.set_xticklabels(slice_ids)
    ax4.set_ylim(0, 105)
    for bar, frac in zip(bars, pos_fracs):
        ax4.text(bar.get_x() + bar.get_width()/2, bar.get_height() + 1,
                f'{frac:.1f}%', ha='center', va='bottom', fontsize=9)

    plt.suptitle('Statistics Comparison Across Slices (Cell-based)', fontsize=14, fontweight='bold')
    plt.tight_layout()
    plt.savefig(output_path, dpi=300, bbox_inches='tight', facecolor='white')
    plt.close()


def export_statistics_csv(stats_list: List[SliceStatistics], output_path: Path) -> None:
    """統計情報をCSVに出力"""
    data = []
    for s in stats_list:
        data.append({
            'slice_id': s.slice_id,
            'n_cells': s.n_cells,
            'mean_fluorescence': round(s.mean, 3),
            'median_fluorescence': round(s.median, 3),
            'std_fluorescence': round(s.std, 3),
            'geometric_mean': round(s.geometric_mean, 3),
            'cv_percent': round(s.cv, 2),
            'p5': round(s.p5, 3),
            'p25': round(s.p25, 3),
            'p50': round(s.p50, 3),
            'p75': round(s.p75, 3),
            'p95': round(s.p95, 3),
            'brightfield_threshold': s.brightfield_threshold,
            'fluorescence_threshold': s.fluorescence_threshold,
            'positive_fraction': round(s.positive_fraction, 4)
        })

    df = pd.DataFrame(data)
    df.to_csv(output_path, index=False)
    print(f"Statistics exported to: {output_path}")


def export_cell_data_csv(all_cells: List[CellData], output_path: Path) -> None:
    """個別細胞データをCSVに出力"""
    data = []
    for c in all_cells:
        data.append({
            'slice_id': c.slice_id,
            'cell_id': c.cell_id,
            'area_pixels': c.area,
            'centroid_y': round(c.centroid[0], 1),
            'centroid_x': round(c.centroid[1], 1),
            'mean_fluorescence': round(c.mean_fluorescence, 3),
            'integrated_fluorescence': round(c.integrated_fluorescence, 1),
            'max_fluorescence': c.max_fluorescence,
            'min_fluorescence': c.min_fluorescence
        })

    df = pd.DataFrame(data)
    df.to_csv(output_path, index=False)
    print(f"Cell data exported to: {output_path}")


def main():
    """メイン解析パイプライン"""
    print("=" * 60)
    print("Texas-Red Fluorescence Intensity Analysis (Revised)")
    print("Cell-based FCM-Style Analysis")
    print("=" * 60)

    # パス設定
    script_dir = Path(__file__).parent
    data_dir = script_dir
    output_dir = script_dir / 'output'

    # 出力ディレクトリ作成
    (output_dir / 'figures').mkdir(parents=True, exist_ok=True)
    (output_dir / 'data').mkdir(parents=True, exist_ok=True)
    (output_dir / 'validation').mkdir(parents=True, exist_ok=True)

    # 1. 画像読み込み
    print("\n[1] Loading image pairs (ch00=Brightfield, ch01=Fluorescence)...")
    slices = load_slice_images(data_dir)

    # 2. 統一閾値算出
    print("\n[2] Calculating unified thresholds from all images...")
    bf_threshold, fl_threshold = calculate_unified_thresholds(slices)

    # 3. 細胞検出
    print("\n[3] Detecting cells from brightfield images...")
    labeled_images = []
    all_cells = []

    for s in slices:
        labeled, n_cells = detect_cells(s.brightfield, bf_threshold)
        labeled_images.append(labeled)

        # 細胞ごとの蛍光強度を計測
        cells = measure_cell_fluorescence(labeled, s.fluorescence, s.slice_id)
        all_cells.extend(cells)

        print(f"  {s.slice_id}: {n_cells} cells detected")

    # 4. 画像認識確認用可視化
    print("\n[4] Creating validation images...")
    create_validation_images(slices, labeled_images, bf_threshold, fl_threshold,
                            output_dir / 'validation')

    # 5. 統計計算
    print("\n[5] Calculating FCM-style statistics (cell-based)...")
    all_stats = []

    for s in slices:
        cells = [c for c in all_cells if c.slice_id == s.slice_id]
        stats = calculate_slice_statistics(cells, s.slice_id, bf_threshold, fl_threshold)
        all_stats.append(stats)

        print(f"  {stats.slice_id}: N={stats.n_cells}, Mean={stats.mean:.2f}, "
              f"Median={stats.median:.2f}, CV={stats.cv:.1f}%, Positive={stats.positive_fraction*100:.1f}%")

    # 6. ヒストグラム生成
    print("\n[6] Generating FCM-style histograms...")
    for stats in all_stats:
        output_path = output_dir / 'figures' / f'histogram_{stats.slice_id}.png'
        create_fcm_histogram(stats, output_path, log_scale=True)
        print(f"  Saved: {output_path.name}")

    # 7. オーバーレイヒストグラム
    print("\n[7] Creating overlay comparison histogram...")
    create_overlay_histogram(all_stats, output_dir / 'figures' / 'histogram_overlay.png', log_scale=True)

    # 8. 統計比較グラフ
    print("\n[8] Creating statistics comparison chart...")
    create_statistics_comparison(all_stats, output_dir / 'figures' / 'statistics_comparison.png')

    # 9. CSV出力
    print("\n[9] Exporting data to CSV...")
    export_statistics_csv(all_stats, output_dir / 'data' / 'statistics.csv')
    export_cell_data_csv(all_cells, output_dir / 'data' / 'cell_data.csv')

    print("\n" + "=" * 60)
    print("Analysis complete!")
    print(f"Output directory: {output_dir}")
    print(f"\nUnified thresholds used:")
    print(f"  Brightfield: {bf_threshold}")
    print(f"  Fluorescence: {fl_threshold}")
    print(f"\nTotal cells analyzed: {len(all_cells)}")
    print("=" * 60)


if __name__ == '__main__':
    main()
