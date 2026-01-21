# CLAUDE.md - Texas-Red 蛍光解析プロジェクト

## プロジェクト概要

Leica Thunder顕微鏡で取得したtile画像からTexas-Red蛍光強度を定量化し、FCMスタイルのヒストグラムを生成する解析パイプライン。

## ディレクトリ構成

```
Texas-Red/
├── analyze_texas_red.py      # メイン解析スクリプト
├── CLAUDE.md                 # このファイル
├── Day1_TileScan 1_ICC_s0X_ch00.tif  # 明視野画像 (X=0-4)
├── Day1_TileScan 1_ICC_s0X_ch01.tif  # Texas-Red蛍光画像
├── Day1_TileScan 1_ICC_s0X.tif       # マージ画像（解析対象外）
└── output/
    ├── figures/              # ヒストグラム・統計グラフ
    ├── data/                 # CSV出力
    └── validation/           # 画像認識確認用
```

## 画像チャンネル定義

| チャンネル | ファイル名パターン | 内容 | 用途 |
|-----------|-------------------|------|------|
| ch00 | `*_ch00.tif` | 明視野 | 細胞検出（形状・数） |
| ch01 | `*_ch01.tif` | Texas-Red蛍光 | 蛍光強度定量 |
| (なし) | `*_s0X.tif` | マージ | 参照用のみ |

## 解析パラメータ

### 閾値設定
- **方式**: 全画像からOtsu法で統一閾値を算出
- **明視野閾値**: 98（細胞検出用）
- **蛍光閾値**: 94（陽性判定用）

### 細胞検出パラメータ
- **最小細胞サイズ**: 100ピクセル
- **最大細胞サイズ**: 50000ピクセル
- **検出方法**: 明視野で暗い領域 or 明るい領域を自動判定

### 定量単位
- **細胞単位**: 各細胞を1イベントとして扱う（FCMスタイル）

## 実行方法

```bash
cd "/Users/jb-ikegami/Library/Mobile Documents/com~apple~CloudDocs/大学院/Jα18/Texas-Red"
python3 analyze_texas_red.py
```

## 出力ファイル

### figures/
- `histogram_s0X.png`: 各スライスのFCMスタイルヒストグラム
- `histogram_overlay.png`: 全スライス重ね合わせ比較
- `statistics_comparison.png`: 統計値比較バーチャート

### data/
- `statistics.csv`: スライスごとの統計サマリー
- `cell_data.csv`: 個別細胞データ（細胞ID、面積、蛍光強度など）

### validation/
- `thumbnail_montage.png`: 明視野・蛍光のサムネイル一覧
- `cell_detection_overlay.png`: 細胞検出結果の可視化
- `image_metadata.csv`: 画像メタデータ

## 統計指標

| 指標 | 説明 |
|------|------|
| n_cells | 検出細胞数 |
| mean_fluorescence | 細胞あたり平均蛍光強度 |
| median_fluorescence | 中央値 |
| geometric_mean | 幾何平均 |
| cv_percent | 変動係数 (%) |
| positive_fraction | 陽性細胞率（蛍光閾値以上） |

## 依存ライブラリ

```
numpy
pandas
matplotlib
seaborn
scipy
scikit-image
```

## 注意事項

- 画像ファイル名のパターン `Day1_TileScan 1_ICC_s0X_chYY.tif` を維持すること
- 新しいサンプルを追加する場合は同じ命名規則に従う
- 閾値は全画像から再計算されるため、サンプル追加時は再実行が必要

## 変更履歴

- 2026-01-21: 初版作成
  - ch00を明視野、ch01を蛍光として再設計
  - 統一閾値（全画像からOtsu）を導入
  - 細胞単位の定量に変更
