# Texas-Red Fluorescence Analyzer

Leica Thunder顕微鏡のtile画像からTexas-Red蛍光強度を定量化し、FCMスタイルのヒストグラムを生成する解析パイプライン。

## Features

- **自動細胞検出**: 明視野画像から細胞領域を自動認識
- **シェーディング補正**: 不均一照明による中央部/周辺部の輝度差を補正
- **細胞単位定量**: 各細胞をFCMイベントとして蛍光強度を測定
- **FCMスタイル出力**: フローサイトメトリー風のヒストグラムと統計
- **バッチ処理**: 複数スライスの一括解析

## Installation

```bash
git clone https://github.com/YOUR_USERNAME/texas-red-analyzer.git
cd texas-red-analyzer
pip install -r requirements.txt
```

### Dependencies

- Python 3.8+
- numpy
- pandas
- matplotlib
- seaborn
- scipy
- scikit-image

## Usage

### 1. 画像ファイルの準備

画像ファイルを以下の命名規則で配置:

```
your_data_dir/
├── Day1_TileScan 1_ICC_s00_ch00.tif  # 明視野
├── Day1_TileScan 1_ICC_s00_ch01.tif  # Texas-Red蛍光
├── Day1_TileScan 1_ICC_s01_ch00.tif
├── Day1_TileScan 1_ICC_s01_ch01.tif
└── ...
```

**命名規則**: `*_s{スライス番号}_ch{チャンネル}.tif`
- `ch00`: 明視野画像（細胞検出用）
- `ch01`: Texas-Red蛍光画像（強度定量用）

### 2. 解析実行

```bash
cd your_data_dir
python analyze_texas_red.py
```

### 3. 出力確認

```
output/
├── figures/
│   ├── histogram_s00.png      # 各スライスのFCMヒストグラム
│   ├── histogram_overlay.png  # 全スライス重ね合わせ
│   └── statistics_comparison.png
├── data/
│   ├── statistics.csv         # 統計サマリー
│   └── cell_data.csv          # 個別細胞データ
└── validation/
    ├── thumbnail_montage.png  # 画像サムネイル
    ├── cell_detection_overlay.png  # 検出結果確認
    └── image_metadata.csv
```

## Output Files

### statistics.csv

| Column | Description |
|--------|-------------|
| slice_id | スライスID (s00, s01, ...) |
| n_cells | 検出細胞数 |
| mean_fluorescence | 平均蛍光強度 |
| median_fluorescence | 中央値 |
| geometric_mean | 幾何平均 |
| cv_percent | 変動係数 (%) |
| positive_fraction | 陽性細胞率 |

### cell_data.csv

| Column | Description |
|--------|-------------|
| slice_id | スライスID |
| cell_id | 細胞ID |
| area_pixels | 細胞面積（ピクセル） |
| mean_fluorescence | 平均蛍光強度 |
| max_fluorescence | 最大蛍光強度 |

## Algorithm

### 1. シェーディング補正

不均一照明を補正するため、ガウシアンぼかし（σ=50）で背景を推定し除算:

```
corrected = image / (background + 1) * mean(background)
```

### 2. 細胞検出

1. シェーディング補正後の明視野画像にOtsu閾値を適用
2. 形態学的処理（小オブジェクト除去、穴埋め）
3. サイズフィルタ（70-50000ピクセル）

### 3. 蛍光定量

各細胞領域内の蛍光画像から平均強度を算出

### Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| min_size | 70 | 最小細胞サイズ（ピクセル） |
| max_size | 50000 | 最大細胞サイズ（ピクセル） |
| shading_sigma | 50 | シェーディング補正のσ |

## License

MIT License - see [LICENSE](LICENSE)

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md) for development guidelines.
