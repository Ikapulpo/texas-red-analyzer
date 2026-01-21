# Technical Specification

## Input Specification

### File Format
- **Format**: TIFF (8-bit or 16-bit grayscale, or RGB)
- **Size**: 任意（テスト済み: 1024x1024）

### Naming Convention

```
{Prefix}_s{SliceNumber}_ch{Channel}.tif
```

| Component | Format | Example |
|-----------|--------|---------|
| Prefix | 任意の文字列 | `Day1_TileScan 1_ICC` |
| SliceNumber | 2桁の数字 | `00`, `01`, `02` |
| Channel | 2桁の数字 | `00`=明視野, `01`=蛍光 |

### Channel Definition

| Channel | Content | Purpose |
|---------|---------|---------|
| ch00 | Brightfield | 細胞検出（形状・位置） |
| ch01 | Texas-Red Fluorescence | 蛍光強度定量 |

---

## Processing Pipeline

### Step 1: Image Loading (`load_slice_images`)

1. `*_ch00.tif` パターンでファイル検索
2. 対応する `*_ch01.tif` を検索
3. RGB画像の場合は最初のチャンネルを使用
4. `SliceData` オブジェクトに格納

### Step 2: Unified Threshold Calculation (`calculate_unified_thresholds`)

1. 全明視野画像にシェーディング補正を適用
2. 補正後の全ピクセルを結合
3. Otsu法で閾値算出
4. +1のオフセットを加算（経験的調整）

**Rationale**: 個別画像ごとの閾値では、スライス間で検出基準が異なり比較が困難になるため、統一閾値を使用。

### Step 3: Shading Correction (`correct_shading`)

**Algorithm**:
```
background = GaussianBlur(image, sigma=50)
corrected = image / (background + 1) * mean(background)
```

**Purpose**: 顕微鏡の不均一照明（中央が明るい）を補正

### Step 4: Cell Detection (`detect_cells`)

1. シェーディング補正を適用
2. 閾値処理（暗い領域 vs 明るい領域の両方をテスト）
3. 小オブジェクト除去（< min_size）
4. 穴埋め処理
5. 大オブジェクト除去（> max_size）
6. 細胞数が多い方のマスクを採用

### Step 5: Fluorescence Measurement (`measure_cell_fluorescence`)

各検出細胞について:
- `mean_fluorescence`: 細胞領域内の平均蛍光強度
- `integrated_fluorescence`: mean × area
- `max_fluorescence`: 最大値
- `min_fluorescence`: 最小値

### Step 6: Statistics Calculation (`calculate_slice_statistics`)

| Statistic | Formula |
|-----------|---------|
| Mean | Σ(intensity) / N |
| Median | 50th percentile |
| Geometric Mean | exp(Σlog(intensity) / N) |
| CV (%) | (std / mean) × 100 |
| Positive Fraction | count(intensity ≥ threshold) / N |

---

## Parameters

### Detection Parameters

| Parameter | Default | Description | Location |
|-----------|---------|-------------|----------|
| `min_size` | 70 | 最小細胞サイズ（ピクセル） | `detect_cells()` |
| `max_size` | 50000 | 最大細胞サイズ（ピクセル） | `detect_cells()` |
| `shading_sigma` | 50 | ガウシアンぼかしσ | `correct_shading()` |

### Threshold Parameters

| Parameter | Method | Description |
|-----------|--------|-------------|
| `bf_threshold` | Otsu + 1 | 明視野閾値（細胞検出用） |
| `fl_threshold` | Otsu | 蛍光閾値（陽性判定用） |

---

## Output Specification

### statistics.csv

| Column | Type | Description |
|--------|------|-------------|
| slice_id | string | スライスID (例: "s00") |
| n_cells | int | 検出細胞数 |
| mean_fluorescence | float | 平均蛍光強度 |
| median_fluorescence | float | 中央値 |
| std_fluorescence | float | 標準偏差 |
| geometric_mean | float | 幾何平均 |
| cv_percent | float | 変動係数 (%) |
| p5, p25, p50, p75, p95 | float | パーセンタイル |
| brightfield_threshold | int | 使用した明視野閾値 |
| fluorescence_threshold | int | 使用した蛍光閾値 |
| positive_fraction | float | 陽性細胞率 (0-1) |

### cell_data.csv

| Column | Type | Description |
|--------|------|-------------|
| slice_id | string | スライスID |
| cell_id | int | 細胞ID（スライス内で一意） |
| area_pixels | int | 細胞面積（ピクセル） |
| centroid_y | float | 重心Y座標 |
| centroid_x | float | 重心X座標 |
| mean_fluorescence | float | 平均蛍光強度 |
| integrated_fluorescence | float | 積算蛍光強度 |
| max_fluorescence | int | 最大蛍光強度 |
| min_fluorescence | int | 最小蛍光強度 |

---

## Validation Outputs

### thumbnail_montage.png
- 上段: 明視野画像
- 下段: 蛍光画像（疑似カラー）

### cell_detection_overlay.png
- 上段: 明視野 + 細胞境界（赤線）
- 下段: 蛍光 + 細胞マスク（緑）

### image_metadata.csv
- 画像ファイル名、サイズ、輝度範囲、検出細胞数

---

## Dependencies

| Package | Version | Purpose |
|---------|---------|---------|
| numpy | ≥1.20.0 | 配列操作 |
| pandas | ≥1.3.0 | データフレーム |
| matplotlib | ≥3.4.0 | 可視化 |
| seaborn | ≥0.11.0 | 統計プロット |
| scipy | ≥1.7.0 | 画像処理（ガウシアンフィルタ） |
| scikit-image | ≥0.18.0 | 画像処理（閾値、形態学） |
