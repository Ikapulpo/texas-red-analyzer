# Contributing to Texas-Red Analyzer

Codex等のAIエージェントによる開発継続を想定したガイドラインです。

## Architecture Overview

### Data Flow

```
[Input Images] → [Load] → [Shading Correction] → [Cell Detection] → [Fluorescence Measurement] → [Statistics] → [Output]
     ↓              ↓              ↓                    ↓                     ↓                    ↓            ↓
  ch00.tif    SliceData      correct_shading()    detect_cells()    measure_cell_fluorescence()  SliceStats   CSV/PNG
  ch01.tif
```

### Key Classes

| Class | Purpose | File Location |
|-------|---------|---------------|
| `SliceData` | 1スライスの画像ペアを保持 | analyze_texas_red.py:39 |
| `CellData` | 個別細胞のデータ | analyze_texas_red.py:50 |
| `SliceStatistics` | FCMスタイル統計情報 | analyze_texas_red.py:63 |

### Key Functions

| Function | Purpose | Input | Output |
|----------|---------|-------|--------|
| `load_slice_images()` | 画像読み込み | Path | List[SliceData] |
| `calculate_unified_thresholds()` | 統一閾値算出 | List[SliceData] | (int, int) |
| `correct_shading()` | シェーディング補正 | np.ndarray | np.ndarray |
| `detect_cells()` | 細胞検出 | np.ndarray, int | (np.ndarray, int) |
| `measure_cell_fluorescence()` | 蛍光定量 | np.ndarray, np.ndarray, str | List[CellData] |
| `calculate_slice_statistics()` | 統計計算 | List[CellData], ... | SliceStatistics |

## Coding Guidelines

### Style
- PEP 8準拠
- 全関数に型ヒント必須
- docstringはNumPy形式

### Example
```python
def new_function(image: np.ndarray, threshold: int = 100) -> np.ndarray:
    """
    関数の説明

    Parameters
    ----------
    image : np.ndarray
        入力画像
    threshold : int, optional
        閾値（デフォルト: 100）

    Returns
    -------
    np.ndarray
        処理後画像
    """
    pass
```

## Extension Points

### 新しい細胞検出手法を追加

1. `detect_cells()` 関数を参考に新関数を作成
2. `main()` で呼び出しを切り替え可能に
3. テストを `tests/test_detection.py` に追加

### 新しい統計指標を追加

1. `SliceStatistics` クラスにフィールド追加
2. `calculate_slice_statistics()` で計算
3. `export_statistics_csv()` でCSV出力に追加

### 新しい可視化を追加

1. `create_*()` 形式の関数を作成
2. `main()` から呼び出し
3. 出力先は `output/figures/`

## Testing

### Run Tests

```bash
pytest tests/ -v
```

### Add New Test

```python
# tests/test_detection.py
def test_new_feature(sample_brightfield):
    """新機能のテスト"""
    result = new_function(sample_brightfield)
    assert result.shape == sample_brightfield.shape
```

### Fixtures (conftest.py)

- `sample_brightfield`: 128x128のダミー明視野画像
- `sample_fluorescence`: 128x128のダミー蛍光画像
- `sample_cells`: ダミーCellDataリスト

## Commit Message Convention

```
<type>: <subject>

<body>
```

### Types
- `feat`: 新機能
- `fix`: バグ修正
- `refactor`: リファクタリング
- `docs`: ドキュメント
- `test`: テスト追加・修正
- `chore`: その他

### Examples
```
feat: add watershed segmentation option
fix: handle zero-division in CV calculation
docs: update algorithm description
test: add edge case tests for detect_cells
```

## Pull Request Checklist

- [ ] テストが通る (`pytest tests/ -v`)
- [ ] 型ヒントを追加した
- [ ] docstringを追加した
- [ ] README/docsを更新した（必要な場合）
