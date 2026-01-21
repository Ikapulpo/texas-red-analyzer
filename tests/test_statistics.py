"""
Tests for statistics calculation functions
"""
import pytest
import numpy as np
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent))

from analyze_texas_red import (
    calculate_slice_statistics,
    measure_cell_fluorescence,
    CellData
)


class TestCalculateSliceStatistics:
    """Tests for calculate_slice_statistics function"""

    def test_basic_statistics(self, sample_cells):
        """Should calculate basic statistics correctly"""
        stats = calculate_slice_statistics(
            sample_cells,
            slice_id="test",
            bf_threshold=90,
            fl_threshold=50
        )

        assert stats.n_cells == 4
        assert stats.slice_id == "test"

    def test_mean_calculation(self, sample_cells):
        """Mean should be calculated correctly"""
        stats = calculate_slice_statistics(
            sample_cells,
            slice_id="test",
            bf_threshold=90,
            fl_threshold=50
        )

        expected_mean = (50 + 30 + 80 + 10) / 4  # 42.5
        assert abs(stats.mean - expected_mean) < 0.01

    def test_median_calculation(self, sample_cells):
        """Median should be calculated correctly"""
        stats = calculate_slice_statistics(
            sample_cells,
            slice_id="test",
            bf_threshold=90,
            fl_threshold=50
        )

        # Values: 10, 30, 50, 80 -> median = (30+50)/2 = 40
        expected_median = 40.0
        assert abs(stats.median - expected_median) < 0.01

    def test_cv_calculation(self, sample_cells):
        """CV should be calculated correctly"""
        stats = calculate_slice_statistics(
            sample_cells,
            slice_id="test",
            bf_threshold=90,
            fl_threshold=50
        )

        intensities = np.array([50, 30, 80, 10])
        expected_cv = (np.std(intensities) / np.mean(intensities)) * 100

        assert abs(stats.cv - expected_cv) < 0.1

    def test_positive_fraction(self, sample_cells):
        """Positive fraction should count cells above threshold"""
        stats = calculate_slice_statistics(
            sample_cells,
            slice_id="test",
            bf_threshold=90,
            fl_threshold=50  # Values >= 50: [50, 80] = 2 cells
        )

        expected_fraction = 2 / 4  # 0.5
        assert abs(stats.positive_fraction - expected_fraction) < 0.01

    def test_percentiles(self, sample_cells):
        """Percentiles should be calculated"""
        stats = calculate_slice_statistics(
            sample_cells,
            slice_id="test",
            bf_threshold=90,
            fl_threshold=50
        )

        # Just verify they exist and are in reasonable range
        assert stats.p5 <= stats.p25 <= stats.p50 <= stats.p75 <= stats.p95

    def test_empty_cells(self):
        """Should handle empty cell list"""
        stats = calculate_slice_statistics(
            [],
            slice_id="empty",
            bf_threshold=90,
            fl_threshold=50
        )

        assert stats.n_cells == 0
        assert stats.mean == 0
        assert stats.positive_fraction == 0

    def test_cell_intensities_stored(self, sample_cells):
        """Cell intensities should be stored for histograms"""
        stats = calculate_slice_statistics(
            sample_cells,
            slice_id="test",
            bf_threshold=90,
            fl_threshold=50
        )

        assert len(stats.cell_intensities) == 4
        assert set(stats.cell_intensities) == {10, 30, 50, 80}


class TestMeasureCellFluorescence:
    """Tests for measure_cell_fluorescence function"""

    def test_measures_all_cells(self, sample_labeled_image, sample_fluorescence):
        """Should measure all labeled cells"""
        cells = measure_cell_fluorescence(
            sample_labeled_image,
            sample_fluorescence,
            slice_id="test"
        )

        # Sample has 4 cells
        assert len(cells) == 4

    def test_cell_properties(self, sample_labeled_image, sample_fluorescence):
        """Cells should have valid properties"""
        cells = measure_cell_fluorescence(
            sample_labeled_image,
            sample_fluorescence,
            slice_id="test"
        )

        for cell in cells:
            assert cell.slice_id == "test"
            assert cell.area > 0
            assert cell.mean_fluorescence >= 0
            assert cell.max_fluorescence >= cell.min_fluorescence

    def test_integrated_fluorescence(self, sample_labeled_image, sample_fluorescence):
        """Integrated fluorescence should be mean * area"""
        cells = measure_cell_fluorescence(
            sample_labeled_image,
            sample_fluorescence,
            slice_id="test"
        )

        for cell in cells:
            expected = cell.mean_fluorescence * cell.area
            assert abs(cell.integrated_fluorescence - expected) < 0.1


class TestGeometricMean:
    """Tests for geometric mean calculation edge cases"""

    def test_with_zero_values(self):
        """Should handle cells with zero fluorescence"""
        cells = [
            CellData(1, "test", 100, (10, 10), 0.0, 0.0, 0, 0),
            CellData(2, "test", 100, (20, 20), 10.0, 1000.0, 15, 5),
        ]

        stats = calculate_slice_statistics(cells, "test", 90, 50)

        # Geometric mean should only consider positive values
        assert abs(stats.geometric_mean - 10.0) < 0.01

    def test_all_zero_values(self):
        """Should handle all-zero fluorescence"""
        cells = [
            CellData(1, "test", 100, (10, 10), 0.0, 0.0, 0, 0),
            CellData(2, "test", 100, (20, 20), 0.0, 0.0, 0, 0),
        ]

        stats = calculate_slice_statistics(cells, "test", 90, 50)

        assert stats.geometric_mean == 0
