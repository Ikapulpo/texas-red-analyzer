"""
Pytest fixtures for texas-red-analyzer tests
"""
import pytest
import numpy as np
import sys
from pathlib import Path

# Add parent directory to path for imports
sys.path.insert(0, str(Path(__file__).parent.parent))

from analyze_texas_red import CellData, SliceData, SliceStatistics


@pytest.fixture
def sample_brightfield():
    """
    Generate a sample brightfield image with cell-like dark spots

    Returns
    -------
    np.ndarray
        128x128 uint8 image with simulated cells
    """
    np.random.seed(42)

    # Background with slight gradient (simulating shading)
    y, x = np.mgrid[0:128, 0:128]
    background = 100 + 20 * np.exp(-((x-64)**2 + (y-64)**2) / (2 * 50**2))

    # Add noise
    image = background + np.random.normal(0, 5, (128, 128))

    # Add dark spots (cells)
    cell_positions = [(30, 30), (60, 80), (100, 50), (80, 100)]
    for cy, cx in cell_positions:
        yy, xx = np.ogrid[-cy:128-cy, -cx:128-cx]
        mask = xx**2 + yy**2 <= 10**2
        image[mask] = image[mask] - 40

    return np.clip(image, 0, 255).astype(np.uint8)


@pytest.fixture
def sample_fluorescence():
    """
    Generate a sample fluorescence image with bright spots

    Returns
    -------
    np.ndarray
        128x128 uint8 image with simulated fluorescence
    """
    np.random.seed(42)

    # Dark background
    image = np.random.poisson(2, (128, 128)).astype(float)

    # Add bright spots at cell locations
    cell_positions = [(30, 30), (60, 80), (100, 50), (80, 100)]
    intensities = [50, 30, 80, 10]

    for (cy, cx), intensity in zip(cell_positions, intensities):
        yy, xx = np.ogrid[-cy:128-cy, -cx:128-cx]
        mask = xx**2 + yy**2 <= 10**2
        image[mask] = image[mask] + intensity

    return np.clip(image, 0, 255).astype(np.uint8)


@pytest.fixture
def sample_slice_data(sample_brightfield, sample_fluorescence):
    """
    Generate a sample SliceData object

    Returns
    -------
    SliceData
        Sample slice data with brightfield and fluorescence
    """
    return SliceData(
        slice_id="test",
        brightfield=sample_brightfield,
        fluorescence=sample_fluorescence,
        brightfield_filename="test_ch00.tif",
        fluorescence_filename="test_ch01.tif"
    )


@pytest.fixture
def sample_cells():
    """
    Generate sample CellData list

    Returns
    -------
    List[CellData]
        List of sample cell data
    """
    return [
        CellData(
            cell_id=1,
            slice_id="test",
            area=314,
            centroid=(30.0, 30.0),
            mean_fluorescence=50.0,
            integrated_fluorescence=15700.0,
            max_fluorescence=60,
            min_fluorescence=40
        ),
        CellData(
            cell_id=2,
            slice_id="test",
            area=314,
            centroid=(60.0, 80.0),
            mean_fluorescence=30.0,
            integrated_fluorescence=9420.0,
            max_fluorescence=40,
            min_fluorescence=20
        ),
        CellData(
            cell_id=3,
            slice_id="test",
            area=314,
            centroid=(100.0, 50.0),
            mean_fluorescence=80.0,
            integrated_fluorescence=25120.0,
            max_fluorescence=90,
            min_fluorescence=70
        ),
        CellData(
            cell_id=4,
            slice_id="test",
            area=314,
            centroid=(80.0, 100.0),
            mean_fluorescence=10.0,
            integrated_fluorescence=3140.0,
            max_fluorescence=15,
            min_fluorescence=5
        ),
    ]


@pytest.fixture
def sample_labeled_image():
    """
    Generate a sample labeled image

    Returns
    -------
    np.ndarray
        128x128 int32 labeled image
    """
    labeled = np.zeros((128, 128), dtype=np.int32)

    cell_positions = [(30, 30), (60, 80), (100, 50), (80, 100)]
    for i, (cy, cx) in enumerate(cell_positions, start=1):
        yy, xx = np.ogrid[-cy:128-cy, -cx:128-cx]
        mask = xx**2 + yy**2 <= 10**2
        labeled[mask] = i

    return labeled
