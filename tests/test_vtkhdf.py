"""Tests for the h5py based VTKHDF reader in pyfdstools.extractVTKHDFdata.

The files are built here with h5py in the layout FDS writes: a transient
UnstructuredGrid with one part per mesh in each step.
"""

import os

import numpy as np
import pytest

h5py = pytest.importorskip('h5py')

import pyfdstools as fds  # noqa: E402
from pyfdstools import extractVTKHDFdata as vh  # noqa: E402


def write_vtkhdf(path, times, points, nParts, partSizes, partOffsets, pointOffsets,
                 pointData, pointDataOffsets):
    """Writes a minimal transient VTKHDF UnstructuredGrid.

    Parameters
    ----------
    path : str
        File to write
    times : list
        Time of each step
    points : array(N, 3)
        Every point stored in the file
    nParts : int
        Steps/NumberOfParts, the same for every step
    partSizes : list
        NumberOfPoints of every part stored in the file
    partOffsets, pointOffsets : list
        Steps/PartOffsets and Steps/PointOffsets
    pointData : dict
        Point data arrays keyed by name
    pointDataOffsets : dict
        Steps/PointDataOffsets keyed by name
    """

    nSteps = len(times)
    with h5py.File(path, 'w') as f:
        root = f.create_group('VTKHDF')
        root.attrs['Type'] = np.bytes_(b'UnstructuredGrid')
        root.attrs['Version'] = np.array([2, 0], dtype=np.int32)
        root.create_dataset('Points', data=np.asarray(points, dtype=np.float32))
        root.create_dataset('NumberOfPoints', data=np.asarray(partSizes, dtype=np.int32))
        pd = root.create_group('PointData')
        for name, values in pointData.items():
            pd.create_dataset(name, data=values)
        steps = root.create_group('Steps')
        steps.attrs['NSteps'] = np.int64(nSteps)
        steps.create_dataset('Values', data=np.asarray(times, dtype=np.float32))
        steps.create_dataset('NumberOfParts', data=np.full(nSteps, nParts, dtype=np.int32))
        steps.create_dataset('PartOffsets', data=np.asarray(partOffsets, dtype=np.int32))
        steps.create_dataset('PointOffsets', data=np.asarray(pointOffsets, dtype=np.int32))
        pdo = steps.create_group('PointDataOffsets')
        for name, offsets in pointDataOffsets.items():
            pdo.create_dataset(name, data=np.asarray(offsets, dtype=np.int32))


@pytest.fixture
def static_file(tmp_path):
    """Three steps on fixed points: two parts of 3 and 2 points.

    Like the FDS boundary file, the Points dataset and every step's
    block of point data are sized for 7 points, and the last 2 are
    unused padding that a reader must ignore.
    """

    points = [[0, 0, 0], [1, 0, 0], [2, 0, 0], [0, 1, 0], [1, 1, 0],
              [-9, -9, -9], [-9, -9, -9]]
    temp = np.zeros(21, dtype=np.float32)
    for step in range(3):
        temp[step*7:step*7+5] = 100*step + np.arange(5)
        temp[step*7+5:step*7+7] = -999
    path = str(tmp_path / 'case_Y_pos_00000050.vtkhdf')
    write_vtkhdf(path, times=[0.0, 0.5, 1.0], points=points, nParts=2,
                 partSizes=[3, 2], partOffsets=[0, 0, 0],
                 pointOffsets=[0, 0, 0], pointData={'TEMPERATURE': temp},
                 pointDataOffsets={'TEMPERATURE': [0, 7, 14]})
    return path


@pytest.fixture
def particle_file(tmp_path):
    """Three steps of two meshes in which the particles change.

    Step 0 has no particles, step 1 has tag 7 in mesh 1 and tag 9 in
    mesh 2, and step 2 has tags 7 and 11, both in mesh 1.
    """

    points = [[0.1, 0.1, 0.1], [1.5, 0.5, 0.5],
              [0.2, 0.1, 0.0], [0.3, 0.3, 0.3]]
    tags = np.array([7, 9, 7, 11], dtype=np.int32)
    diameter = np.array([500, 400, 480, 300], dtype=np.float32)
    path = str(tmp_path / 'case_PART_WATER DROPS.vtkhdf')
    write_vtkhdf(path, times=[0.0, 0.5, 1.0], points=points, nParts=2,
                 partSizes=[0, 0, 1, 1, 2, 0], partOffsets=[0, 2, 4],
                 pointOffsets=[0, 0, 2],
                 pointData={'TAG': tags, 'PARTICLE DIAMETER': diameter},
                 pointDataOffsets={'TAG': [0, 0, 2],
                                   'PARTICLE DIAMETER': [0, 0, 2]})
    return path


def test_times_and_quantities(static_file):
    assert np.allclose(vh.readVTKHDFtimes(static_file), [0.0, 0.5, 1.0])
    assert vh.readVTKHDFquantities(static_file) == ['TEMPERATURE']


def test_series_ignores_padding(static_file):
    out = vh.readVTKHDFseries(static_file)
    assert out['points'].shape == (5, 3)
    assert list(out['partSizes']) == [3, 2]
    assert out['data']['TEMPERATURE'].shape == (3, 5)
    for step in range(3):
        assert np.array_equal(out['data']['TEMPERATURE'][step], 100*step + np.arange(5))


def test_step_matches_series(static_file):
    series = vh.readVTKHDFseries(static_file)
    last = vh.readVTKHDFstep(static_file, -1)
    assert last['time'] == pytest.approx(1.0)
    assert np.array_equal(last['points'], series['points'])
    assert np.array_equal(last['data']['TEMPERATURE'], series['data']['TEMPERATURE'][-1])


def test_series_rejects_changing_points(particle_file):
    with pytest.raises(ValueError):
        vh.readVTKHDFseries(particle_file)


def test_smoke3d_bytes_read_unsigned(tmp_path):
    """FDS stores the 0-254 Smoke3D bytes in a signed 8-bit dataset."""

    unsigned = np.array([0, 1, 127, 128, 200, 254], dtype=np.uint8)
    path = str(tmp_path / 'case_SM3D.vtkhdf')
    write_vtkhdf(path, times=[0.0], points=np.zeros((6, 3)), nParts=1,
                 partSizes=[6], partOffsets=[0], pointOffsets=[0],
                 pointData={'SOOT DENSITY': unsigned.view(np.int8),
                            'HRRPUV': unsigned},
                 pointDataOffsets={'SOOT DENSITY': [0], 'HRRPUV': [0]})
    out = vh.readVTKHDFsmoke3d(path)
    for name in ('SOOT DENSITY', 'HRRPUV'):
        assert out['data'][name].dtype == np.uint8
        assert np.array_equal(out['data'][name][0], unsigned)


def test_particles_keyed_by_tag(particle_file):
    tags, times = vh.importVTKHDFParticleFile(particle_file)
    assert sorted(tags.keys()) == [7, 9, 11]
    assert np.allclose(times, [0.0, 0.5, 1.0])
    assert tags[7]['class'] == 'WATER DROPS'
    assert np.allclose(tags[7]['times'], [0.5, 1.0])
    assert np.allclose(tags[7]['xyz'], [[0.1, 0.1, 0.1], [0.2, 0.1, 0.0]])
    assert np.allclose(tags[7]['PARTICLE DIAMETER'], [500, 480])
    assert np.allclose(tags[9]['xyz'], [[1.5, 0.5, 0.5]])
    assert np.allclose(tags[11]['times'], [1.0])
    assert 'TAG' not in tags[7]


def test_case_level_helpers(tmp_path, static_file, particle_file):
    for name in ('case_BNDF.vtkhdf', 'case_SM3D.vtkhdf', 'case_GEOM.vtkhdf',
                 'other_BNDF.vtkhdf'):
        open(str(tmp_path / name), 'w').close()
    files = vh.getVTKHDFFileList(str(tmp_path), 'case')
    assert [os.path.basename(f) for f in files['SLCF']] == ['case_Y_pos_00000050.vtkhdf']
    assert [os.path.basename(f) for f in files['PART']] == ['case_PART_WATER DROPS.vtkhdf']
    assert [os.path.basename(f) for f in files['BNDF']] == ['case_BNDF.vtkhdf']
    assert len(files['SM3D']) == 1 and len(files['GEOM']) == 1

    particles = vh.importVTKHDFParticles(str(tmp_path), 'case')
    assert sorted(particles['tags'].keys()) == [7, 9, 11]
    assert np.allclose(particles['times'], [0.0, 0.5, 1.0])


def test_reader_is_reachable_from_the_package():
    assert fds.readVTKHDFseries is vh.readVTKHDFseries
