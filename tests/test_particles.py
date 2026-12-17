"""Tests for joining particle histories read from several meshes."""

from collections import defaultdict

import numpy as np
import pytest

from pyfdstools.extractParticleData import _mergeParticleHistory


def history(times, xs, diameters):
    h = defaultdict(bool)
    h['times'] = list(times)
    h['xyz'] = [np.array([x, 0.5, 0.0]) for x in xs]
    h['PARTICLE DIAMETER(mu-m)'] = list(diameters)
    h['class'] = 'WATER DROPS'
    return h


def test_histories_from_two_meshes_are_joined_in_time_order():
    """A particle that rolls from mesh 2 into mesh 1 is in both files.

    Mesh 1 is read first, so its later samples come before the earlier
    samples from mesh 2.
    """

    merged = history([3.7, 3.8], [0.9, 0.8], [480, 470])
    _mergeParticleHistory(merged, history([2.4, 2.5, 3.6], [1.5, 1.4, 1.03], [500, 495, 485]))
    assert merged['times'] == [2.4, 2.5, 3.6, 3.7, 3.8]
    assert [p[0] for p in merged['xyz']] == [1.5, 1.4, 1.03, 0.9, 0.8]
    assert merged['PARTICLE DIAMETER(mu-m)'] == [500, 495, 485, 480, 470]
    assert merged['class'] == 'WATER DROPS'


def test_histories_with_different_quantities_are_refused():
    other = history([1.0], [0.1], [400])
    other['PARTICLE TEMPERATURE(C)'] = [20.]
    with pytest.raises(ValueError):
        _mergeParticleHistory(history([0.5], [0.2], [410]), other)
