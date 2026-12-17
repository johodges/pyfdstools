#-----------------------------------------------------------------------
# Copyright (C) 2020, All rights reserved
#
# Jonathan L. Hodges
#
#-----------------------------------------------------------------------
#=======================================================================
#
# DESCRIPTION:
# This software is part of a python library to assist in developing and
# analyzing simulation results from Fire Dynamics Simulator (FDS).
# FDS is an open source software package developed by NIST. The source
# code is available at: https://github.com/firemodels/fds
#
# This module reads the VTKHDF files FDS writes when &DUMP sets
# WRITE_FORMAT='VTK' or 'BOTH'. It needs only h5py, not vtk: VTKHDF is a
# documented HDF5 layout, so the datasets are read directly.
#
# Every FDS VTKHDF output is a transient UnstructuredGrid. Each output
# time is a "step" made of one "part" per mesh. The points and point
# data of step s start at Steps/PointOffsets[s] and
# Steps/PointDataOffsets/<name>[s], and hold the points of parts
# Steps/PartOffsets[s] to Steps/PartOffsets[s]+Steps/NumberOfParts[s]-1
# in order, each part contributing NumberOfPoints[part] points.
#
#=======================================================================
# # IMPORTS
#=======================================================================
import glob
import os
from collections import defaultdict

import h5py
import numpy as np


def getVTKHDFFileList(resultDir, chid):
    """Lists the VTKHDF files of a case, grouped by output type

    Parameters
    ----------
    resultDir : str
        Directory containing the VTKHDF files
    chid : str
        FDS CHID of the case

    Returns
    -------
    dict
        Dictionary with the keys 'SLCF' (one file per slice plane),
        'BNDF', 'SM3D', 'PART' (one file per particle class) and 'GEOM',
        each holding a sorted list of file paths
    """

    files = {'SLCF': [], 'BNDF': [], 'SM3D': [], 'PART': [], 'GEOM': []}
    pattern = os.path.join(resultDir, glob.escape(chid) + '_*.vtkhdf')
    for file in sorted(glob.glob(pattern)):
        name = os.path.basename(file)[len(chid)+1:-len('.vtkhdf')]
        if name in ('BNDF', 'SM3D', 'GEOM'):
            files[name].append(file)
        elif name.startswith('PART_'):
            files['PART'].append(file)
        else:
            files['SLCF'].append(file)
    return files


def readVTKHDFtimes(file):
    """Returns the time of every step in a VTKHDF file

    Parameters
    ----------
    file : str
        Path to the VTKHDF file

    Returns
    -------
    array(NT)
        Time of each step
    """

    with h5py.File(file, 'r') as f:
        return np.array(f['VTKHDF/Steps/Values'][:], dtype=np.float64)


def readVTKHDFquantities(file):
    """Returns the names of the point data arrays in a VTKHDF file

    Parameters
    ----------
    file : str
        Path to the VTKHDF file

    Returns
    -------
    list
        Names of the point data arrays
    """

    with h5py.File(file, 'r') as f:
        return list(f['VTKHDF/PointData'].keys())


def _stepLayout(root, step):
    """Locates the points of one step

    Parameters
    ----------
    root : h5py.Group
        The VTKHDF group of an open file
    step : int
        Step index

    Returns
    -------
    int
        Offset of the step's first point in Points
    array(NPARTS)
        Number of points in each part of the step
    """

    steps = root['Steps']
    partStart = int(steps['PartOffsets'][step])
    nParts = int(steps['NumberOfParts'][step])
    partSizes = np.array(
        root['NumberOfPoints'][partStart:partStart+nParts], dtype=np.int64)
    pointStart = int(steps['PointOffsets'][step])
    return pointStart, partSizes


def readVTKHDFstep(file, step, quantities=None):
    """Reads the points and point data of one step

    Parameters
    ----------
    file : str
        Path to the VTKHDF file
    step : int
        Step index; negative values count back from the last step
    quantities : list, optional
        Point data arrays to read. Every array is read when omitted

    Returns
    -------
    dict
        Dictionary with the keys:
        'time'      - time of the step
        'points'    - array(N, 3) of point coordinates
        'partSizes' - array(NPARTS) of the points in each part, in the
                      order the parts are stored
        'data'      - dictionary of array(N) keyed by quantity
    """

    with h5py.File(file, 'r') as f:
        root = f['VTKHDF']
        nSteps = int(root['Steps'].attrs['NSteps'])
        if step < 0:
            step = nSteps + step
        if quantities is None:
            quantities = list(root['PointData'].keys())
        pointStart, partSizes = _stepLayout(root, step)
        nPoints = int(np.sum(partSizes))
        out = dict()
        out['time'] = float(root['Steps/Values'][step])
        out['points'] = np.array(
            root['Points'][pointStart:pointStart+nPoints], dtype=np.float32)
        out['partSizes'] = partSizes
        out['data'] = dict()
        for qty in quantities:
            start = int(root['Steps/PointDataOffsets'][qty][step])
            out['data'][qty] = np.array(
                root['PointData'][qty][start:start+nPoints])
    return out


def readVTKHDFseries(file, quantities=None):
    """Reads every step of a VTKHDF file whose points do not change

    FDS writes slices, boundary data and Smoke3D data on fixed points:
    the points are stored once and every step points back to them.
    This reads the points once and stacks the point data of every step.

    Parameters
    ----------
    file : str
        Path to the VTKHDF file
    quantities : list, optional
        Point data arrays to read. Every array is read when omitted

    Returns
    -------
    dict
        Dictionary with the keys:
        'times'     - array(NT) of step times
        'points'    - array(N, 3) of point coordinates
        'partSizes' - array(NPARTS) of the points in each part
        'data'      - dictionary of array(NT, N) keyed by quantity

    Raises
    ------
    ValueError
        If the points or parts change from one step to the next, as
        they do in a particle file
    """

    with h5py.File(file, 'r') as f:
        root = f['VTKHDF']
        steps = root['Steps']
        nSteps = int(steps.attrs['NSteps'])
        if quantities is None:
            quantities = list(root['PointData'].keys())
        pointStart, partSizes = _stepLayout(root, 0)
        for step in range(1, nSteps):
            start, sizes = _stepLayout(root, step)
            if start != pointStart or not np.array_equal(sizes, partSizes):
                raise ValueError(
                    "%s does not use the same points at every step; read "
                    "it one step at a time with readVTKHDFstep." % (file))
        nPoints = int(np.sum(partSizes))
        out = dict()
        out['times'] = np.array(steps['Values'][:], dtype=np.float64)
        out['points'] = np.array(
            root['Points'][pointStart:pointStart+nPoints], dtype=np.float32)
        out['partSizes'] = partSizes
        out['data'] = dict()
        for qty in quantities:
            dset = root['PointData'][qty]
            offsets = np.array(steps['PointDataOffsets'][qty][:], dtype=np.int64)
            data = np.empty((nSteps, nPoints), dtype=dset.dtype)
            for step in range(nSteps):
                data[step, :] = dset[offsets[step]:offsets[step]+nPoints]
            out['data'][qty] = data
    return out


def readVTKHDFsmoke3d(file, quantities=None):
    """Reads the Smoke3D values from a VTKHDF file as unsigned bytes

    FDS scales each Smoke3D value to a byte from 0 to 254 and stores it
    in a signed 8-bit dataset, so values above 127 read back negative.
    They are reinterpreted here as the unsigned bytes FDS computed.

    Parameters
    ----------
    file : str
        Path to the CHID_SM3D.vtkhdf file
    quantities : list, optional
        Smoke3D quantities to read. Every quantity is read when omitted

    Returns
    -------
    dict
        Same layout as :func:`readVTKHDFseries`, with every data array
        of dtype uint8
    """

    out = readVTKHDFseries(file, quantities=quantities)
    for qty in list(out['data'].keys()):
        data = out['data'][qty]
        if data.dtype.itemsize == 1:
            out['data'][qty] = data.view(np.uint8)
    return out


def importVTKHDFParticleFile(file):
    """Reads one VTKHDF particle file

    The returned layout matches the 'tags' entry of
    :func:`pyfdstools.importParticles`, so particle histories from the
    two formats can be compared tag by tag.

    Parameters
    ----------
    file : str
        Path to a CHID_PART_<class>.vtkhdf file

    Returns
    -------
    defaultdict
        Dictionary keyed by particle tag. Each entry holds 'times',
        'xyz' (one array(3) per time), 'class' and one list per particle
        quantity, keyed by quantity name
    array(NT)
        Time of each step
    """

    name = os.path.basename(file)[:-len('.vtkhdf')]
    partClass = name.split('_PART_', 1)[-1]
    tags = defaultdict(bool)
    times = readVTKHDFtimes(file)
    with h5py.File(file, 'r') as f:
        root = f['VTKHDF']
        quantities = [q for q in root['PointData'].keys() if q != 'TAG']
    for step in range(len(times)):
        stepData = readVTKHDFstep(file, step)
        time = np.float32(stepData['time'])
        stepTags = stepData['data']['TAG']
        for j, tag in enumerate(stepTags):
            tag = int(tag)
            if tags[tag] is False:
                tags[tag] = defaultdict(bool)
                tags[tag]['times'] = []
                tags[tag]['xyz'] = []
                tags[tag]['class'] = partClass
                for qty in quantities:
                    tags[tag][qty] = []
            tags[tag]['times'].append(time)
            tags[tag]['xyz'].append(stepData['points'][j])
            for qty in quantities:
                tags[tag][qty].append(stepData['data'][qty][j])
    return tags, times


def importVTKHDFParticles(resultDir, chid):
    """Reads every VTKHDF particle file of a case

    Parameters
    ----------
    resultDir : str
        Directory containing the VTKHDF files
    chid : str
        FDS CHID of the case

    Returns
    -------
    defaultdict
        Dictionary with the keys 'tags' (per particle histories, laid
        out as in :func:`pyfdstools.importParticles`) and 'times' (every
        step time found across the files)
    """

    particle_data = defaultdict(bool)
    particle_data['tags'] = defaultdict(bool)
    allTimes = []
    for file in getVTKHDFFileList(resultDir, chid)['PART']:
        tags, times = importVTKHDFParticleFile(file)
        particle_data['tags'].update(tags)
        allTimes.append(times)
    if len(allTimes) > 0:
        particle_data['times'] = np.unique(np.concatenate(allTimes))
    else:
        particle_data['times'] = np.array([])
    return particle_data
