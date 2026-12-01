#!/usr/bin/env python3
"""
omezarr_converter.py

Resave a Zeiss .czi file (or a single multi-dimensional .tif/.tiff) as an
OME-Zarr (NGFF v0.4) dataset plus a BigDataViewer/BigStitcher-compatible
dataset.xml, equivalent to using Fiji > Plugins > BigStitcher >
"Define Multi-View Dataset" + "Resave as OME-Zarr".

Supports:
  - CZI: reads T (time), C (channel), Z (z-stack) and S (scenes -> BigStitcher
    "tiles") straight from the CZI dimension metadata, no assumptions needed.
  - ND2 (Nikon NIS-Elements): reads T (time), C (channel), Z (z-stack) and P
    (xy stage position -> BigStitcher "tiles") via the `nd2` package. Tile
    stage coordinates come from the file's XYPosLoop experiment metadata,
    when present. RGB ND2 files aren't specially handled yet.
  - TIFF: a single file, either an ImageJ hyperstack or a plain OME-TIFF.
    Axis order is auto-detected from the TIFF metadata when possible; if the
    file has no axis metadata (a "naked" TIFF), pass --order / --channels /
    --slices / --frames yourself.
  - OME companion datasets (one plain TIFF per timepoint/channel, described
    by an OME-XML '.ome' companion file -- e.g. 'Position 1_Settings 1/
    t0001_561.tif, t0001_488.tif, ... + <name>.ome'): point it at the
    experiment folder holding the 'Position <N>...' folders (every position
    becomes one tile of the same dataset) or at a single Position folder.
    Sizes, pixel size, channels and the exact file/IFD of every plane come
    from the companion file; '..._max' projection folders are ignored.
  - Luxendo (TruLive3D / InVi SPIM / MuVi SPIM) raw HDF5: point it at the
    session folder (or its 'raw' subfolder, or one stack subfolder inside
    'raw'). Each 'stack_<S>-..._channel_<C>-..._obj_<obj>/Cam_<camera>_NNNNN.
    {json,lux.h5}' pair becomes one timepoint of one BigStitcher view; stack
    -> tile, (channel, camera) -> BigStitcher channel (dual-camera systems
    split one acquisition across two cameras, which are genuinely different
    fluorescence channels). Tile/stage position and pixel size are read from
    each timepoint's own json ("affine_to_sample"), reproducing the same
    physical placement as Luxendo's own bdv.xml export. Per-tile Z depth is
    read from the actual HDF5 array (not assumed constant across tiles).

Output layout (why: bigdataviewer-omezarr, the module BigStitcher uses to
read OME-Zarr, only supports OME-NGFF v0.4 and only ever looks at a single
(t=0, c=0) slice of whatever zarr array a given setup/timepoint points to.
So instead of writing one big TCZYX array, every (channel, tile, timepoint)
combination gets its own small 5D array (1,1,Z,Y,X) inside the zarr store,
and dataset.xml maps each BigStitcher "view" to its array):

  <output>.ome.zarr/
    setup0/timepoint0/0      (+ optional /1, /2 ... downsampled pyramid levels)
    setup0/timepoint1/0
    setup1/timepoint0/0
    ...
  <output>.xml                BigDataViewer/BigStitcher SpimData XML

Data is streamed plane-by-plane / volume-by-volume rather than loaded as one
block, since this is meant to run on TB-scale light-sheet data on the HIVE
workstation. Each (channel, tile, timepoint) view is independent, so pass
--workers N to process N of them at once across separate processes (real
multi-core use, not just threads) -- this is where CZI decompression and
zarr/blosc compression actually spend their time.

Requires: aicspylibczi, nd2, tifffile, h5py, zarr>=3, numcodecs, numpy
    pip install aicspylibczi nd2 tifffile h5py "zarr>=3" numcodecs numpy

Usage:
    python omezarr_converter.py input.czi
    python omezarr_converter.py input.nd2
    python omezarr_converter.py input.tif --pixel-size 0.146 0.146 0.3
    python omezarr_converter.py input.tif --order TCZYX --channels 2 --slices 40
    python omezarr_converter.py /path/to/session          # Luxendo, session root
    python omezarr_converter.py /path/to/session/raw      # Luxendo, raw/ folder
"""

import argparse
import os
import re
import sys
import threading
import time
import types
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor
from xml.dom import minidom
from pathlib import Path

import numpy as np
import zarr
import numcodecs
import numcodecs.blosc
import h5py


# --------------------------------------------------------------------------
# Small container describing whatever we're converting, regardless of
# whether it came from a CZI or a TIFF.
# --------------------------------------------------------------------------
class DatasetInfo:
    def __init__(self, n_t, n_c, n_z, size_y, size_x, dtype,
                 n_tiles=1, channel_names=None, tile_positions_um=None,
                 voxel_size_um=(1.0, 1.0, 1.0), extra_dims=None,
                 n_scenes=1, n_mosaic=1, pixel_size_found=True,
                 pixel_size_ambiguous_unit=False):
        self.n_t = n_t
        self.n_t_source = n_t  # original count in the input file; convert() may shrink self.n_t
        self.n_c = n_c
        self.n_z = n_z
        self.size_y = size_y
        self.size_x = size_x
        self.dtype = dtype
        self.n_tiles = n_tiles
        self.n_scenes = n_scenes  # CZI "S" dimension
        self.n_mosaic = n_mosaic  # CZI "M" dimension (mosaic tile within a scene)
        self.channel_names = channel_names or [f"channel{c}" for c in range(n_c)]
        # list of (x_um, y_um) per tile, relative to tile 0. None if unknown.
        self.tile_positions_um = tile_positions_um
        self.voxel_size_um = voxel_size_um  # (x, y, z) in micrometers
        # True if the pixel size came from an explicit override or was actually
        # found in the file's own metadata; False if we had to fall back to the
        # 1.0/1.0/1.0 default. Used by the GUI to flag files that need a manual
        # pixel size before conversion.
        self.pixel_size_found = pixel_size_found
        # True if the pixel size had to be converted from some unit other than
        # micrometers (mm/cm/inch/nm/...) rather than being read as micrometers
        # directly. Unit conversions are a common source of silent off-by-1000
        # style errors, so the GUI flags these for a manual double-check even
        # though a value was technically found.
        self.pixel_size_ambiguous_unit = pixel_size_ambiguous_unit
        # CZI dimensions other than X/Y/Z/T/C/S/M that are present with size > 1
        # (e.g. multiple illuminations, phases, rotations). We don't split these
        # out as separate views -- just always read index 0 of each -- but we
        # keep the names so read_czi_volume can pin them.
        self.extra_dims = extra_dims or []

    def __str__(self):
        extra = f"  extra dims (pinned to index 0): {self.extra_dims}" if self.extra_dims else ""
        return (f"T={self.n_t}  C={self.n_c}  Z={self.n_z}  "
                f"Y={self.size_y}  X={self.size_x}  tiles={self.n_tiles}  "
                f"dtype={self.dtype}  voxel size (x,y,z) um={self.voxel_size_um}{extra}")


# CZI PixelType strings -> numpy dtype. Covers the standard mono/fluorescence
# types this script deals with; anything else falls back to actually decoding
# a sample plane (see below).
_CZI_PIXEL_TYPE_TO_DTYPE = {
    'Gray8': 'uint8',
    'Gray16': 'uint16',
    'Gray32': 'uint32',
    'Gray32Float': 'float32',
    'Gray64': 'uint64',
    'Gray64Float': 'float64',
    'Bgr24': 'uint8',
    'Bgr48': 'uint16',
    'Bgr96Float': 'float32',
}


# --------------------------------------------------------------------------
# CZI reading
# --------------------------------------------------------------------------
def open_czi(path):
    from aicspylibczi import CziFile
    return CziFile(str(path))


def inspect_czi(czi, pixel_size_override=None):
    dims_shape = czi.get_dims_shape()[0]  # dict: {'X': (0,2048), 'Y': (...), 'Z': (...), 'C': (...), 'T': (...), 'S': (...)}

    def dim_len(key):
        if key in dims_shape:
            lo, hi = dims_shape[key]
            return hi - lo
        return 1

    n_t = dim_len('T')
    n_c = dim_len('C')
    n_z = dim_len('Z')
    n_s = dim_len('S')  # scenes -> treated as BigStitcher tiles
    n_m = dim_len('M')  # mosaic tile within a scene -> also treated as BigStitcher tiles
    n_tiles = n_s * n_m
    size_y = dim_len('Y')
    size_x = dim_len('X')

    # Some CZIs carry other dimensions too (illumination, phase, rotation, ...).
    # We don't split these into separate views -- just always take index 0 of
    # each -- but we still need to *pin* them when reading, or aicspylibczi
    # hands back an array with an extra axis that breaks the (Z, Y, X)
    # assumption everywhere else in this script.
    extra_dims = [k for k in dims_shape if k not in ('X', 'Y', 'Z', 'T', 'C', 'S', 'M') and dim_len(k) > 1]
    if extra_dims:
        print(f"  [warn] this CZI also has {[(k, dim_len(k)) for k in extra_dims]} "
              f"(dimension, size) -- using index 0 along each. If you actually need "
              f"these split out as separate views, let me know which dimension matters.",
              file=sys.stderr)

    # dtype: prefer the metadata-only pixel_type lookup (near-instant, no
    # decompression) over actually decoding a sample plane. Only fall back to
    # a real decode if the pixel type is unrecognized or inconsistent across
    # subblocks ("Invalid") -- a rare edge case.
    dtype = None
    try:
        dtype_name = _CZI_PIXEL_TYPE_TO_DTYPE.get(czi.pixel_type)
        if dtype_name:
            dtype = np.dtype(dtype_name)
    except Exception:
        pass
    if dtype is None:
        sample_kwargs = {k: dims_shape[k][0] for k in ('S', 'M', 'T', 'C', 'Z', *extra_dims) if k in dims_shape}
        sample, _ = czi.read_image(**sample_kwargs)
        dtype = np.squeeze(sample).dtype

    voxel_size_um = pixel_size_override
    channel_names = None
    tile_positions_um = None

    try:
        meta = czi.meta  # xml.etree.ElementTree.Element
        if voxel_size_um is None:
            scaling = {}
            for dist in meta.findall(".//Scaling/Items/Distance"):
                axis = dist.attrib.get("Id")
                val = dist.find("Value")
                if axis in ("X", "Y", "Z") and val is not None and val.text:
                    scaling[axis] = float(val.text) * 1e6  # meters -> micrometers
            if "X" in scaling and "Y" in scaling:
                voxel_size_um = (scaling.get("X", 1.0), scaling.get("Y", 1.0), scaling.get("Z", 1.0))

        chans = meta.findall(".//Information/Image/Dimensions/Channels/Channel")
        if chans:
            names = [c.attrib.get("Name", f"channel{i}") for i, c in enumerate(chans)]
            if len(names) == n_c:
                channel_names = names
    except Exception as exc:
        print(f"  [warn] could not fully parse CZI metadata ({exc}); "
              f"falling back to defaults for whatever wasn't recovered", file=sys.stderr)

    pixel_size_found = voxel_size_um is not None
    if voxel_size_um is None:
        print("  [warn] no pixel size found in CZI metadata and none given via "
              "--pixel-size; defaulting to 1.0,1.0,1.0 um", file=sys.stderr)
        voxel_size_um = (1.0, 1.0, 1.0)

    # Tile positions, so BigStitcher opens with tiles roughly on-grid instead of
    # all stacked at the origin. Two sources, tried in order of preference:
    if n_m > 1:
        # Real per-mosaic-tile pixel bounding boxes -- the most accurate source,
        # since it comes straight from each tile's own subblock position.
        try:
            positions = {}
            for s in range(n_s):
                for m in range(n_m):
                    kwargs = {'M': m}
                    if n_s > 1:
                        kwargs['S'] = s
                    # Pin every other dimension too (C, T, Z, ...) -- a tile's
                    # position doesn't vary by channel/timepoint, but libCZI's
                    # bounding-box lookup needs an unambiguous single subblock
                    # to answer from, and errors ("more than 1 tile matched")
                    # if we only specify M/S while other dimensions vary.
                    for k in dims_shape:
                        if k not in ('X', 'Y', 'M', 'S'):
                            kwargs[k] = dims_shape[k][0]
                    bbox = czi.get_mosaic_tile_bounding_box(**kwargs)
                    positions[s * n_m + m] = (bbox.x * voxel_size_um[0], bbox.y * voxel_size_um[1])
            x0, y0 = positions[0]
            tile_positions_um = [(positions[i][0] - x0, positions[i][1] - y0) for i in range(n_tiles)]
        except Exception as exc:
            print(f"  [warn] could not read mosaic tile positions ({exc}); tiles will open "
                  f"stacked at the same position -- use BigStitcher's own registration "
                  f"(e.g. phase correlation / grid arrangement) to place them.", file=sys.stderr)
    elif n_s > 1:
        # No mosaic -- tiles are separate Scenes. Prefer the same kind of
        # pixel-accurate bounding box we use for mosaic tiles (straight from
        # the subblock data, no unit/coordinate-system ambiguity) over parsing
        # stage CenterPosition out of the XML, which is fragile: the XML path
        # varies across ZEN versions, and stage-vs-image axis orientation
        # isn't guaranteed to match without extra sign/rotation handling.
        try:
            boxes = czi.get_all_scene_bounding_boxes()
            if len(boxes) == n_s:
                positions = {idx: (bbox.x * voxel_size_um[0], bbox.y * voxel_size_um[1])
                             for idx, bbox in boxes.items()}
                x0, y0 = positions[0]
                tile_positions_um = [(positions[i][0] - x0, positions[i][1] - y0) for i in range(n_s)]
        except Exception as exc:
            print(f"  [warn] could not read scene bounding boxes ({exc}); trying stage "
                  f"CenterPosition from the XML metadata instead ...", file=sys.stderr)

        if tile_positions_um is None:
            # Fallback: stage CenterPosition from the XML metadata.
            try:
                meta = czi.meta
                positions = {}
                for scene in meta.findall(".//Information/Image/Dimensions/S/Scenes/Scene"):
                    idx = scene.attrib.get("Index")
                    pos_el = scene.find("CenterPosition")
                    if idx is not None and pos_el is not None and pos_el.text:
                        x_str, y_str = pos_el.text.split(",")
                        positions[int(idx)] = (float(x_str), float(y_str))
                if len(positions) == n_s:
                    x0, y0 = positions[0]
                    tile_positions_um = [(positions[i][0] - x0, positions[i][1] - y0) for i in range(n_s)]
                else:
                    print(f"  [warn] could not find CenterPosition for all {n_s} scenes in the "
                          f"XML metadata either; tiles will open stacked at the same position -- "
                          f"use BigStitcher's own registration (e.g. phase correlation / grid "
                          f"arrangement) to place them.", file=sys.stderr)
            except Exception as exc:
                print(f"  [warn] could not read scene stage positions from XML metadata either "
                      f"({exc}); tiles will open stacked at the same position -- use BigStitcher's "
                      f"own registration (e.g. phase correlation / grid arrangement) to place "
                      f"them.", file=sys.stderr)

    return DatasetInfo(n_t, n_c, n_z, size_y, size_x, dtype,
                        n_tiles=n_tiles, channel_names=channel_names,
                        tile_positions_um=tile_positions_um,
                        voxel_size_um=voxel_size_um, extra_dims=extra_dims,
                        n_scenes=n_s, n_mosaic=n_m, pixel_size_found=pixel_size_found)


def read_czi_volume(czi, info, tile, t, c, z_range=None, y_range=None, x_range=None):
    """Return a (Z, Y, X) numpy array for one (tile, timepoint, channel),
    optionally cropped to z_range/y_range/x_range (each a (start, end) tuple,
    end exclusive, in the source file's original pixel coordinates)."""
    kwargs = {}
    if info.n_tiles > 1:
        s_idx, m_idx = divmod(tile, info.n_mosaic)
        if info.n_scenes > 1:
            kwargs['S'] = s_idx
        if info.n_mosaic > 1:
            kwargs['M'] = m_idx
    if info.n_t_source > 1:
        kwargs['T'] = t
    if info.n_c > 1:
        kwargs['C'] = c
    for dim in info.extra_dims:
        kwargs[dim] = 0

    if z_range:
        # Read only the requested Z planes rather than the whole stack --
        # matters on TB-scale light-sheet data where most of Z may be unused.
        planes = [np.squeeze(czi.read_image(Z=z, **kwargs)[0]) for z in range(*z_range)]
        vol = np.stack(planes, axis=0)
    else:
        img, _ = czi.read_image(**kwargs)
        vol = np.squeeze(img)
        if info.n_z == 1:
            vol = vol[np.newaxis, ...]

    if y_range:
        vol = vol[:, y_range[0]:y_range[1], :]
    if x_range:
        vol = vol[:, :, x_range[0]:x_range[1]]

    if vol.ndim != 3:
        raise ValueError(
            f"expected a (Z,Y,X) volume but got shape {vol.shape} for tile={tile} t={t} c={c} -- "
            f"this CZI has a dimension this script doesn't know how to handle yet "
            f"(dims pinned to index 0 so far: {info.extra_dims}). Please report the file's "
            f"dimensions (shown in the 'Detected dataset' line) so support can be added.")
    return vol


# --------------------------------------------------------------------------
# ND2 (Nikon NIS-Elements) reading
#
# Uses the `nd2` package (pip install nd2) -- a pure-Python reader, so no JVM
# or Nikon SDK binaries needed, matching how this script reads everything
# else. Axis letters follow that library's own convention: T=time, C=channel,
# Z=z-slice, P=xy stage position (-> a BigStitcher tile), Y/X=image plane,
# S=RGB component (not handled specially here -- see the warning below).
# --------------------------------------------------------------------------
def open_nd2(path):
    import nd2
    return nd2.ND2File(str(path))


def inspect_nd2(nd2file, pixel_size_override=None):
    sizes = nd2file.sizes  # e.g. {'T': 3, 'P': 2, 'C': 2, 'Z': 5, 'Y': 512, 'X': 512}
    n_t = sizes.get('T', 1)
    n_c = sizes.get('C', 1)
    n_z = sizes.get('Z', 1)
    n_tiles = sizes.get('P', 1)
    size_y = sizes['Y']
    size_x = sizes['X']
    dtype = nd2file.dtype

    if getattr(nd2file, 'is_rgb', False):
        print("  [warn] this ND2 file is RGB (has an extra per-channel R/G/B component axis); "
              "this script doesn't split that out specially yet, which may give unexpected "
              "results. Please report this file if you need RGB ND2 support.", file=sys.stderr)

    channel_names = None
    try:
        meta = nd2file.metadata
        chans = getattr(meta, 'channels', None)
        if chans:
            names = [ch.channel.name for ch in chans]
            if len(names) == n_c:
                channel_names = names
    except Exception as exc:
        print(f"  [warn] could not read ND2 channel names ({exc}); using generic names",
              file=sys.stderr)

    voxel_size_um = pixel_size_override
    if voxel_size_um is None:
        try:
            vs = nd2file.voxel_size()
            voxel_size_um = (vs.x, vs.y, vs.z)
        except Exception as exc:
            print(f"  [warn] could not read ND2 voxel size ({exc})", file=sys.stderr)

    pixel_size_found = voxel_size_um is not None
    if voxel_size_um is None:
        print("  [warn] no pixel size found in ND2 metadata and none given via "
              "--pixel-size; defaulting to 1.0,1.0,1.0 um", file=sys.stderr)
        voxel_size_um = (1.0, 1.0, 1.0)

    # Tile (xy stage position) coordinates, from the XYPosLoop in the
    # experiment definition, if this acquisition has one.
    tile_positions_um = None
    if n_tiles > 1:
        try:
            xy_loop = next((loop for loop in nd2file.experiment
                            if getattr(loop, 'type', None) == 'XYPosLoop'), None)
            if xy_loop is not None:
                points = xy_loop.parameters.points
                if len(points) == n_tiles:
                    x0, y0 = points[0].stagePositionUm.x, points[0].stagePositionUm.y
                    tile_positions_um = [
                        (p.stagePositionUm.x - x0, p.stagePositionUm.y - y0) for p in points]
            if tile_positions_um is None:
                print(f"  [warn] could not match {n_tiles} tile position(s) from the ND2 "
                      f"experiment metadata; tiles will open stacked at the same position -- "
                      f"use BigStitcher's own registration (e.g. phase correlation / grid "
                      f"arrangement) to place them.", file=sys.stderr)
        except Exception as exc:
            print(f"  [warn] could not read ND2 stage positions ({exc}); tiles will open "
                  f"stacked at the same position -- use BigStitcher's own registration "
                  f"(e.g. phase correlation / grid arrangement) to place them.", file=sys.stderr)

    return DatasetInfo(n_t, n_c, n_z, size_y, size_x, dtype,
                        n_tiles=n_tiles, channel_names=channel_names,
                        tile_positions_um=tile_positions_um,
                        voxel_size_um=voxel_size_um, n_scenes=n_tiles, n_mosaic=1,
                        pixel_size_found=pixel_size_found)


def read_nd2_volume(nd2file, info, tile, t, c, z_range=None, y_range=None, x_range=None):
    """Return a (Z, Y, X) numpy array for one (tile, timepoint, channel).

    Reads via to_dask() and only computes the requested slice -- the P/T/C
    axes are indexed down to a single position each (dask only pulls in the
    chunks actually needed for that), so this doesn't load the whole file
    just to get one view."""
    sizes = nd2file.sizes
    idx = []
    for ax in sizes:
        if ax == 'T' and info.n_t_source > 1:
            idx.append(t)
        elif ax == 'C' and info.n_c > 1:
            idx.append(c)
        elif ax == 'P' and info.n_tiles > 1:
            idx.append(tile)
        elif ax in ('T', 'C', 'P'):
            idx.append(0)
        else:
            idx.append(slice(None))  # Z, Y, X (and S if RGB) pass through whole

    vol = np.asarray(nd2file.to_dask()[tuple(idx)])
    if vol.ndim == 2:
        vol = vol[np.newaxis, ...]  # no Z axis in this file -- single plane

    if z_range:
        vol = vol[z_range[0]:z_range[1]]
    if y_range:
        vol = vol[:, y_range[0]:y_range[1], :]
    if x_range:
        vol = vol[:, :, x_range[0]:x_range[1]]

    if vol.ndim != 3:
        raise ValueError(
            f"expected a (Z,Y,X) volume but got shape {vol.shape} for tile={tile} t={t} c={c} -- "
            f"this ND2 has axes this script doesn't know how to handle yet (sizes={dict(sizes)}). "
            f"Please report the file's dimensions so support can be added.")
    return vol


# --------------------------------------------------------------------------
# TIFF reading
# --------------------------------------------------------------------------
def inspect_tiff(path, order_override=None, n_c_override=None, n_z_override=None,
                  n_t_override=None, pixel_size_override=None):
    import tifffile
    tf = tifffile.TiffFile(str(path))
    series = tf.series[0]
    shape = series.shape
    axes = order_override if order_override else series.axes  # e.g. 'TZCYX'

    if len(axes) != len(shape):
        raise ValueError(f"axis order '{axes}' does not match TIFF series shape {shape}; "
                          f"pass --order explicitly (e.g. --order TZCYX)")

    dims = dict(zip(axes, shape))
    if 'Y' not in dims or 'X' not in dims:
        raise ValueError(f"could not identify Y/X axes in '{axes}'; pass --order explicitly")

    n_t = n_t_override or dims.get('T', 1)
    n_c = n_c_override or dims.get('C', 1)
    n_z = n_z_override or dims.get('Z', 1)
    size_y = dims['Y']
    size_x = dims['X']
    dtype = series.dtype

    _UNIT_TO_UM = {'um': 1.0, 'micron': 1.0, 'microns': 1.0, 'micrometer': 1.0, 'micrometre': 1.0,
                   'micrometers': 1.0, 'micrometres': 1.0, 'µm': 1.0, 'μm': 1.0,
                   'nm': 1e-3, 'mm': 1e3, 'cm': 1e4, 'inch': 25400.0, 'in': 25400.0}

    def _normalize_unit(s):
        """Some Bio-Formats/OME-TIFF-derived files (e.g. a 'BinaryOnly'
        OME-TIFF companion export) end up with a literal, un-decoded
        '\\u00b5' escape sequence sitting in the unit field as plain text --
        i.e. the seven characters backslash-u-0-0-B-5-m, not the actual
        micron sign. ImageJ's own Properties dialog silently decodes this
        for display, so the file looks correctly calibrated in Fiji even
        though the raw string doesn't match 'um'/'µm' at all until it's
        decoded the same way first."""
        if not s:
            return s
        s = re.sub(r'\\u([0-9a-fA-F]{4})', lambda m: chr(int(m.group(1), 16)), s)
        return s.lower()

    voxel_size_um = pixel_size_override
    pixel_size_ambiguous_unit = False
    if voxel_size_um is None:
        try:
            # Tier 1: explicit OME-XML calibration, when present. Also read its
            # unit attributes rather than assuming micrometers -- OME allows any
            # unit there (nm, mm, ...), and silently assuming um would be wrong.
            if tf.ome_metadata:
                def ome_val(attr):
                    m = re.search(rf'{attr}="([\d.eE+-]+)"', tf.ome_metadata)
                    return float(m.group(1)) if m else None
                def ome_unit(attr):
                    m = re.search(rf'{attr}Unit="([^"]+)"', tf.ome_metadata)
                    return m.group(1).lower() if m else 'um'  # OME defaults to um when unstated
                x_val, y_val, z_val = ome_val("PhysicalSizeX"), ome_val("PhysicalSizeY"), ome_val("PhysicalSizeZ")
                if x_val and y_val:
                    x_to_um = _UNIT_TO_UM.get(ome_unit("PhysicalSizeX"))
                    y_to_um = _UNIT_TO_UM.get(ome_unit("PhysicalSizeY"))
                    if x_to_um and y_to_um:
                        z_to_um = _UNIT_TO_UM.get(ome_unit("PhysicalSizeZ"), 1.0) if z_val else 1.0
                        voxel_size_um = (x_val * x_to_um, y_val * y_to_um, (z_val or 1.0) * z_to_um)
                        pixel_size_ambiguous_unit = x_to_um != 1.0 or y_to_um != 1.0

            # Tier 2: the ImageJ hyperstack convention -- XResolution/YResolution
            # are pixels-per-"unit", and the real-world unit is given by
            # imagej_metadata['unit'] (ImageJ deliberately writes ResolutionUnit=1
            # "none" on the plain TIFF tag and keeps calibration in its own block).
            if voxel_size_um is None and tf.imagej_metadata:
                unit = _normalize_unit(str(tf.imagej_metadata.get('unit', '')))
                to_um = _UNIT_TO_UM.get(unit)
                xres = tf.pages[0].tags.get('XResolution')
                yres = tf.pages[0].tags.get('YResolution')
                if to_um and xres is not None and yres is not None:
                    x_ppu = xres.value[0] / xres.value[1]
                    y_ppu = yres.value[0] / yres.value[1]
                    z_um = float(tf.imagej_metadata['spacing']) if 'spacing' in tf.imagej_metadata else 1.0
                    voxel_size_um = ((1.0 / x_ppu) * to_um, (1.0 / y_ppu) * to_um, z_um)
                    pixel_size_ambiguous_unit = to_um != 1.0

            # Tier 3: a lenient regex over the raw ImageDescription text for
            # "unit=..."/"spacing=..." key=value pairs, for files where tifffile
            # didn't recognize the description as a proper ImageJ block (it
            # requires an exact "ImageJ=" prefix) but the same key=value pairs
            # are still in there -- e.g. a description that's been trimmed or
            # re-saved by another tool. Fiji's own reader is more lenient about
            # this than tifffile's imagej_metadata parser, which is why a file
            # can show a calibrated pixel size in Fiji's Properties dialog even
            # though tf.imagej_metadata came back empty here.
            if voxel_size_um is None:
                desc_tag = tf.pages[0].tags.get('ImageDescription')
                desc = desc_tag.value if desc_tag is not None else None
                if desc:
                    unit_m = re.search(r'unit=(\S+)', desc)
                    spacing_m = re.search(r'spacing=([\d.eE+-]+)', desc)
                    unit = _normalize_unit(unit_m.group(1)) if unit_m else None
                    to_um = _UNIT_TO_UM.get(unit)
                    xres = tf.pages[0].tags.get('XResolution')
                    yres = tf.pages[0].tags.get('YResolution')
                    if to_um and xres is not None and yres is not None and xres.value[0] and yres.value[0]:
                        x_ppu = xres.value[0] / xres.value[1]
                        y_ppu = yres.value[0] / yres.value[1]
                        z_um = float(spacing_m.group(1)) if spacing_m else 1.0
                        voxel_size_um = ((1.0 / x_ppu) * to_um, (1.0 / y_ppu) * to_um, z_um)
                        pixel_size_ambiguous_unit = to_um != 1.0

            # Tier 4 (last resort): the plain baseline TIFF tags (no ImageJ
            # block, no OME-XML, no recognizable description) -- XResolution/
            # YResolution are pixels-per-ResolutionUnit, where ResolutionUnit is
            # a standard TIFF enum: 2 = inch, 3 = cm (1 = "none", which tells us
            # nothing). This never states micrometers directly, so it's always
            # flagged as needing a manual check. Reading it costs nothing extra:
            # tifffile already parsed every tag when it opened the file, so this
            # is just a dict lookup, not another pass over the file.
            if voxel_size_um is None:
                res_unit_tag = tf.pages[0].tags.get('ResolutionUnit')
                xres = tf.pages[0].tags.get('XResolution')
                yres = tf.pages[0].tags.get('YResolution')
                to_um = {2: 25400.0, 3: 10000.0}.get(res_unit_tag.value if res_unit_tag else None)
                if to_um and xres is not None and yres is not None and xres.value[0] and yres.value[0]:
                    x_ppu = xres.value[0] / xres.value[1]
                    y_ppu = yres.value[0] / yres.value[1]
                    # No standard tag for Z spacing outside ImageJ/OME metadata --
                    # leave it at 1.0 um; the GUI will still flag this file so the
                    # actual Z step can be entered manually if it matters.
                    voxel_size_um = ((1.0 / x_ppu) * to_um, (1.0 / y_ppu) * to_um, 1.0)
                    pixel_size_ambiguous_unit = True
        except Exception as exc:
            print(f"  [warn] could not parse pixel size from TIFF tags ({exc})", file=sys.stderr)

    pixel_size_found = voxel_size_um is not None
    if voxel_size_um is None:
        print("  [warn] no pixel size found in TIFF metadata and none given via "
              "--pixel-size; defaulting to 1.0,1.0,1.0 um", file=sys.stderr)
        voxel_size_um = (1.0, 1.0, 1.0)

    axes_order = axes  # remember for reading
    return DatasetInfo(n_t, n_c, n_z, size_y, size_x, dtype,
                        n_tiles=1, voxel_size_um=voxel_size_um,
                        pixel_size_found=pixel_size_found,
                        pixel_size_ambiguous_unit=pixel_size_ambiguous_unit), tf, series, axes_order


def read_tiff_volume(series, axes_order, info, t, c, z_range=None, y_range=None, x_range=None):
    """Return a (Z, Y, X) numpy array for one (timepoint, channel) by asarray-ing
    the whole series once (cached on first call) and indexing into it.
    A single TIFF file is assumed to comfortably fit in RAM/mmap; series.asarray()
    uses memory-mapping when possible so this stays light on actual usage.
    Optionally cropped to z_range/y_range/x_range (each a (start, end) tuple,
    end exclusive, in the source file's original pixel coordinates)."""
    if not hasattr(series, "_full_array_cache"):
        series._full_array_cache = series.asarray()
    arr = series._full_array_cache
    index = []
    for ax in axes_order:
        if ax == 'T':
            index.append(t if info.n_t_source > 1 else 0)
        elif ax == 'C':
            index.append(c if info.n_c > 1 else 0)
        elif ax in ('Y', 'X'):
            index.append(slice(None))
        elif ax == 'Z':
            index.append(slice(None))
        else:
            index.append(0)  # any other axis (e.g. a singleton "S") -> first plane
    vol = arr[tuple(index)]
    if vol.ndim == 2:  # no Z axis in the source -> single plane
        vol = vol[np.newaxis, ...]

    if z_range:
        vol = vol[z_range[0]:z_range[1]]
    if y_range:
        vol = vol[:, y_range[0]:y_range[1], :]
    if x_range:
        vol = vol[:, :, x_range[0]:x_range[1]]
    return vol


# --------------------------------------------------------------------------
# Luxendo (TruLive3D / InVi SPIM / MuVi SPIM) HDF5 reading
#
# Layout on disk, one session:
#   <session>/
#     raw/
#       stack_<S>-<stack_desc>_channel_<C>-<chan_desc>_obj_<objective>/
#         Cam_<camera>_00000.json   Cam_<camera>_00000.lux.h5   (timepoint 0)
#         Cam_<camera>_00001.json   Cam_<camera>_00001.lux.h5   (timepoint 1)
#         ...
#     main_raw.lux.h5   (external-link "index" file, not read here)
#     bdv.xml / bdv.h5  (Luxendo's own BigDataViewer export, not read here)
#     images.json       (optional manifest -- not required, not currently used)
#
# Each Cam_<camera>_NNNNN.lux.h5 holds one (tile, channel, camera, timepoint)
# volume as a single 3D "Data" dataset (Z, Y, X). Its sidecar .json is the
# authoritative source for voxel size and stage/tile position -- see
# _compose_affine_to_sample() below. "camera" (e.g. long/short) is a second,
# genuinely different fluorescence channel on dual-camera Luxendo systems
# (split off a single acquisition by a dichroic), so it's folded into the
# BigStitcher "channel" attribute alongside the nominal channel index, not
# treated as a tile or an extra view axis.
# --------------------------------------------------------------------------
_LUX_STACK_DIR_RE = re.compile(
    r"^stack_(?P<stack>\d+)(?:-(?P<stack_desc>.*?))?_channel_(?P<channel>\d+)"
    r"(?:-(?P<channel_desc>.*?))?_obj_(?P<objective>.+)$"
)
_LUX_FILE_RE = re.compile(r"^Cam_(?P<camera>.+?)_(?P<tp>\d+)\.json$")


def _find_luxendo_raw_dirs(root, max_depth=4):
    """Bounded search (default: 4 levels deep) under `root` for directories
    that directly contain at least one 'stack_..._channel_..._obj_...'
    subfolder -- i.e. candidate Luxendo raw/ folders. Fallback for when the
    user points the converter at a folder above the session root (e.g. a
    folder holding several sessions, or the sessions folder itself), so
    they don't have to navigate all the way down to 'raw' by hand. Stops
    descending as soon as a directory matches (no need to look inside its
    own stack_.../ subfolders), so this stays cheap even over a slow/
    network-mounted share, and still finds every sibling session rather
    than stopping at the first one."""
    root = Path(root)
    if not root.is_dir():
        return []
    found = []
    root_depth = len(root.parts)
    for dirpath, dirnames, _filenames in os.walk(root):
        current = Path(dirpath)
        if len(current.parts) - root_depth > max_depth:
            dirnames[:] = []
            continue
        if any(_LUX_STACK_DIR_RE.match(d) for d in dirnames):
            found.append(current)
            dirnames[:] = []  # this dir IS a raw dir -- no need to descend into it
    return found


def _looks_like_luxendo_dir(path):
    """True if `path` is (or directly contains, as './raw') a Luxendo raw
    acquisition directory -- i.e. it directly contains at least one
    'stack_..._channel_..._obj_...' subfolder -- or contains one somewhere
    a few levels further down (see _find_luxendo_raw_dirs)."""
    path = Path(path)
    if not path.is_dir():
        return False
    candidates = [path, path / "raw"]
    for cand in candidates:
        if cand.is_dir() and any(_LUX_STACK_DIR_RE.match(p.name) for p in cand.iterdir() if p.is_dir()):
            return True
    return bool(_find_luxendo_raw_dirs(path))


def find_luxendo_raw_dir(input_path):
    """Accepts the session root (containing a 'raw' subfolder), the 'raw'
    folder itself, a single stack subfolder, or a folder further up the
    tree (e.g. one holding several sessions, or the sessions folder
    itself) -- and returns the 'raw' folder to scan. In the last case, a
    bounded search a few levels down finds it automatically; if more than
    one session is found, this raises rather than silently guessing."""
    path = Path(input_path)
    if _LUX_STACK_DIR_RE.match(path.name) and path.is_dir():
        return path.parent
    if path.is_dir() and any(_LUX_STACK_DIR_RE.match(p.name) for p in path.iterdir() if p.is_dir()):
        return path
    if (path / "raw").is_dir():
        return path / "raw"
    if path.is_dir():
        found = _find_luxendo_raw_dirs(path)
        if len(found) == 1:
            print(f"  [note] '{input_path}' isn't itself a Luxendo raw folder -- found one "
                  f"automatically a few levels down: {found[0]}", file=sys.stderr)
            return found[0]
        if len(found) > 1:
            listing = "\n".join(f"    - {p}" for p in sorted(found))
            raise ValueError(
                f"'{input_path}' contains more than one Luxendo dataset -- point the converter "
                f"at one of these specifically:\n{listing}")
    raise ValueError(
        f"'{input_path}' doesn't look like a Luxendo dataset -- expected either a folder "
        f"containing a 'raw' subfolder, the 'raw' folder itself (directly containing "
        f"'stack_..._channel_..._obj_...' subfolders), one such stack subfolder, or a folder "
        f"a few levels above one of these.")


# --------------------------------------------------------------------------
# "Numbered ND2 series" folders -- an acquisition that writes one .nd2 file
# per (position, timepoint) instead of one growing file with an internal T
# axis. Files look like:
#
#   Time00000_PointControl_Pos1_Channel638_Seq0000.nd2
#   Time00000_PointCis_10uM_48h_Channel638_Seq0001.nd2
#   Time00001_PointControl_Pos1_Channel638_Seq0004.nd2
#   ...
#
# Files are grouped into series by everything between "Time#####_" and the
# extension, with any trailing "_Seq####" stripped off first -- it's just a
# global running counter across all series interleaved together, not part
# of what identifies a series, and the Seq suffix is optional (not every
# acquisition tool adds one). Each series becomes its own growing dataset
# (own .ome.zarr/.xml), with the Time##### number as that series' own,
# locally-numbered timepoint index.
# --------------------------------------------------------------------------
_NUMBERED_ND2_RE = re.compile(r'^Time(\d+)_(.+)\.nd2$', re.IGNORECASE)
_NUMBERED_ND2_SEQ_SUFFIX_RE = re.compile(r'_Seq\d+$', re.IGNORECASE)


def find_numbered_nd2_series(folder):
    """Scans `folder` (top-level files only, not recursive) for files
    matching the Time#####_<series>[_Seq####].nd2 pattern and groups them
    by <series>. Returns {series_name: {time_index: Path, ...}, ...},
    sorted by series name -- empty if the folder has no such files (or
    doesn't exist)."""
    folder = Path(folder)
    series = {}
    if not folder.is_dir():
        return series
    for p in sorted(folder.iterdir()):
        if not p.is_file():
            continue
        m = _NUMBERED_ND2_RE.match(p.name)
        if not m:
            continue
        time_idx = int(m.group(1))
        key = _NUMBERED_ND2_SEQ_SUFFIX_RE.sub('', m.group(2))
        series.setdefault(key, {})[time_idx] = p
    return dict(sorted(series.items()))


def _looks_like_numbered_nd2_folder(path):
    """True if `path` is a folder containing at least one file matching
    the numbered-ND2-series naming pattern (see find_numbered_nd2_series)."""
    return bool(find_numbered_nd2_series(path))


def _nd2_time_digit_width(files_by_time):
    """Zero-padding width used by this series' own Time##### filenames
    (e.g. 5 for "Time00000_..."), so a completion-marker filename can be
    built with matching padding. Falls back to 5 (the width in every
    example seen so far) if it can't be determined for some reason."""
    for p in files_by_time.values():
        m = _NUMBERED_ND2_RE.match(p.name)
        if m:
            return len(m.group(1))
    return 5


def _contiguous_count_from_zero(time_indices, marker_dir=None, marker_digits=5):
    """How many of 0, 1, 2, ... are present with no gaps, given a set/
    iterable of available (possibly sparse, possibly out-of-order) integer
    time indices. E.g. {0,1,2} -> 3; {0,1,3} -> 2 (waiting on 2); {} -> 0.

    If marker_dir is given, a timepoint additionally requires a completion-
    marker file to exist there -- "{t:0{marker_digits}d}.txt", e.g.
    "00000.txt" for timepoint 0 -- before it counts as available. Some
    acquisition tools pre-allocate each .nd2 file at its final size
    immediately on creation, so the file existing (or even being a stable
    size) doesn't mean that timepoint has actually finished being written
    across every position; a separate marker file, written by the
    acquisition software only once a timepoint truly is complete, is the
    reliable signal in that case."""
    available = set(time_indices)
    n = 0
    while n in available:
        if marker_dir is not None:
            marker_path = Path(marker_dir) / f"{n:0{marker_digits}d}.txt"
            if not marker_path.is_file():
                break
        n += 1
    return n


def _numbered_nd2_available_timepoints(time_indices, marker_dir=None, marker_digits=5):
    """Like _contiguous_count_from_zero, but doesn't give up at the first
    gap -- distinguishes "still being acquired" (a trailing gap, nothing
    later exists yet) from "genuinely missing" (a gap with a LATER
    timepoint already available). Acquisition writes timepoints in order,
    so a later timepoint being complete is itself the evidence that an
    earlier hole isn't mid-write -- it's a dropped/corrupted timepoint and
    should be skipped, not treated as "stop here and wait forever".

    Returns (n_t, missing_timepoints):
      - n_t: 1 + the highest available timepoint index, exactly like
        _contiguous_count_from_zero returned before (callers keep using
        range(n_t) the same way).
      - missing_timepoints: indices < n_t that are NOT available (no
        completion marker, or with markers disabled, no source file at
        all) -- to be recorded as missing views rather than attempted.
        Always empty when the dataset is genuinely contiguous so far.

    A trailing gap (the tail of time_indices/markers, with nothing later
    to confirm it's really missing rather than in-progress) is never put
    in missing_timepoints -- n_t simply stops short of it, same as before,
    so an in-progress acquisition still waits rather than skipping ahead."""
    available = set(time_indices)
    if marker_dir is not None:
        have = {t for t in available
                if (Path(marker_dir) / f"{t:0{marker_digits}d}.txt").is_file()}
    else:
        have = set(available)
    if not have:
        return 0, set()
    n_t = max(have) + 1
    missing = set(range(n_t)) - have
    return n_t, missing


# --------------------------------------------------------------------------
# OME-XML companion datasets -- a folder of plain per-(timepoint, channel)
# TIFF files described by one OME-XML ".ome"/".companion.ome" sidecar file,
# the standard Bio-Formats "companion file" convention. Layout on disk:
#
#   <experiment>/                      e.g. 20260922_..._CAAX-mCherry_Embryos
#     Position 1_Settings 1/
#       <something>.ome                (the companion file -- name may vary)
#       t0001_561.tif  t0001_488.tif ...
#       t0002_561.tif  t0002_488.tif ...
#     Position 1_Settings 1_max/       (maximum projections -- ignored)
#     Position 2_Settings 1/
#       ...
#
# Every "Position <N>..." folder is one spatial TILE of the same dataset (a
# multi-position acquisition), so an experiment folder becomes ONE output
# with n_tiles = number of positions, exactly like a CZI mosaic/multi-scene
# file. A single "Position <N>..." folder can also be given directly, in
# which case just that one position is converted (n_tiles = 1).
#
# Everything about the dataset is read from the companion file itself --
# sizes, dtype, pixel size, channel names/order, and, crucially, the exact
# file + IFD every (Z, C, T) plane lives in (its <TiffData> blocks) -- so the
# per-file naming convention ("t0001_<channel>.tif") is never parsed or
# assumed anywhere; it only has to match what the companion file says.
# --------------------------------------------------------------------------
_OME_POSITION_DIR_RE = re.compile(r'^Position (\d+)(?:$|[_ ].*$)', re.IGNORECASE)

# PhysicalSize*Unit -> factor to micrometers. OME's own default unit (when
# the attribute is absent) is micrometers.
_OME_UNIT_TO_UM = {
    "\u00b5m": 1.0, "\u03bcm": 1.0, "um": 1.0, "micron": 1.0, "micrometer": 1.0,
    "nm": 1e-3, "\u00c5": 1e-4, "mm": 1e3, "cm": 1e4, "m": 1e6,
}

_OME_TYPE_TO_DTYPE = {
    "int8": "int8", "int16": "int16", "int32": "int32",
    "uint8": "uint8", "uint16": "uint16", "uint32": "uint32",
    "float": "float32", "double": "float64", "bit": "uint8",
}


def _is_ome_position_dir(path):
    """True for a 'Position <N>...' folder that isn't a '..._max' (maximum
    projection) folder."""
    path = Path(path)
    return (path.is_dir() and bool(_OME_POSITION_DIR_RE.match(path.name))
            and not path.name.lower().endswith("_max"))


def find_ome_companion_file(folder):
    """The one OME-XML companion file ('*.companion.ome' or '*.ome' -- NOT
    '*.ome.tif') directly inside `folder`, or None if there isn't one.
    Raises ValueError if there are several and none is unambiguously the
    companion (a '*.companion.ome' is preferred over a plain '*.ome')."""
    folder = Path(folder)
    if not folder.is_dir():
        return None
    candidates = [p for p in folder.iterdir()
                  if p.is_file() and p.name.lower().endswith(".ome")]
    if not candidates:
        return None
    if len(candidates) == 1:
        return candidates[0]
    preferred = [p for p in candidates if p.name.lower().endswith(".companion.ome")]
    if len(preferred) == 1:
        return preferred[0]
    raise ValueError(f"'{folder}' contains {len(candidates)} OME companion files "
                     f"({', '.join(sorted(p.name for p in candidates))}) -- expected exactly one.")


def _ome_position_dirs(experiment_dir):
    """Position folders directly inside `experiment_dir`, sorted by their
    numeric position index (so 'Position 10' comes after 'Position 9', not
    after 'Position 1')."""
    experiment_dir = Path(experiment_dir)
    if not experiment_dir.is_dir():
        return []
    dirs = [p for p in experiment_dir.iterdir() if _is_ome_position_dir(p)]
    return sorted(dirs, key=lambda p: (int(_OME_POSITION_DIR_RE.match(p.name).group(1)), p.name))


def _looks_like_ome_companion_dir(path):
    """True if `path` is either an experiment folder (directly containing at
    least one 'Position <N>...' folder with a companion .ome file), or a
    single such Position folder itself."""
    path = Path(path)
    if not path.is_dir():
        return False
    try:
        if _is_ome_position_dir(path) and find_ome_companion_file(path):
            return True
        return any(find_ome_companion_file(p) for p in _ome_position_dirs(path))
    except (OSError, ValueError):
        # ValueError: several .ome files in one Position folder -- still
        # clearly this kind of dataset; convert() reports it properly.
        return True


def find_ome_companion_datasets(folder, max_depth=3):
    """Experiment folders (see _looks_like_ome_companion_dir) at or up to
    `max_depth` levels below `folder` -- used by the GUI's Add Folder /
    watch-folder discovery. A folder that matches is returned as-is and not
    searched further (its Position folders are its tiles, not separate
    datasets)."""
    folder = Path(folder)
    found = []

    def _walk(d, depth):
        if _looks_like_ome_companion_dir(d):
            found.append(d)
            return
        if depth >= max_depth:
            return
        try:
            subs = sorted(p for p in d.iterdir() if p.is_dir())
        except OSError:
            return
        for sub in subs:
            _walk(sub, depth + 1)

    _walk(folder, 0)
    return found


def _parse_ome_companion(companion_path):
    """Parse one OME-XML companion file. Returns a dict with sizes, dtype,
    voxel size (um), channel names, and `runs`: {(t, c): [(file_path_str,
    first_ifd, z_start, n_planes), ...]} -- every (timepoint, channel)'s Z
    planes as contiguous runs of consecutive IFDs in one file (normally a
    single run: one file holding that timepoint/channel's whole Z stack).

    Plane -> (z, c, t) mapping follows the OME spec exactly: planes inside a
    <TiffData> block are consecutive in the image's own DimensionOrder,
    starting at (FirstZ, FirstC, FirstT) -- so this doesn't assume "one
    file per (t, c)", it just happens to produce that for the layout seen
    so far."""
    companion_path = Path(companion_path)
    root = ET.parse(companion_path).getroot()

    def local(tag):
        return tag.rsplit('}', 1)[-1]

    images = [el for el in root.iter() if local(el.tag) == "Image"]
    if len(images) != 1:
        raise ValueError(f"{companion_path.name}: expected exactly one <Image>, found {len(images)}")
    pixels = next((el for el in images[0] if local(el.tag) == "Pixels"), None)
    if pixels is None:
        raise ValueError(f"{companion_path.name}: <Image> has no <Pixels>")
    a = pixels.attrib

    size = {ax: int(a.get(f"Size{ax}", 1)) for ax in "XYZCT"}
    dim_order = a.get("DimensionOrder", "XYZCT").upper()
    if not dim_order.startswith("XY") or sorted(dim_order[2:]) != ["C", "T", "Z"]:
        raise ValueError(f"{companion_path.name}: unsupported DimensionOrder '{dim_order}'")
    plane_order = dim_order[2:]  # e.g. "ZCT": Z varies fastest

    ome_type = a.get("Type", "uint16").lower()
    if ome_type not in _OME_TYPE_TO_DTYPE:
        raise ValueError(f"{companion_path.name}: unsupported pixel Type '{ome_type}'")
    dtype = np.dtype(_OME_TYPE_TO_DTYPE[ome_type])

    voxel = []
    pixel_size_found = True
    ambiguous_unit = False
    for ax in "XYZ":
        raw = a.get(f"PhysicalSize{ax}")
        if raw is None:
            pixel_size_found = False
            voxel.append(1.0)
            continue
        unit = a.get(f"PhysicalSize{ax}Unit", "\u00b5m")
        factor = _OME_UNIT_TO_UM.get(unit, _OME_UNIT_TO_UM.get(unit.lower()))
        if factor is None:
            raise ValueError(f"{companion_path.name}: unknown PhysicalSize{ax}Unit '{unit}'")
        if factor != 1.0:
            ambiguous_unit = True
        voxel.append(float(raw) * factor)

    channel_names = [el.attrib.get("Name") or f"channel{i}"
                     for i, el in enumerate(e for e in pixels if local(e.tag) == "Channel")]
    if len(channel_names) != size["C"]:
        channel_names = [f"channel{i}" for i in range(size["C"])]

    def to_linear(coord):
        idx = 0
        for ax in reversed(plane_order):
            idx = idx * size[ax] + coord[ax]
        return idx

    def from_linear(idx):
        coord = {}
        for ax in plane_order:
            coord[ax] = idx % size[ax]
            idx //= size[ax]
        return coord

    total_planes = size["Z"] * size["C"] * size["T"]
    planes = {}  # (t, c) -> {z: (file_str, ifd)}
    for td in (el for el in pixels if local(el.tag) == "TiffData"):
        ta = td.attrib
        uuid_el = next((el for el in td if local(el.tag) == "UUID"), None)
        file_name = uuid_el.attrib.get("FileName") if uuid_el is not None else None
        if not file_name:
            raise ValueError(f"{companion_path.name}: a <TiffData> block has no "
                             f"<UUID FileName=...> -- can't tell which file it refers to")
        ifd = int(ta.get("IFD", 0))
        # OME spec default: PlaneCount is 1 if IFD is given, otherwise "all
        # planes in the file" -- for a companion file that's in practice one
        # full Z stack.
        plane_count = int(ta.get("PlaneCount", 1 if "IFD" in ta else size["Z"]))
        start = to_linear({"Z": int(ta.get("FirstZ", 0)), "C": int(ta.get("FirstC", 0)),
                           "T": int(ta.get("FirstT", 0))})
        file_str = str(companion_path.parent / file_name)
        for k in range(plane_count):
            if start + k >= total_planes:
                break
            co = from_linear(start + k)
            planes.setdefault((co["T"], co["C"]), {})[co["Z"]] = (file_str, ifd + k)

    runs = {}
    for key, zmap in planes.items():
        key_runs = []
        for z in sorted(zmap):
            file_str, ifd = zmap[z]
            if key_runs:
                f0, ifd0, z0, n0 = key_runs[-1]
                if f0 == file_str and z == z0 + n0 and ifd == ifd0 + n0:
                    key_runs[-1] = (f0, ifd0, z0, n0 + 1)
                    continue
            key_runs.append((file_str, ifd, z, 1))
        runs[key] = key_runs

    return {
        "name": images[0].attrib.get("Name", companion_path.parent.name),
        "size": size, "dtype": dtype, "voxel_size_um": tuple(voxel),
        "pixel_size_found": pixel_size_found, "ambiguous_unit": ambiguous_unit,
        "channel_names": channel_names, "runs": runs,
        "time_increment": a.get("TimeIncrement"), "time_unit": a.get("TimeIncrementUnit"),
    }


def _ome_run_files_complete(runs):
    """True if every file referenced by `runs` exists, can be opened, and
    already holds at least as many IFDs as these runs need -- used to avoid
    picking up a timepoint whose TIFFs are still being written."""
    import tifffile
    needed = {}
    for file_str, ifd, _z, n in runs:
        needed[file_str] = max(needed.get(file_str, 0), ifd + n)
    for file_str, n_ifds in needed.items():
        try:
            with tifffile.TiffFile(file_str) as tf:
                if len(tf.pages) < n_ifds:
                    return False
        except Exception:
            return False
    return True


def inspect_ome_companion(input_path, pixel_size_override=None):
    """Returns (info, runs_by_view) for an experiment folder (all Position
    folders as tiles) or a single Position folder (one tile).

    runs_by_view: {(tile, t, c): [(file_str, first_ifd, z_start, n_planes), ...]}

    info.n_t is the number of timepoints whose files are ALL present for
    EVERY position/channel (so a still-running acquisition is converted up
    to its latest complete timepoint, like the numbered-ND2 series path),
    not the companion file's planned SizeT."""
    input_path = Path(input_path)
    if _is_ome_position_dir(input_path) and find_ome_companion_file(input_path):
        position_dirs = [input_path]
    else:
        position_dirs = _ome_position_dirs(input_path)
    if not position_dirs:
        raise ValueError(f"'{input_path}' contains no 'Position <N>...' folders")

    parsed = []
    for pdir in position_dirs:
        comp = find_ome_companion_file(pdir)
        if comp is None:
            # Deliberately an error rather than silently skipping this
            # position: tile ids are assigned in position order, so dropping
            # one would shift every later tile's id -- and in live-append
            # mode, a position that only gets its companion file later would
            # then silently renumber tiles between passes.
            raise ValueError(f"'{pdir.name}' has no OME companion (.ome) file")
        parsed.append((pdir, comp, _parse_ome_companion(comp)))

    ref_dir, _ref_comp, ref = parsed[0]
    for pdir, _comp, p in parsed[1:]:
        for key, label in (("dtype", "pixel type"), ("channel_names", "channels")):
            if p[key] != ref[key]:
                raise ValueError(f"'{pdir.name}' and '{ref_dir.name}' differ in {label} "
                                 f"({p[key]} vs {ref[key]}) -- they can't be tiles of one dataset")
        for ax in "XYZC":
            if p["size"][ax] != ref["size"][ax]:
                raise ValueError(f"'{pdir.name}' and '{ref_dir.name}' differ in Size{ax} "
                                 f"({p['size'][ax]} vs {ref['size'][ax]}) -- they can't be tiles "
                                 f"of one dataset")
        if not np.allclose(p["voxel_size_um"], ref["voxel_size_um"], rtol=1e-4):
            raise ValueError(f"'{pdir.name}' and '{ref_dir.name}' differ in pixel size "
                             f"({p['voxel_size_um']} vs {ref['voxel_size_um']})")

    size = ref["size"]
    n_c = size["C"]

    # Timepoints available = every (channel) file present for EVERY position.
    listings = {}
    have = None
    for tile, (pdir, _comp, p) in enumerate(parsed):
        try:
            present = set(os.listdir(pdir))
        except OSError:
            present = set()
        listings[tile] = present
        tile_have = set()
        for t in range(p["size"]["T"]):
            ok = True
            for c in range(n_c):
                runs = p["runs"].get((t, c))
                if not runs or any(Path(f).name not in present for f, _i, _z, _n in runs):
                    ok = False
                    break
            if ok:
                tile_have.add(t)
        have = tile_have if have is None else (have & tile_have)
    have = have or set()

    n_t, _gaps = _numbered_nd2_available_timepoints(have)
    # The latest timepoint's files may exist but still be mid-write -- only
    # count it once every one of its files actually holds all its planes.
    while n_t > 0:
        last = n_t - 1
        if all(_ome_run_files_complete(p["runs"][(last, c)])
               for _pdir, _comp, p in parsed for c in range(n_c)):
            break
        print(f"  [note] timepoint {last} is present but not completely written yet "
              f"-- leaving it for a later pass", file=sys.stderr)
        n_t = last
        while n_t > 0 and (n_t - 1) not in have:
            n_t -= 1
    if n_t == 0:
        raise ValueError(f"no complete timepoint found yet in '{input_path}' "
                         f"(companion file lists {size['T']} planned timepoints)")
    if n_t < size["T"]:
        print(f"  [note] {n_t} of {size['T']} planned timepoints complete so far "
              f"(acquisition still running, or stopped early)")

    runs_by_view = {}
    for tile, (_pdir, _comp, p) in enumerate(parsed):
        for (t, c), runs in p["runs"].items():
            if t < n_t:
                runs_by_view[(tile, t, c)] = runs

    voxel = ref["voxel_size_um"]
    pixel_size_found = ref["pixel_size_found"]
    if pixel_size_override is not None:
        voxel = tuple(pixel_size_override)
        pixel_size_found = True

    info = DatasetInfo(n_t, n_c, size["Z"], size["Y"], size["X"], ref["dtype"],
                       n_tiles=len(parsed), channel_names=list(ref["channel_names"]),
                       tile_positions_um=None, voxel_size_um=voxel,
                       n_scenes=len(parsed), n_mosaic=1,
                       pixel_size_found=pixel_size_found,
                       pixel_size_ambiguous_unit=ref["ambiguous_unit"] and pixel_size_override is None)
    # Human-readable per-tile labels ("pos1", "pos2", ...), used for setup
    # names -- positions aren't necessarily numbered contiguously.
    info.tile_names = [f"pos{int(_OME_POSITION_DIR_RE.match(pdir.name).group(1))}"
                       for pdir, _c, _p in parsed]
    return info, runs_by_view


def read_ome_companion_volume(runs, info, z_range=None, y_range=None, x_range=None):
    """Return a (Z, Y, X) array for one (tile, timepoint, channel), given
    its plane runs from inspect_ome_companion. Only the IFDs inside z_range
    are actually read (not the whole stack then cropped), so a Z-cropped
    conversion also reads proportionally less from disk."""
    import tifffile
    if not runs:
        raise ValueError("no planes listed in the companion file for this view")
    z0, z1 = z_range if z_range else (0, info.n_z)
    out = None
    filled = 0
    for file_str, first_ifd, z_start, n in runs:
        lo, hi = max(z0, z_start), min(z1, z_start + n)
        if lo >= hi:
            continue
        with tifffile.TiffFile(file_str) as tf:
            for z in range(lo, hi):
                page = tf.pages[first_ifd + (z - z_start)].asarray()
                if page.ndim != 2:
                    page = np.squeeze(page)
                if y_range:
                    page = page[y_range[0]:y_range[1], :]
                if x_range:
                    page = page[:, x_range[0]:x_range[1]]
                if out is None:
                    out = np.empty((z1 - z0,) + page.shape, dtype=page.dtype)
                out[z - z0] = page
                filled += 1
    if out is None or filled != (z1 - z0):
        raise ValueError(f"companion file only covers {filled} of the {z1 - z0} requested Z planes "
                         f"for this view")
    return out


def _compose_affine_to_sample(stages):
    """Compose the ordered list of {"matrix": 3x3, "translation": [x,y,z]}
    stages from a Luxendo per-timepoint json's "affine_to_sample" into one
    overall (3x3 matrix, 3-vector translation) mapping voxel index -> sample
    micrometers, stage 0 applied first. Verified against Luxendo's own
    bdv.xml output (the composed translation matches its ViewTransform
    affine's translation column exactly)."""
    M = np.eye(3)
    t = np.zeros(3)
    for stage in stages:
        Mi = np.array(stage["matrix"], dtype=float)
        ti = np.array(stage["translation"], dtype=float)
        t = Mi @ t + ti
        M = Mi @ M
    return M, t


def _read_lux_json(path):
    import json
    with open(path) as f:
        d = json.load(f)
    pi = d["processingInformation"]
    vsz = pi["voxel_size_um"]
    isz = pi["image_size_vx"]
    M, t = _compose_affine_to_sample(pi["affine_to_sample"])
    off_diag = M.copy()
    np.fill_diagonal(off_diag, 0.0)
    if np.abs(off_diag).max() > 1e-6 * max(1.0, np.abs(np.diagonal(M)).max()):
        print(f"  [warn] {path.name}: affine_to_sample has non-negligible off-diagonal "
              f"terms (rotation/shear) -- this script only uses the diagonal (axis-aligned "
              f"scale) and translation, so the tile placement may be slightly off. Fine "
              f"registration in BigStitcher will still fix this.", file=sys.stderr)
    return {
        "voxel_size_um": (vsz["width"], vsz["height"], vsz["depth"]),
        "image_size_vx": (isz["width"], isz["height"], isz["depth"]),
        "translation_um": tuple(t),  # (x, y, z), voxel(0,0,0) in sample space
    }


def scan_luxendo_dataset(raw_dir):
    """Scan a Luxendo 'raw' folder and return a list of view dicts, one per
    (stack, channel, objective, camera) combination found:
        {stack, stack_desc, channel, channel_desc, objective, camera,
         dir: Path, files: {tp_index: (json_path, h5_path)}}
    """
    raw_dir = Path(raw_dir)
    views = []
    for d in sorted(raw_dir.iterdir()):
        if not d.is_dir():
            continue
        m = _LUX_STACK_DIR_RE.match(d.name)
        if not m:
            continue
        by_camera = {}
        for jf in sorted(d.glob("Cam_*.json")):
            fm = _LUX_FILE_RE.match(jf.name)
            if not fm:
                continue
            camera = fm.group("camera")
            tp = int(fm.group("tp"))
            # jf.name is e.g. "Cam_long_00000.json" -> h5 sibling is
            # "Cam_long_00000.lux.h5" (same stem, ".lux.h5" instead of ".json")
            h5f = jf.parent / (jf.stem + ".lux.h5")
            if not h5f.exists():
                print(f"  [warn] {jf} has no matching {h5f.name} -- skipping this timepoint",
                      file=sys.stderr)
                continue
            by_camera.setdefault(camera, {})[tp] = (jf, h5f)
        for camera, files in by_camera.items():
            views.append({
                "stack": int(m.group("stack")), "stack_desc": m.group("stack_desc") or "",
                "channel": int(m.group("channel")), "channel_desc": m.group("channel_desc") or "",
                "objective": m.group("objective"), "camera": camera,
                "dir": d, "files": files,
            })
    if not views:
        raise ValueError(f"no 'Cam_<camera>_<NNNNN>.json' + '.lux.h5' pairs found under any "
                          f"'stack_..._channel_..._obj_...' subfolder of {raw_dir}")
    return views


def _peek_lux_data(h5_path):
    """Open a Cam_*.lux.h5 file just far enough to get the 'Data' dataset's
    shape/dtype (no decompression) -- used at inspect time to get the true
    written array size per view, since a tile's Z-depth is allowed to differ
    from other tiles on Luxendo systems (adaptive z-stepping per stack)."""
    with h5py.File(h5_path, "r") as f:
        d = f["Data"]
        if isinstance(d, h5py.Group):
            # Defensive fallback in case a given Luxendo software version nests
            # the volume one level down instead of storing it as a root dataset.
            keys = sorted(d.keys())
            if not keys:
                raise ValueError(f"{h5_path}: 'Data' group is empty")
            d = d[keys[0]]
        return d.shape, d.dtype


def inspect_luxendo(raw_dir, pixel_size_override=None):
    views = scan_luxendo_dataset(raw_dir)

    stacks = sorted(set((v["stack"], v["objective"]) for v in views))
    tile_of = {key: i for i, key in enumerate(stacks)}
    channels = sorted(set((v["channel"], v["camera"]) for v in views))
    channel_of = {key: i for i, key in enumerate(channels)}
    channel_names = [f"ch{c}_{cam}" for c, cam in channels]

    setups = []
    max_tp = -1
    voxel_size_um = pixel_size_override
    ref_translation = None
    for v in views:
        tp_indices = sorted(v["files"].keys())
        if not tp_indices:
            continue
        max_tp = max(max_tp, tp_indices[-1])
        first_tp = tp_indices[0]
        json_path, h5_path = v["files"][first_tp]
        meta = _read_lux_json(json_path)
        shape, dtype = _peek_lux_data(h5_path)  # (Z, Y, X)
        if voxel_size_um is None:
            voxel_size_um = meta["voxel_size_um"]
        if ref_translation is None:
            ref_translation = meta["translation_um"]

        tile_id = tile_of[(v["stack"], v["objective"])]
        channel_id = channel_of[(v["channel"], v["camera"])]
        stack_label = f"{v['stack']}-{v['stack_desc']}" if v['stack_desc'] else str(v['stack'])
        channel_label = f"{v['channel']}-{v['channel_desc']}" if v['channel_desc'] else str(v['channel'])
        name = (f"tile{tile_id}_ch{channel_id}_st{stack_label}_"
                f"ch{channel_label}_obj{v['objective']}_cam{v['camera']}")
        setups.append({
            "id": None, "tile": tile_id, "channel": channel_id, "name": name,
            "size": (shape[2], shape[1], shape[0]),  # (X, Y, Z), from the real dataset
            "translation_um": tuple(a - b for a, b in zip(meta["translation_um"], ref_translation)),
            "dtype": dtype,
            "lux_files": v["files"],  # {tp_index: (json_path, h5_path)}, for reading
            "n_timepoints_found": len(tp_indices),
        })

    pixel_size_found = voxel_size_um is not None
    if voxel_size_um is None:
        voxel_size_um = (1.0, 1.0, 1.0)
    setups.sort(key=lambda s: (s["tile"], s["channel"]))
    for i, s in enumerate(setups):
        s["id"] = i

    n_t = max_tp + 1
    first = setups[0]
    info = DatasetInfo(n_t, len(channels), first["size"][2], first["size"][1], first["size"][0],
                        setups[0]["dtype"], n_tiles=len(stacks), channel_names=channel_names,
                        voxel_size_um=voxel_size_um, pixel_size_found=pixel_size_found)
    return info, setups


def summarize_luxendo_views(setups, n_t):
    """Human-readable, one-line-per-view listing of every BigStitcher view
    (tile x channel) a scanned Luxendo dataset will produce, in setup-id
    order -- meant to be shown before conversion so tiles/channels/cameras
    that didn't get picked up (or stopped early) are obvious up front,
    rather than only surfacing as skipped/missing views partway through a
    full conversion."""
    lines = [f"Expected views ({len(setups)} total, {n_t} timepoints each):"]
    for s in setups:
        found = s.get("n_timepoints_found")
        tp_note = ""
        if found is not None and found != n_t:
            tp_note = f"  [only {found}/{n_t} timepoints found on disk]"
        size_x, size_y, size_z = s.get("size", (None, None, None))
        lines.append(f"  setup{s['id']}: {s['name']}  (tile {s['tile']}, channel {s['channel']}, "
                     f"{size_x}x{size_y}x{size_z} px){tp_note}")
    return "\n".join(lines)


def read_luxendo_volume(setup, t, z_range=None, y_range=None, x_range=None):
    """Return a (Z, Y, X) numpy array for one setup/timepoint. Raises
    FileNotFoundError if this setup has no data for timepoint `t` (e.g. a
    tile whose acquisition was stopped earlier than others) -- convert()'s
    existing per-view try/except turns this into a recorded missing view,
    same as any other read failure."""
    if t not in setup["lux_files"]:
        raise FileNotFoundError(
            f"setup {setup['id']} ({setup['name']}) has no Cam_*_{t:05d}.json/.lux.h5 pair")
    _json_path, h5_path = setup["lux_files"][t]
    with h5py.File(h5_path, "r") as f:
        d = f["Data"]
        if isinstance(d, h5py.Group):
            keys = sorted(d.keys())
            d = d[keys[0]]
        if z_range or y_range or x_range:
            zs = slice(*z_range) if z_range else slice(None)
            ys = slice(*y_range) if y_range else slice(None)
            xs = slice(*x_range) if x_range else slice(None)
            vol = d[zs, ys, xs]
        else:
            vol = d[()]
    if vol.ndim != 3:
        raise ValueError(f"{h5_path}: expected a 3D (Z,Y,X) 'Data' dataset, got shape {vol.shape}")
    return vol


# --------------------------------------------------------------------------
# Parallel (multi-process) view processing.
#
# Each (tile, channel, timepoint) view is read and written completely
# independently, so this is embarrassingly parallel. We use *processes*
# rather than threads because aicspylibczi's CziFile isn't documented as
# thread-safe for concurrent reads from one instance, so each worker
# process opens its own file handle instead of sharing one. Every worker
# writes to a different sub-path of the same zarr store (setup{s}/timepoint{t}),
# so there's no overlap between what different workers touch on disk.
# ---------------------------------------------------------------------------
_worker_czi = None
_worker_tiff_series = None
_worker_tiff_axes = None
_worker_nd2 = None


def _init_worker_czi(input_path_str):
    global _worker_czi
    numcodecs.blosc.set_nthreads(1)  # avoid oversubscribing on top of process-level parallelism
    _worker_czi = open_czi(input_path_str)


def _init_worker_tiff(input_path_str, axes_order):
    global _worker_tiff_series, _worker_tiff_axes
    import tifffile
    numcodecs.blosc.set_nthreads(1)
    _worker_tiff_series = tifffile.TiffFile(input_path_str).series[0]
    _worker_tiff_axes = axes_order


def _init_worker_noop():
    numcodecs.blosc.set_nthreads(1)


def _init_worker_nd2(input_path_str):
    global _worker_nd2
    numcodecs.blosc.set_nthreads(1)
    _worker_nd2 = open_nd2(input_path_str)


def _task_luxendo(job):
    (setup_id, _tile, _channel, t_src, t_out, info, z_range, y_range, x_range,
     zarr_path_str, pyramid_levels, chunk_z, compressor_name, compressor_level,
     downsample_xy_factor, setup_name, setup) = job
    volume = read_luxendo_volume(setup, t_src, z_range=z_range, y_range=y_range, x_range=x_range)
    zarr_root = zarr.open_group(store=zarr.storage.LocalStore(zarr_path_str), mode="a", zarr_format=2)
    write_view_array(zarr_root, setup_id, t_out, volume, info.voxel_size_um,
                      pyramid_levels, chunk_z, compressor_name, compressor_level,
                      downsample_xy_factor=downsample_xy_factor,
                      z_resample_factor=getattr(info, 'z_resample_factor', 1.0))
    return setup_id, t_out, setup_name, volume.shape, t_src


def _task_czi(job):
    (setup_id, tile, channel, t_src, t_out, info, z_range, y_range, x_range,
     zarr_path_str, pyramid_levels, chunk_z, compressor_name, compressor_level,
     downsample_xy_factor, setup_name) = job
    volume = read_czi_volume(_worker_czi, info, tile, t_src, channel,
                              z_range=z_range, y_range=y_range, x_range=x_range)
    zarr_root = zarr.open_group(store=zarr.storage.LocalStore(zarr_path_str), mode="a", zarr_format=2)
    write_view_array(zarr_root, setup_id, t_out, volume, info.voxel_size_um,
                      pyramid_levels, chunk_z, compressor_name, compressor_level,
                      downsample_xy_factor=downsample_xy_factor,
                      z_resample_factor=getattr(info, 'z_resample_factor', 1.0))
    return setup_id, t_out, setup_name, volume.shape, t_src


def _task_nd2(job):
    (setup_id, tile, channel, t_src, t_out, info, z_range, y_range, x_range,
     zarr_path_str, pyramid_levels, chunk_z, compressor_name, compressor_level,
     downsample_xy_factor, setup_name) = job
    volume = read_nd2_volume(_worker_nd2, info, tile, t_src, channel,
                              z_range=z_range, y_range=y_range, x_range=x_range)
    zarr_root = zarr.open_group(store=zarr.storage.LocalStore(zarr_path_str), mode="a", zarr_format=2)
    write_view_array(zarr_root, setup_id, t_out, volume, info.voxel_size_um,
                      pyramid_levels, chunk_z, compressor_name, compressor_level,
                      downsample_xy_factor=downsample_xy_factor,
                      z_resample_factor=getattr(info, 'z_resample_factor', 1.0))
    return setup_id, t_out, setup_name, volume.shape, t_src


def _task_tiff(job):
    (setup_id, tile, channel, t_src, t_out, info, z_range, y_range, x_range,
     zarr_path_str, pyramid_levels, chunk_z, compressor_name, compressor_level,
     downsample_xy_factor, setup_name) = job
    volume = read_tiff_volume(_worker_tiff_series, _worker_tiff_axes, info, t_src, channel,
                               z_range=z_range, y_range=y_range, x_range=x_range)
    zarr_root = zarr.open_group(store=zarr.storage.LocalStore(zarr_path_str), mode="a", zarr_format=2)
    write_view_array(zarr_root, setup_id, t_out, volume, info.voxel_size_um,
                      pyramid_levels, chunk_z, compressor_name, compressor_level,
                      downsample_xy_factor=downsample_xy_factor,
                      z_resample_factor=getattr(info, 'z_resample_factor', 1.0))
    return setup_id, t_out, setup_name, volume.shape, t_src


def _task_numbered_nd2(job):
    """Like _task_nd2, but each timepoint is its own separate .nd2 file
    (part of a numbered-ND2-series folder) rather than all timepoints
    living inside one shared, worker-opened file -- so there's no shared
    per-worker file handle to init; the file for this specific timepoint is
    opened and closed right here, same as _task_luxendo does for its own
    per-view .lux.h5 files."""
    (setup_id, tile, channel, t_src, t_out, info, z_range, y_range, x_range,
     zarr_path_str, pyramid_levels, chunk_z, compressor_name, compressor_level,
     downsample_xy_factor, setup_name, file_path) = job
    nd2file = open_nd2(file_path)
    try:
        volume = read_nd2_volume(nd2file, info, tile, 0, channel,
                                  z_range=z_range, y_range=y_range, x_range=x_range)
    finally:
        nd2file.close()
    zarr_root = zarr.open_group(store=zarr.storage.LocalStore(zarr_path_str), mode="a", zarr_format=2)
    write_view_array(zarr_root, setup_id, t_out, volume, info.voxel_size_um,
                      pyramid_levels, chunk_z, compressor_name, compressor_level,
                      downsample_xy_factor=downsample_xy_factor,
                      z_resample_factor=getattr(info, 'z_resample_factor', 1.0))
    return setup_id, t_out, setup_name, volume.shape, t_src



def _task_ome_companion(job):
    """Like _task_luxendo: every (tile, timepoint, channel) lives in its own
    plain TIFF file(s), so nothing is opened per worker -- the view's plane
    runs (file + IFDs, from its OME companion file) ride along in the job."""
    (setup_id, _tile, _channel, t_src, t_out, info, z_range, y_range, x_range,
     zarr_path_str, pyramid_levels, chunk_z, compressor_name, compressor_level,
     downsample_xy_factor, setup_name, runs) = job
    volume = read_ome_companion_volume(runs, info, z_range=z_range, y_range=y_range, x_range=x_range)
    zarr_root = zarr.open_group(store=zarr.storage.LocalStore(zarr_path_str), mode="a", zarr_format=2)
    write_view_array(zarr_root, setup_id, t_out, volume, info.voxel_size_um,
                      pyramid_levels, chunk_z, compressor_name, compressor_level,
                      downsample_xy_factor=downsample_xy_factor,
                      z_resample_factor=getattr(info, 'z_resample_factor', 1.0))
    return setup_id, t_out, setup_name, volume.shape, t_src

# --------------------------------------------------------------------------
# OME-Zarr (NGFF v0.4) writing
# --------------------------------------------------------------------------
def downsample_xy(vol, factor=2):
    """Cheap mean-downsample in Y/X only (Z left alone), cropping to a
    multiple of `factor` first. Integer factors only -- used internally for
    generating pyramid levels (always factor=2 there)."""
    z, y, x = vol.shape
    y2, x2 = (y // factor) * factor, (x // factor) * factor
    cropped = vol[:, :y2, :x2].astype(np.float32)
    reshaped = cropped.reshape(z, y2 // factor, factor, x2 // factor, factor)
    return reshaped.mean(axis=(2, 4)).astype(vol.dtype)


def downsample_xy_arbitrary(vol, factor):
    """Downsample Y/X by any factor >= 1 (not just powers of 2, or even
    whole numbers -- e.g. 6.25), leaving Z alone. This is the user-facing
    "downsample during conversion" option (distinct from downsample_xy
    above, which only ever builds pyramid levels at a fixed factor of 2).

    Whole-number factors reuse the same fast, exact block-mean approach as
    the pyramid levels. Fractional factors fall back to scipy.ndimage.zoom
    (area-ish antialiasing via a Gaussian pre-filter, then linear
    resampling) -- scipy is only imported here, lazily, so it's not a hard
    dependency unless you actually use a fractional factor."""
    if factor == 1:
        return vol
    if float(factor).is_integer():
        return downsample_xy(vol, factor=int(factor))

    try:
        from scipy import ndimage
    except ImportError:
        raise ImportError(
            "A non-whole-number XY downsample factor (e.g. 6.25) needs the 'scipy' package, "
            "which isn't installed. Either `pip install scipy`, or use a whole-number factor "
            "(2, 4, 6, 8, ...) which doesn't need it.")

    # Light Gaussian blur first to reduce aliasing, roughly matched to the
    # downsample factor, then resample with linear interpolation.
    sigma = max(0.0, (factor - 1.0) / 2.0)
    if sigma > 0:
        vol = ndimage.gaussian_filter(vol.astype(np.float32), sigma=(0, sigma, sigma))
    else:
        vol = vol.astype(np.float32)
    zoom = (1.0, 1.0 / factor, 1.0 / factor)
    out = ndimage.zoom(vol, zoom=zoom, order=1)
    return out.astype(vol.dtype if not np.issubdtype(vol.dtype, np.floating) else out.dtype)


def resample_z(vol, factor):
    """Resample Z by `factor` (output Z size = input Z size * factor),
    leaving Y/X alone -- the Z-axis counterpart to downsample_xy_arbitrary,
    used for the "isotropic output" option (see convert()).

    factor > 1: MORE z-slices are produced via linear interpolation
    (upsampling) -- used when Z's native spacing is coarser than the final
    X/Y pixel size, so matching requires synthesizing intermediate slices.
    This does not add real information; it's the standard trade-off for
    treating the volume as isotropic (e.g. for isotropic segmentation or
    3D rendering) without discarding the finer X/Y resolution.

    factor < 1: FEWER z-slices (downsampling), with a light Gaussian
    pre-filter along Z to reduce aliasing, mirroring downsample_xy_arbitrary's
    approach for non-whole-number XY factors -- used when Z's native
    spacing is already finer than the final X/Y pixel size.

    factor == 1 is a no-op (returns vol unchanged)."""
    if factor == 1.0:
        return vol
    try:
        from scipy import ndimage
    except ImportError:
        raise ImportError(
            "Isotropic output needs the 'scipy' package (for resampling along Z), which isn't "
            "installed. `pip install scipy`.")
    vol_f = vol.astype(np.float32)
    if factor < 1.0:
        sigma = max(0.0, (1.0 / factor - 1.0) / 2.0)
        if sigma > 0:
            vol_f = ndimage.gaussian_filter(vol_f, sigma=(sigma, 0, 0))
    out = ndimage.zoom(vol_f, zoom=(factor, 1.0, 1.0), order=1)
    return out.astype(vol.dtype if not np.issubdtype(vol.dtype, np.floating) else out.dtype)


def write_view_array(zarr_root, setup, timepoint, volume, voxel_size_um,
                      n_pyramid_levels, chunk_z, compressor_name, compressor_level,
                      downsample_xy_factor=1.0, z_resample_factor=1.0):
    """Write one (Z,Y,X) volume as its own 5D (1,1,Z,Y,X) OME-NGFF multiscale
    image at <zarr_root>/setup{setup}/timepoint{timepoint}/{0,1,2,...}.

    If downsample_xy_factor != 1.0, the volume is downsampled in Y/X *before*
    anything else happens -- so it becomes the new "full resolution" level 0,
    and the pyramid is built on top of that (still each level halving
    further). If z_resample_factor != 1.0 (the "isotropic output" option),
    Z is resampled similarly, independently of the X/Y downsampling above.
    voxel_size_um is expected to already reflect both of these (see
    convert(), which adjusts info.voxel_size_um once, up front, precisely so
    this and the BDV XML never disagree) -- this function only resamples the
    pixel data itself, it doesn't further touch the calibration.
    """
    group = zarr_root.require_group(f"setup{setup}/timepoint{timepoint}")
    compressor = numcodecs.Blosc(cname=compressor_name, clevel=compressor_level,
                                  shuffle=numcodecs.Blosc.SHUFFLE)

    vx, vy, vz = voxel_size_um
    if downsample_xy_factor and downsample_xy_factor != 1.0:
        volume = downsample_xy_arbitrary(volume, downsample_xy_factor)
    if z_resample_factor and z_resample_factor != 1.0:
        volume = resample_z(volume, z_resample_factor)

    datasets_meta = []
    level_vol = volume
    for level in range(max(1, n_pyramid_levels)):
        z, y, x = level_vol.shape
        chunks = (1, 1, min(chunk_z, z), min(1024, y), min(1024, x))
        arr = group.create_array(
            name=str(level),
            shape=(1, 1, z, y, x),
            chunks=chunks,
            dtype=level_vol.dtype,
            chunk_key_encoding={'name': 'v2', 'separator': '/'},
            compressors=compressor,
            overwrite=True,
        )
        arr[0, 0] = level_vol
        scale = [1.0, 1.0, vz, vy * (2 ** level), vx * (2 ** level)]
        datasets_meta.append({"path": str(level), "coordinateTransformations": [{"type": "scale", "scale": scale}]})
        if level + 1 < n_pyramid_levels:
            if y < 4 or x < 4:
                break
            level_vol = downsample_xy(level_vol, factor=2)

    group.attrs['multiscales'] = [{
        "version": "0.4",
        "name": f"setup{setup}_timepoint{timepoint}",
        "axes": [
            {"name": "t", "type": "time"},
            {"name": "c", "type": "channel"},
            {"name": "z", "type": "space", "unit": "micrometer"},
            {"name": "y", "type": "space", "unit": "micrometer"},
            {"name": "x", "type": "space", "unit": "micrometer"},
        ],
        "datasets": datasets_meta,
    }]


# --------------------------------------------------------------------------
# Longest-track crop extraction (post-tracking)
# --------------------------------------------------------------------------
def _read_track_rows(csv_path):
    """Parses the CSV mastodon_tracker.py writes (see
    append_csv_rows there) into {track_id: [(frame, x_um, y_um, z_um), ...]},
    each track's rows sorted by frame. Raises ValueError with a clear
    message if the CSV doesn't have the TrackID/X/Y/Z columns -- which
    means it was exported before those were added, or "Export CSV" wasn't
    on for a pass that ran with an older version of the tracking script."""
    import csv as _csv
    tracks = {}
    with open(csv_path, "r", newline="") as f:
        reader = _csv.DictReader(f)
        missing = [c for c in ("TrackID", "X", "Y", "Z", "Frame") if c not in (reader.fieldnames or [])]
        if missing:
            raise ValueError(
                f"'{csv_path}' is missing column(s) {missing} -- re-run a tracking pass with the "
                f"current mastodon_tracker.py (delete the CSV first) so they get written.")
        for row in reader:
            try:
                track_id = int(row["TrackID"])
                frame = int(row["Frame"])
                x, y, z = float(row["X"]), float(row["Y"]), float(row["Z"])
            except (ValueError, KeyError):
                continue
            if track_id < 0:
                continue  # TrackID couldn't be read for this spot -- see append_csv_rows
            tracks.setdefault(track_id, []).append((frame, x, y, z))
    for rows in tracks.values():
        rows.sort(key=lambda r: r[0])
    return tracks


def _read_setup_voxel_size_um(zarr_root, setup_id, frame):
    """Reads (vx, vy, vz) in micrometers straight from the multiscales
    metadata write_view_array already writes on every timepoint group --
    simpler and more reliable here than re-deriving it from the BDV XML's
    transform stack. Used only for TIFF/OME-Zarr *output calibration*
    (resolution tags, pyramid scale) -- NOT for placing the crop box, see
    _build_view_transform_index below for why those are two different
    numbers here."""
    group = zarr_root[f"setup{setup_id}/timepoint{frame}"]
    scale = group.attrs["multiscales"][0]["datasets"][0]["coordinateTransformations"][0]["scale"]
    # scale is [t, c, z, y, x]
    return scale[4], scale[3], scale[2]


def _parse_affine_3x4(text):
    """Parses a BDV <affine>...</affine> element's text (12 space-separated
    numbers, row-major 3x4: a 3D affine's rotation/scale + translation) into
    a 4x4 homogeneous matrix operating on an (x, y, z, 1) column vector --
    BDV/BigStitcher's own axis order, matching the row order build_bdv_xml
    writes (row0 -> x, row1 -> y, row2 -> z)."""
    vals = [float(v) for v in text.split()]
    if len(vals) != 12:
        raise ValueError(f"expected 12 numbers in a BDV <affine> element, got {len(vals)}")
    M = np.eye(4)
    M[0, :] = vals[0:4]
    M[1, :] = vals[4:8]
    M[2, :] = vals[8:12]
    return M


def _build_view_transform_index(xml_path):
    """Parses xml_path (a BDV/BigStitcher dataset.xml -- the same one this
    converter wrote, and the one Mastodon was pointed at for tracking) ONCE,
    and returns {(setup_id, timepoint): 4x4 matrix} mapping a raw pixel
    index (x, y, z, 1) in that setup's own local array to the exact "world"
    coordinate BDV -- and therefore Mastodon, which places/reads spots
    through BDV's own registered-source view, not the raw array -- reports
    positions in.

    THIS IS THE FIX for the longest-track crop's "empty/all-black output"
    bug: build_bdv_xml deliberately does NOT calibrate in real micrometers
    (see the long comment above it -- X is normalized to 1.0, Y/Z to
    vy/vx and vz/vx, to match real BigStitcher-produced XMLs and fix
    tiled-fusion/display bugs). So a spot's X/Y/Z as Mastodon reports them
    are in that same normalized unit -- not real micrometers -- and, for
    any setup with a nonzero tile/translation offset (multi-position/tiled
    acquisitions), also already include that offset. The crop code used to
    convert a spot's position back to a local pixel index by simply
    dividing by the REAL voxel size (x_um / vx, etc.) -- silently wrong on
    both counts for exactly the kind of tiled, non-1.0-pixel-size dataset
    this facility actually runs, which is why the computed crop center
    could land far outside the source array (sometimes hundreds of pixels
    off), producing a box that reads only the zero-padding around a volume
    it never actually samples -- i.e. an all-black stack, every frame,
    every channel, consistently.

    Composing each <ViewRegistration>'s <ViewTransform>/<affine> entries
    left-to-right in XML document order (M = T1 @ T2 @ ... @ Tn) gives the
    correct combined pixel-to-world matrix: BDV's convention is that the
    FIRST-listed transform is the outermost (applied last, closest to
    world) and the LAST-listed is applied first (closest to the raw
    pixel) -- see the "Listed last -> applied first" comment on the flip
    transform in build_bdv_xml, which this mirrors exactly. Inverting that
    matrix and applying it to a spot's (x, y, z, 1) then recovers the
    correct local pixel index to center the crop box on, in any dataset
    (single-position or tiled, calibrated or not) -- no more hand-derived,
    dataset-shape-specific formula needed.

    A dict is built for every (setup, timepoint) pair up front (one XML
    parse) rather than looked up per spot, since a long time-lapse can have
    many thousands of ViewRegistration entries and this is called once per
    track frame per channel."""
    tree = ET.parse(str(xml_path))
    root = tree.getroot()
    index = {}
    for vr in root.iter("ViewRegistration"):
        try:
            setup_id = int(vr.get("setup"))
            timepoint = int(vr.get("timepoint"))
        except (TypeError, ValueError):
            continue
        M = np.eye(4)
        for vt in vr.findall("ViewTransform"):
            aff = vt.find("affine")
            if aff is None or not aff.text:
                continue
            try:
                M = M @ _parse_affine_3x4(aff.text)
            except ValueError:
                continue
        index[(setup_id, timepoint)] = M
    return index


def _world_to_pixel_zyx(transform_index, setup_id, frame, x_w, y_w, z_w):
    """Inverts the (setup_id, frame) entry of transform_index (see
    _build_view_transform_index) to convert a spot's world position, as
    Mastodon reports it, back to a (z, y, x) pixel index in that setup's
    own local array. Returns None if this (setup, frame) has no
    ViewRegistration in the XML at all (shouldn't normally happen for a
    timepoint the track actually has a spot at, but the XML could in
    principle be missing an entry -- treated the same as "no data here",
    same as a KeyError on the zarr array itself)."""
    M = transform_index.get((setup_id, frame))
    if M is None:
        return None
    p = np.linalg.inv(M) @ np.array([x_w, y_w, z_w, 1.0])
    return p[2], p[1], p[0]


def _clamped_lo(center, box_size, vol_size, clamp):
    """The crop's starting index along one axis: box_size worth of pixels
    starting at this index, centered on `center` by default. If clamp is
    True and the box actually fits within the volume in this axis
    (box_size <= vol_size), the start is shifted just enough to keep the
    whole box inside [0, vol_size) instead of centering exactly -- trading
    perfect centering for guaranteed real data (no zero-padding) along
    that axis. If the box doesn't fit (box_size > vol_size) clamping can't
    help either way, so centering is used regardless."""
    lo = int(round(center)) - box_size // 2
    if clamp and box_size <= vol_size:
        lo = max(0, min(lo, vol_size - box_size))
    return lo


def _crop_with_padding(volume, center_zyx, box_size_z, box_size_xy, clamp_z=False, clamp_xy=False):
    """Extracts a (box_size_z, box_size_xy, box_size_xy) crop of `volume`
    (Z,Y,X) centered on center_zyx (pixel indices, not necessarily integers
    -- gets rounded), zero-padding any part that falls outside the volume
    so the output is always exactly that size in every dimension no matter
    how close the center is to an edge (or even outside it entirely, for a
    spot that only barely exists within this setup's frame) -- UNLESS
    clamp_z/clamp_xy is set for that axis, in which case the box is
    shifted to stay fully inside the volume instead (see _clamped_lo),
    avoiding padding at the cost of no longer being exactly centered for a
    spot near an edge.

    Z gets its own size, separate from X/Y, on purpose: a single cubic box
    size makes little sense for typical anisotropic microscopy data, where
    the native Z-extent (often a few dozen slices) is nowhere near a
    generous X/Y footprint -- using one size for all three would either
    make Z pad out to mostly zeros (if sized for X/Y) or crop X/Y far
    tighter than intended (if sized for Z)."""
    box_sizes = (box_size_z, box_size_xy, box_size_xy)
    out = np.zeros(box_sizes, dtype=volume.dtype)
    vz, vy, vx = volume.shape
    vol_sizes = (vz, vy, vx)
    clamps = (clamp_z, clamp_xy, clamp_xy)
    lo = [_clamped_lo(c, box_sizes[d], vol_sizes[d], clamps[d]) for d, c in enumerate(center_zyx)]
    hi = [lo[d] + box_sizes[d] for d in range(3)]
    # Overlap between the requested [lo, hi) box and the actual volume [0, size)
    src_lo = [max(0, lo[d]) for d in range(3)]
    src_hi = [min(vol_sizes[d], hi[d]) for d in range(3)]
    if any(src_lo[d] >= src_hi[d] for d in range(3)):
        return out  # center is entirely outside the volume -- an all-zero crop
    dst_lo = [src_lo[d] - lo[d] for d in range(3)]
    dst_hi = [dst_lo[d] + (src_hi[d] - src_lo[d]) for d in range(3)]
    out[dst_lo[0]:dst_hi[0], dst_lo[1]:dst_hi[1], dst_lo[2]:dst_hi[2]] = \
        volume[src_lo[0]:src_hi[0], src_lo[1]:src_hi[1], src_lo[2]:src_hi[2]]
    return out


def _read_one_crop(zarr_path_str, setup_id, box_size_z, box_size_xy, clamp_z, clamp_xy, row,
                    transform_index):
    """Reads and crops a single (frame, x_world, y_world, z_world) row --
    the unit of work parallelized across workers in extract_track_crop.
    Opens its own zarr group rather than sharing one across threads (cheap
    -- it's just metadata) to avoid any doubt about concurrent access to a
    shared Group object. x_world/y_world/z_world are the raw position
    columns from the tracking CSV, i.e. exactly what Mastodon reported --
    NOT necessarily real micrometers and NOT necessarily local-array pixel
    coordinates either (see _build_view_transform_index for why, and how
    transform_index converts them back to a real local pixel index).
    Returns None if setup_id has no data at that frame (the track has a
    spot there, but this channel doesn't, or the XML has no
    ViewRegistration for this (setup, frame) at all), else
    (frame, crop_array, (vx, vy, vz))."""
    frame, x_w, y_w, z_w = row
    zarr_root = zarr.open_group(store=zarr.storage.LocalStore(zarr_path_str), mode="r", zarr_format=2)
    try:
        vx, vy, vz = _read_setup_voxel_size_um(zarr_root, setup_id, frame)
        arr = zarr_root[f"setup{setup_id}/timepoint{frame}/0"]
    except KeyError:
        return None
    center_zyx = _world_to_pixel_zyx(transform_index, setup_id, frame, x_w, y_w, z_w)
    if center_zyx is None:
        return None
    volume = np.asarray(arr[0, 0])  # (Z, Y, X)
    crop = _crop_with_padding(volume, center_zyx, box_size_z, box_size_xy, clamp_z, clamp_xy)
    return frame, crop, (vx, vy, vz)


def _pick_track_ids(tracks, track_id=None, tie_break="first", max_tracks=None):
    """Resolves which track_id(s) to crop out of `tracks` (see
    _read_track_rows).

    If track_id is given explicitly, that one track is used (validated to
    exist) -- tie_break and max_tracks are irrelevant in that case.

    Otherwise the longest track(s) -- the one(s) spanning the most
    timepoints -- are picked, and tie_break decides what happens when more
    than one track ties for longest:
      "first" (default) -- exactly one track: the LOWEST TrackID among the
        tied-longest ones. Deterministic and reproducible run to run.
        Python's own max() would instead silently return whichever tied
        track happens to come first in dict-iteration/insertion order --
        fine when there's no tie, but effectively arbitrary (from the
        CSV's point of view) whenever there is one, which is exactly what
        made a multi-track dataset look "confused" about which track it
        picked.
      "all" -- every tied-longest track, lowest TrackID first. Use this to
        get a crop for each one instead of guessing which is "the" track.

    max_tracks: only relevant with tie_break="all" -- caps how many of the
    tied-longest tracks are actually returned (still lowest TrackID
    first), for datasets where a large number of tracks happen to tie and
    cropping every single one isn't wanted. None or 0 means no cap (every
    tied track). Ignored for tie_break="first" (already returns at most
    one) and for an explicit track_id.

    Returns a list of track_ids (length 1 for "first"/an explicit
    track_id, length >= 1, capped at max_tracks if given, for "all").
    Raises ValueError if tracks is empty or an explicit track_id isn't in
    it."""
    if not tracks:
        raise ValueError("no tracks to pick from")
    if track_id is not None:
        if track_id not in tracks:
            raise ValueError(f"Track {track_id} not found.")
        return [track_id]
    max_len = max(len(rows) for rows in tracks.values())
    tied = sorted(tid for tid, rows in tracks.items() if len(rows) == max_len)
    if tie_break == "all":
        if max_tracks:
            return tied[:max_tracks]
        return tied
    return tied[:1]


def _resolve_crop_box_size_z(zarr_root, setup_id, rows, box_size_z):
    """Resolves box_size_z ("auto"/None -> that setup's native Z depth, or
    an explicit int) for one specific channel/setup -- done per-setup/per-
    call rather than once for the whole crop, since native Z depth can
    differ between channels or tiles (e.g. Luxendo's adaptive z-stepping
    per stack). Returns (box_size_z, clamp_z) -- clamp_z is always True for
    "auto" (a box the size of the whole Z range can only ever sensibly sit
    at the one position that includes all of it)."""
    auto_z = box_size_z is None or (isinstance(box_size_z, str) and box_size_z.strip().lower() == "auto")
    if not auto_z:
        return int(box_size_z), False
    for frame, _x, _y, _z in rows:
        try:
            arr = zarr_root[f"setup{setup_id}/timepoint{frame}/0"]
        except KeyError:
            continue
        return arr.shape[2], True  # (1,1,Z,Y,X)
    raise ValueError(f"no timepoints with data in setup{setup_id} -- can't resolve \"auto\" Z size.")


def _collect_and_sort_crops(results, setup_id, zarr_path_str, track_id=None):
    """Shared tail end of reading one (track, channel) group's crops,
    whether the individual reads came from a shared pool (see
    extract_longest_track_crops) or a group-local one (see
    extract_track_crop): drops the None entries (timepoints this setup had
    no data for) and sorts by frame. Always returns the FULL (Z, Y, X)
    volume per timepoint -- max-intensity projection, when wanted, is
    applied afterward as a separate derived output (see
    _mip_variant_of_crops) rather than here, so requesting it never
    prevents the full volume itself from being written too. Returns
    (crops, (vx, vy, vz)). Raises ValueError if nothing could be read at
    all."""
    crops = []  # list of (frame, crop_array)
    vx = vy = vz = None
    for r in results:
        if r is None:
            continue  # this track has a spot at a timepoint setup_id doesn't have data for
        frame, crop, voxel = r
        vx, vy, vz = voxel
        crops.append((frame, crop))
    if not crops:
        which = f"Track {track_id}" if track_id is not None else "This track"
        raise ValueError(f"{which} has no timepoints with data in setup{setup_id} of "
                          f"'{zarr_path_str}'.")
    crops.sort(key=lambda c: c[0])
    return crops, (vx, vy, vz)


def _mip_variant_of_crops(crops):
    """Derives a max-intensity-projected variant of an already-read,
    frame-sorted crops list: (Z, Y, X) -> (1, Y, X) per timepoint, Z
    collapsed. Cheap -- this runs on data already fully in memory, no I/O
    -- so it's applied AFTER the full volume is read/written rather than
    changing what gets read, meaning MIP is always an ADDITIONAL output
    next to the full volume, never a replacement for it."""
    return [(frame, crop.max(axis=0, keepdims=True)) for frame, crop in crops]


def _mip_of_mip_variant(mip_crops):
    """Derives a "MIP of the MIP" from an already Z-collapsed crops list
    (each entry (frame, crop) with crop shape (1, Y, X), i.e. the output
    of _mip_variant_of_crops) -- collapses the remaining TIME axis too,
    via the same elementwise max, down to a SINGLE frame representing the
    highest intensity ever observed at each pixel across the whole
    tracked sequence (e.g. the full path/footprint a moving object swept
    through over time, not just its shape at one instant). Cheap -- runs
    on data already fully in memory, no I/O.

    Returns a single-entry list [(0, crop)] -- there's no longer a real
    timepoint this corresponds to (it's a summary across all of them), so
    the frame number is just a placeholder; only the crop array is ever
    actually written out (the frame value in a length-1 crops list has no
    effect on the output file itself, see _write_crop_output)."""
    stacked = np.stack([crop for _frame, crop in mip_crops], axis=0)  # (T, 1, Y, X)
    return [(0, stacked.max(axis=0))]  # (1, Y, X)


def _mip_suffixed_path(path):
    """Inserts "_MIP" right before path's final extension, e.g.
    "foo_longest_track_crop.tif" -> "foo_longest_track_crop_MIP.tif" --
    handling a ".ome.zarr" double suffix correctly (-> "..._MIP.ome.zarr",
    not swallowing the ".ome" part). Used to name extract_track_crop's
    extra MIP output next to its main (full-volume) output_path."""
    path = Path(path)
    if path.suffix == ".zarr" and path.stem.endswith(".ome"):
        return path.with_name(f"{path.stem[:-len('.ome')]}_MIP.ome.zarr")
    return path.with_name(f"{path.stem}_MIP{path.suffix}")


def _read_group_crops(zarr_path_str, transform_index, setup_id, rows, box_size_xy,
                       box_size_z_resolved, clamp_z, clamp, track_id, workers):
    """Reads+crops every (frame, x, y, z) row in `rows` out of setup
    `setup_id`, for ONE (track, channel) group in isolation -- spins up
    its own short-lived thread pool sized `workers` (I/O- and
    decompression-bound -- reading each source frame dominates the cost,
    not the crop itself, so threads are enough here; no need for separate
    processes like the main conversion uses). Used by extract_track_crop,
    the single-group entry point; extract_longest_track_crops (multiple
    channels and/or tied tracks at once) does its own submission across a
    single POOL SHARED by every group instead of calling this, so that
    group's reads can overlap with other groups' rather than one group's
    pool finishing before the next group's is even created -- see there.

    Returns (crops, (vx, vy, vz)) via _collect_and_sort_crops -- always
    the full (Z, Y, X) volume per timepoint; see _mip_variant_of_crops for
    deriving a max-intensity-projected version afterward. Raises
    ValueError if nothing could be read for this setup at any of the
    given timepoints."""
    workers = max(1, int(workers or 1))
    if workers > 1 and len(rows) > 1:
        with ThreadPoolExecutor(max_workers=workers) as ex:
            futures = [ex.submit(_read_one_crop, zarr_path_str, setup_id, box_size_z_resolved,
                                  box_size_xy, clamp_z, clamp, row, transform_index)
                       for row in rows]
            results = [f.result() for f in futures]
    else:
        results = [_read_one_crop(zarr_path_str, setup_id, box_size_z_resolved, box_size_xy,
                                   clamp_z, clamp, row, transform_index)
                   for row in rows]
    return _collect_and_sort_crops(results, setup_id, zarr_path_str, track_id)


def _write_crop_output(output_format, output_path, per_channel_crops, per_channel_setup_ids,
                        per_channel_voxel, box_size_xy, box_size_z, track_id, channel_labels=None):
    """Writes one crop output file for one track, containing one or more
    channels -- one output for a single channel is just the n_channels=1
    case of the same code path used for a combined multi-channel output.

    per_channel_crops: list (one per channel, in output order) of frame-
      sorted [(frame, crop_zyx), ...] -- every channel here MUST already
      share the exact same set of frames (same T length); callers are
      responsible for that (see extract_longest_track_crops).
    per_channel_setup_ids: the source setup_id each channel came from
      (used for naming/labeling only).
    per_channel_voxel: (vx, vy, vz) per channel -- TIFF resolution tags use
      only the first channel's; OME-Zarr writes each channel's own.
    box_size_z: what to declare as the Z dimension (already resolved --
      pass 1 for an MIP crop).

    Writes either a single standalone OME-Zarr (output_format="ome-zarr",
    reusing the same NGFF v0.4 structure/writer as the main conversion,
    ONE BDV "setup" per channel, one pyramid level, one companion .xml) or
    a single multi-timepoint TIFF hyperstack (output_format="tiff", axes
    TZCYX, ImageJ-compatible, C = number of channels). Returns
    output_path."""
    n_channels = len(per_channel_crops)
    n_t = len(per_channel_crops[0])
    vx, vy, vz = per_channel_voxel[0]
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    if output_format == "tiff":
        import tifffile
        # resolution= is pixels-per-unit (the inverse of pixel size), and
        # 'spacing' in the ImageJ metadata dict is the Z-step -- both in
        # the unit named alongside them. Without these the TIFF was
        # unitless (1 pixel = 1 pixel = 1 Z-step, no matter what the real
        # voxel size was) -- this is what dropped the calibration entirely.
        # zlib keeps the file a fraction of the uncompressed size (this is
        # typically mostly-dark/zero-padded background per crop) while
        # staying readable by ImageJ/Fiji like any other compressed TIFF.
        per_channel_stacks = [np.stack([c[1] for c in chan], axis=0)  # (T, Z, Y, X)
                               for chan in per_channel_crops]
        # The C axis must go at position 2 (giving T,Z,C,Y,X) to match
        # axes='TZCYX' below -- inserting it at position 1 (T,C,Z,Y,X)
        # would silently swap Z and C from ImageJ's point of view, showing
        # up as "box_size channels" and no Z-stack at all instead of the
        # other way around. This holds whether n_channels is 1 (old
        # single-channel behavior, unchanged) or more (new "Combine
        # channels" output).
        stack = np.stack(per_channel_stacks, axis=2)  # (T, Z, C, Y, X)
        tifffile.imwrite(
            str(output_path), stack,
            imagej=True, compression='zlib',
            resolution=(1.0 / vx, 1.0 / vy),
            metadata={'axes': 'TZCYX', 'unit': 'um', 'spacing': vz, 'channels': n_channels})
    elif output_format == "ome-zarr":
        out_root = zarr.open_group(store=zarr.storage.LocalStore(str(output_path)), mode="w",
                                    zarr_format=2)
        crop_setups = []
        for ci, chan_crops in enumerate(per_channel_crops):
            for out_t, (frame, crop) in enumerate(chan_crops):
                write_view_array(out_root, setup=ci, timepoint=out_t, volume=crop,
                                  voxel_size_um=per_channel_voxel[ci], n_pyramid_levels=1,
                                  chunk_z=box_size_z, compressor_name="zstd", compressor_level=3)
            src_setup = per_channel_setup_ids[ci]
            label = (channel_labels[ci] if channel_labels
                      else f"track{track_id}_setup{src_setup}_crop")
            crop_setups.append({"id": ci, "tile": 0, "channel": ci, "name": label,
                                "size": (box_size_xy, box_size_xy, box_size_z)})
        # A BDV/BigStitcher-compatible XML alongside it -- same machinery
        # the main conversion uses, just fed a minimal stand-in for `info`
        # (a plain namespace, not a real InspectInfo -- build_bdv_xml only
        # ever reads attributes off it, so that's all that's needed).
        # Without this, the crop is only readable as a raw OME-Zarr; with
        # it, it opens directly in Fiji/BigStitcher/BigDataViewer exactly
        # like the main conversion's own output does -- as one dataset with
        # all its channels, same as the main conversion, when combined.
        crop_info = types.SimpleNamespace(
            n_t=n_t,
            voxel_size_um=(vx, vy, vz),
            size_x=box_size_xy, size_y=box_size_xy, n_z=box_size_z,
            channel_names={s["id"]: s["name"] for s in crop_setups},
            tile_positions_um=None,
        )
        crop_xml_root = build_bdv_xml(crop_info, output_path.name, crop_setups)
        write_xml(crop_xml_root, output_path.with_suffix("").with_suffix(".xml"))
    else:
        raise ValueError(f"output_format must be 'ome-zarr' or 'tiff', got {output_format!r}")

    return output_path


def _write_crop_output_maybe_split(output_format, output_dir, base_name, per_channel_crops,
                                    per_channel_setup_ids, per_channel_voxel, box_size_xy,
                                    box_size_z, track_id, split_timepoints, channel_labels=None):
    """Writes one crop group's output either as a single multi-timepoint
    file (split_timepoints=False -- the original behavior:
    output_dir/<base_name>.<ext>, via _write_crop_output directly) or, if
    split_timepoints=True, as one file PER TIMEPOINT instead -- for
    workflows/tools that expect one volume per file rather than a T-stack
    (e.g. some segmentation pipelines, or just wanting to browse individual
    timepoints in a file manager). Split files land in
    output_dir/track<track_id>/<base_name>_t<frame>.<ext>, one subfolder
    per track, frame numbers zero-padded to 4 digits and taken from the
    ORIGINAL dataset's timepoint index (not a 0..N-1 recount), so a track
    that starts at timepoint 12 produces files named ..._t0012.<ext>
    onward -- directly traceable back to the source timelapse even if the
    track has gaps.

    Every channel in per_channel_crops still shares the exact same frame
    set either way (same requirement as _write_crop_output) -- splitting
    just changes how many files that data lands in, not what's in them:
    with combine_channels, each per-timepoint file is still multi-channel,
    same as the single combined file would have been.

    Returns (path, n_files) -- path is the single file's path when not
    split, or the track's subfolder when split; n_files is 1 or the
    number of timepoints written."""
    ext = "ome.zarr" if output_format == "ome-zarr" else "tif"
    if not split_timepoints:
        out_path = output_dir / f"{base_name}.{ext}"
        written = _write_crop_output(output_format, out_path, per_channel_crops,
                                      per_channel_setup_ids, per_channel_voxel, box_size_xy,
                                      box_size_z, track_id, channel_labels=channel_labels)
        return written, 1

    subdir = output_dir / f"track{track_id}"
    subdir.mkdir(parents=True, exist_ok=True)
    n_t = len(per_channel_crops[0])
    for i in range(n_t):
        frame = per_channel_crops[0][i][0]
        one_timepoint_per_channel = [[chan[i]] for chan in per_channel_crops]
        out_path = subdir / f"{base_name}_t{frame:04d}.{ext}"
        _write_crop_output(output_format, out_path, one_timepoint_per_channel,
                            per_channel_setup_ids, per_channel_voxel, box_size_xy, box_size_z,
                            track_id, channel_labels=channel_labels)
    return subdir, n_t


def extract_track_crop(csv_path, zarr_path, xml_path, box_size_xy, box_size_z, output_format,
                        output_path, setup_id=0, track_id=None, workers=1, clamp=False, mip=False):
    """Single-track, single-channel crop primitive -- finds the longest
    track in csv_path (the one spanning the most timepoints -- unless
    track_id is given, which picks that specific track instead; see
    _pick_track_ids for how ties are broken) and, for every timepoint that
    track has a spot at, crops a (box_size_z, box_size_xy, box_size_xy)-
    voxel box out of zarr_path (source setup `setup_id`) centered on that
    spot's position. The crop is always exactly that size in every
    dimension.

    xml_path is the BDV/BigStitcher dataset.xml Mastodon was pointed at --
    REQUIRED to correctly convert a spot's reported position back to a
    local pixel index in this setup's own array (see
    _build_view_transform_index for why a spot's X/Y/Z can't just be
    divided by the real voxel size).

    By default (clamp=False) the box is always centered exactly on the
    spot, zero-padding whatever falls outside the source volume -- so the
    tracked object is pixel-perfect centered in every frame, drifting or
    not, at the cost of some padding when it's near an edge. With
    clamp=True the box is shifted instead to stay fully inside the source
    volume whenever it can -- trading exact centering near an edge for
    guaranteed real data with no padding.

    box_size_z may be "auto" (or None) instead of a number: resolves to
    that setup's native Z depth (see _resolve_crop_box_size_z), and is
    always effectively clamped for that axis regardless of `clamp` above.

    mip=True writes an ADDITIONAL max-intensity-projected output next to
    output_path (same name with "_MIP" inserted before the extension --
    see _mip_suffixed_path) -- the full (box_size_z, box_size_xy,
    box_size_xy) volume at output_path is still written either way; MIP
    is purely an extra derived output, never a replacement for it.

    Writes to output_path (and, if mip, also to its "_MIP" sibling) via
    _write_crop_output (see there for the exact output format). Returns
    (track_id_used, n_frames, output_path, mip_output_path) --
    mip_output_path is None when mip=False.

    Raises ValueError if the CSV has no usable tracks (see
    _read_track_rows), if this channel has no data at any of the track's
    timepoints, or if track_id is given but not found."""
    tracks = _read_track_rows(csv_path)
    if not tracks:
        raise ValueError(f"'{csv_path}' has no usable tracks (a valid TrackID needs at least one "
                          f"spot with track ID >= 0 -- see append_csv_rows in "
                          f"mastodon_tracker.py).")
    track_id = _pick_track_ids(tracks, track_id=track_id, tie_break="first")[0]
    rows = tracks[track_id]

    zarr_path_str = str(zarr_path)
    transform_index = _build_view_transform_index(xml_path)
    zarr_root = zarr.open_group(store=zarr.storage.LocalStore(zarr_path_str), mode="r", zarr_format=2)
    box_size_z_resolved, clamp_z_auto = _resolve_crop_box_size_z(zarr_root, setup_id, rows, box_size_z)
    clamp_z = clamp or clamp_z_auto

    crops, voxel = _read_group_crops(zarr_path_str, transform_index, setup_id, rows, box_size_xy,
                                      box_size_z_resolved, clamp_z, clamp, track_id, workers)

    written = _write_crop_output(output_format, output_path, [crops], [setup_id], [voxel],
                                  box_size_xy, box_size_z_resolved, track_id)
    mip_written = None
    if mip:
        mip_crops = _mip_variant_of_crops(crops)
        mip_written = _write_crop_output(output_format, _mip_suffixed_path(output_path),
                                          [mip_crops], [setup_id], [voxel], box_size_xy, 1, track_id)
    return track_id, len(crops), written, mip_written



def parse_channel_selection(spec, available_setup_ids, on_missing="raise", warn=None):
    """Parses an "Output channels" spec into a sorted list of setup IDs to
    crop -- same comma/range/step syntax as parse_timepoint_selection (e.g.
    "0-2", "1,3", "0-4:2"). Blank/None means every available channel.

    available_setup_ids is the actual set of setup IDs present in the
    source zarr (not just an upper bound), so a request for a channel that
    doesn't exist in this particular dataset is caught here rather than
    failing on the first zarr lookup.

    on_missing: "raise" (default) -- any requested channel absent from
    available_setup_ids is a hard ValueError, same as always. "filter" --
    silently unavailable-safe instead: drops just the missing channel(s)
    and keeps the rest, or if NONE of the requested channels exist, falls
    back to every available channel (as if spec were blank) rather than
    resolving to nothing. Either way, if warn is given, it's called with
    one explanatory message describing exactly what happened -- most
    commonly a channel spec left over via "Remember" from an earlier,
    different (e.g. multi-channel) dataset now not matching this one."""
    if not spec or not spec.strip():
        return sorted(available_setup_ids)
    indices = []
    for part in spec.split(","):
        part = part.strip()
        if not part:
            continue
        if "-" in part:
            range_part, _, step_part = part.partition(":")
            start_s, end_s = range_part.split("-")
            start, end = int(start_s), int(end_s)
            step = int(step_part) if step_part else 1
            indices.extend(range(start, end + 1, step))
        else:
            indices.append(int(part))
    indices = sorted(set(indices))
    if not indices:
        raise ValueError(f"channel selection '{spec}' did not resolve to any channels")
    missing = [i for i in indices if i not in available_setup_ids]
    if not missing:
        return indices
    if on_missing == "raise":
        raise ValueError(f"channel selection '{spec}' includes channel(s) {missing} that don't "
                          f"exist in this dataset (available: {sorted(available_setup_ids)})")
    kept = [i for i in indices if i in available_setup_ids]
    if kept:
        if warn is not None:
            warn(f"Output channels '{spec}' includes channel(s) {missing} that don't exist in "
                 f"this dataset (available: {sorted(available_setup_ids)}) -- most likely left "
                 f"over via \"Remember\" from a different dataset. Using only the requested "
                 f"channel(s) that do exist here: {kept}.")
        return kept
    fallback = sorted(available_setup_ids)
    if warn is not None:
        warn(f"Output channels '{spec}' doesn't include any channel that exists in this "
             f"dataset (available: {sorted(available_setup_ids)}) -- most likely left over via "
             f"\"Remember\" from a different dataset. Using every available channel instead: "
             f"{fallback}.")
    return fallback


def extract_longest_track_crops(csv_path, zarr_path, xml_path, box_size_xy, box_size_z,
                                 output_format, output_dir, name_stem, channel_spec=None,
                                 track_id=None, tie_break="first", max_tracks=None,
                                 combine_channels=False, mip=False, mip_of_mip=False, workers=1,
                                 clamp=False, split_timepoints=False, progress_callback=None):
    """Same idea as extract_track_crop, but for one or more channels (and,
    optionally, one or more tied-longest tracks) at once -- the SAME
    track and the SAME timepoints are cropped out of every selected
    channel, since which track is longest doesn't depend on which channel
    you're looking at.

    tie_break: what to do when more than one track ties for "longest" --
    "first" (default, one deterministic pick -- see _pick_track_ids for
    why this replaced the old, effectively arbitrary tie-breaking) or
    "all" (crop every tied-longest track). Ignored if track_id is given
    explicitly.

    max_tracks: only relevant with tie_break="all" -- caps how many of the
    tied-longest tracks actually get cropped (lowest TrackID first, same
    order "all" already returns them in), for a dataset where a large
    number of tracks happen to tie and cropping every one of them isn't
    wanted. None or 0 means no cap (every tied track, the previous
    behavior). Ignored otherwise.

    combine_channels: if True, all selected channels for one track are
    written into a SINGLE output (per split_timepoints below) instead of
    one per channel (a multi-channel TIFF hyperstack, or for OME-Zarr a
    single .ome.zarr with one BDV "setup" per channel and ONE companion
    .xml). If the selected channels don't all have data at the exact same
    set of this track's timepoints, that track's group is reported as an
    error (see below) rather than silently misaligning channels.

    mip: if True, ONE ADDITIONAL max-intensity-projected output is written
    per track, next to its normal output(s) (<name_stem>[_track<tid>]
    _MIP.<ext>, straight in output_dir) -- the full (box_size_z,
    box_size_xy, box_size_xy) volume is still written either way; MIP is
    purely an extra derived output, never a replacement for it.
    Deliberately simple and independent of combine_channels/
    split_timepoints: always a single file, always every selected channel
    combined into it (regardless of combine_channels), always every
    timepoint in one multi-timepoint stack (never split into a
    track<tid>/ subfolder, regardless of split_timepoints) -- meant as a
    lightweight overview output, not something that multiplies into many
    files the way the full volume can.

    mip_of_mip: if True (and mip is also True -- ignored otherwise, there
    being no MIP to derive it from), a SECOND additional output is
    written per track, right next to the MIP (<name_stem>[_track<tid>]
    _MIP-of-MIP.<ext>): the MIP collapses Z per timepoint, this ALSO
    collapses the remaining TIME axis the same way (elementwise max), so
    the result is a single flat frame -- the highest intensity ever seen
    at each pixel across the whole tracked sequence (e.g. the full
    path/footprint a moving object swept through, not just its shape at
    one instant). Cheap -- derived from the MIP already in memory, no
    extra reads.

    split_timepoints: if False (default), each group is written as a
    single multi-timepoint file, as described below. If True, each group
    is instead written as one file PER TIMEPOINT, inside a per-track
    output_dir/track<tid>/ subfolder -- useful for tools/pipelines that
    expect a single volume per file rather than a T-stack. Frame numbers
    in the filename are the ORIGINAL dataset's timepoint index (zero-
    padded to 4 digits), not a 0..N-1 recount, so files stay traceable
    back to the source timelapse even across a track with gaps. See
    _write_crop_output_maybe_split. Never applies to the MIP output (see
    above).

    Output naming, all under output_dir with stem name_stem (a track-id
    part only appears in the FILENAME when more than one track is being
    cropped this pass AND split_timepoints is off -- with split_timepoints
    on, the per-track subfolder already disambiguates, so it's left out of
    the filename there; the MIP filename always includes the track-id part
    when there's more than one track, split or not, since it never uses a
    subfolder):
      one track, not combined:            <name_stem>_ch<setup>_longest_track_crop.<ext>
      one track, combined:                <name_stem>_longest_track_crop.<ext>
      N tracks, not combined:             <name_stem>_track<tid>_ch<setup>_longest_track_crop.<ext>
      N tracks, combined:                 <name_stem>_track<tid>_longest_track_crop.<ext>
      split, not combined:      track<tid>/<name_stem>_ch<setup>_t<frame>.<ext>
      split, combined:          track<tid>/<name_stem>_t<frame>.<ext>
      MIP, one track:                      <name_stem>_MIP.<ext>
      MIP, N tracks:                       <name_stem>_track<tid>_MIP.<ext>
      MIP-of-MIP, one track:               <name_stem>_MIP-of-MIP.<ext>
      MIP-of-MIP, N tracks:                <name_stem>_track<tid>_MIP-of-MIP.<ext>

    channel_spec: None/blank crops every channel present in zarr_path;
    otherwise a spec string in parse_channel_selection's syntax.

    progress_callback, if given, is called as progress_callback(done,
    total) -- once with done=0 right after `total` (the total number of
    individual timepoint reads across every group being cropped this
    call) is known, then again after each one finishes, in whatever
    thread happens to complete it (may be called from worker threads
    concurrently, not just the calling thread -- a callback that touches
    a GUI must marshal to the right thread itself). Exceptions raised by
    the callback are swallowed (progress reporting is never allowed to
    break the actual crop).

    Returns a list of result dicts, one per (track, channel-or-channel-
    group, volume-or-MIP-or-MIP-of-MIP) actually attempted: {"track_id",
    "setup_ids", "kind" ("volume", "mip", or "mip_of_mip"), "n_frames",
    "n_files", "output_path"} on success, or {"track_id", "setup_ids",
    "kind", "error"} if that group had no data at any of the track's
    timepoints, or (combined mode only) the selected channels didn't
    line up -- one group/kind failing doesn't stop the others. With
    mip=False, every result's "kind" is "volume" (unchanged from before
    mip existed), and mip_of_mip never produces a result at all. "n_files"
    is 1 unless split_timepoints is on, in which case it's how many
    per-timepoint files that group wrote, and "output_path" is that
    group's track<tid>/ subfolder rather than a single file.

    Concurrency: `workers` is a TOTAL budget shared across every (track,
    channel) group being cropped this call, not a per-channel or per-
    track one. Every group's per-timepoint reads are submitted onto ONE
    shared thread pool up front, before any of them are waited on -- so
    with multiple channels selected (and/or, with tie_break="all",
    multiple tied tracks), their reads genuinely interleave and run
    concurrently instead of one channel finishing before the next one's
    reads are even submitted. This only matters when there's more than
    one group; a single track/single channel crop behaves the same as
    before."""
    tracks = _read_track_rows(csv_path)
    if not tracks:
        raise ValueError(f"'{csv_path}' has no usable tracks (a valid TrackID needs at least one "
                          f"spot with track ID >= 0 -- see append_csv_rows in "
                          f"mastodon_tracker.py).")
    track_ids = _pick_track_ids(tracks, track_id=track_id, tie_break=tie_break,
                                 max_tracks=max_tracks)
    multiple_tracks = len(track_ids) > 1

    zarr_root = zarr.open_group(store=zarr.storage.LocalStore(str(zarr_path)), mode="r", zarr_format=2)
    available = set()
    for key in zarr_root.group_keys():
        m = re.match(r"setup(\d+)$", key)
        if m:
            available.add(int(m.group(1)))
    if not available:
        raise ValueError(f"'{zarr_path}' has no setup*/ groups -- nothing to crop.")
    setup_ids = parse_channel_selection(channel_spec, available, on_missing="filter", warn=print)

    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    ext = "ome.zarr" if output_format == "ome-zarr" else "tif"  # used directly for the MIP path below
    zarr_path_str = str(zarr_path)
    transform_index = _build_view_transform_index(xml_path)

    # ---- Phase 1: resolve each group's box_size_z/clamp_z up front -------
    # Cheap (one small zarr metadata lookup each), and needed before any
    # reads can be submitted since it determines the crop's Z extent for
    # that specific setup (which can differ between channels/tiles).
    groups = [(tid, setup_id) for tid in track_ids for setup_id in setup_ids]
    resolved = {}  # (tid, setup_id) -> (box_size_z_resolved, clamp_z) or ("error", msg)
    for tid, setup_id in groups:
        try:
            bz, clamp_z_auto = _resolve_crop_box_size_z(zarr_root, setup_id, tracks[tid], box_size_z)
            resolved[(tid, setup_id)] = (bz, clamp or clamp_z_auto)
        except ValueError as e:
            resolved[(tid, setup_id)] = ("error", f"Track {tid}: {e}")

    # ---- Phase 2: submit EVERY group's reads onto one shared pool, all at
    # once, before waiting on any of them -- this is what actually lets
    # different groups' reads overlap (see the concurrency note above). ----
    workers = max(1, int(workers or 1))
    use_pool = workers > 1 and sum(len(tracks[tid]) for tid, setup_id in groups
                                    if resolved[(tid, setup_id)][0] != "error") > 1

    total_reads = sum(len(tracks[tid]) for tid, setup_id in groups
                       if resolved[(tid, setup_id)][0] != "error")
    progress_lock = threading.Lock()
    progress_done = [0]

    def _report_progress(done):
        if progress_callback is None:
            return
        try:
            progress_callback(done, total_reads)
        except Exception:
            pass  # progress reporting must never break the actual crop

    def _note_one_done(_future=None):
        with progress_lock:
            progress_done[0] += 1
            done = progress_done[0]
        _report_progress(done)

    _report_progress(0)

    executor = ThreadPoolExecutor(max_workers=workers) if use_pool else None
    try:
        pending = {}  # (tid, setup_id) -> list of futures, or already-computed results
        for tid, setup_id in groups:
            entry = resolved[(tid, setup_id)]
            if entry[0] == "error":
                continue
            box_size_z_resolved, clamp_z = entry
            rows = tracks[tid]
            if executor is not None:
                futures = [
                    executor.submit(_read_one_crop, zarr_path_str, setup_id, box_size_z_resolved,
                                     box_size_xy, clamp_z, clamp, row, transform_index)
                    for row in rows]
                if progress_callback is not None:
                    for fut in futures:
                        fut.add_done_callback(_note_one_done)
                pending[(tid, setup_id)] = futures
            else:
                results_list = []
                for row in rows:
                    results_list.append(
                        _read_one_crop(zarr_path_str, setup_id, box_size_z_resolved, box_size_xy,
                                        clamp_z, clamp, row, transform_index))
                    _note_one_done()
                pending[(tid, setup_id)] = results_list

        # ---- Phase 3: collect, one group at a time (cheap now -- the
        # actual I/O already ran/is running concurrently above). ----------
        group_results = {}  # (tid, setup_id) -> (crops, voxel, box_size_z_resolved) or ("error", msg)
        for tid, setup_id in groups:
            entry = resolved[(tid, setup_id)]
            if entry[0] == "error":
                group_results[(tid, setup_id)] = entry
                continue
            box_size_z_resolved, _clamp_z = entry
            raw = pending[(tid, setup_id)]
            results_raw = [f.result() if hasattr(f, "result") else f for f in raw]
            try:
                crops, voxel = _collect_and_sort_crops(results_raw, setup_id, zarr_path_str, tid)
            except ValueError as e:
                group_results[(tid, setup_id)] = ("error", str(e))
                continue
            group_results[(tid, setup_id)] = (crops, voxel, box_size_z_resolved)
    finally:
        if executor is not None:
            executor.shutdown(wait=True)

    # ---- Phase 4: assemble/write outputs from the collected groups -------
    # Every group's full-volume output is written first, respecting
    # combine_channels/split_timepoints; if mip is on, ONE additional MIP
    # output is written per track right after -- always a single,
    # multi-timepoint, ALL-selected-channels-combined file straight in
    # output_dir, regardless of combine_channels/split_timepoints (a
    # deliberate simplification -- MIP is a lightweight overview output,
    # not meant to multiply into per-channel/per-timepoint files the way
    # the full volume can). Never a replacement for the full volume.
    results = []
    for tid in track_ids:
        # The track-id part of a filename is redundant with the track<tid>/
        # subfolder when splitting -- left out there, kept as before
        # otherwise (see the docstring's "Output naming" table). Doesn't
        # apply to the MIP filename, which never uses a subfolder.
        tid_part = "" if split_timepoints else (f"_track{tid}" if multiple_tracks else "")
        mip_tid_part = f"_track{tid}" if multiple_tracks else ""

        # Every selected channel's crops for this track, gathered once,
        # regardless of combine_channels -- used to write the full-volume
        # output(s) below (combined or per-channel, per combine_channels)
        # and, separately, always feeds the single combined MIP file.
        per_channel_crops, per_channel_voxel = [], []
        per_channel_errors = {}
        for setup_id in setup_ids:
            entry = group_results[(tid, setup_id)]
            if entry[0] == "error":
                per_channel_errors[setup_id] = entry[1]
                continue
            crops, voxel, bz = entry
            per_channel_crops.append(crops)
            per_channel_voxel.append(voxel)

        if combine_channels:
            if per_channel_errors:
                failed = "; ".join(f"channel {sid}: {err}" for sid, err in per_channel_errors.items())
                results.append({"track_id": tid, "setup_ids": setup_ids, "kind": "volume",
                                "error": failed})
            else:
                box_size_z_eff = group_results[(tid, setup_ids[0])][2]
                # Channels can end up with different numbers of usable frames
                # if one channel simply has no data at a timepoint another
                # does -- can't combine mismatched channel lengths/frame sets
                # into one stack, so that's a hard error for this track's
                # group rather than silently misaligning channels.
                frame_sets = [tuple(f for f, _ in chan) for chan in per_channel_crops]
                if len(set(frame_sets)) > 1:
                    results.append({"track_id": tid, "setup_ids": setup_ids, "kind": "volume",
                                    "error": "selected channels have data at different timepoints "
                                             "for this track -- can't combine into one file (try "
                                             "without \"Combine channels\", or crop fewer "
                                             "channels)."})
                else:
                    # Split-timepoint filenames already carry the frame
                    # number as their whole distinguishing suffix (and sit
                    # inside a track<tid>/ subfolder besides), so
                    # "_longest_track_crop" would be pure redundancy there
                    # -- left in only for the single multi-timepoint file
                    # case, where it's the only thing saying what kind of
                    # file it is.
                    base_name = (f"{name_stem}{tid_part}" if split_timepoints
                                 else f"{name_stem}{tid_part}_longest_track_crop")
                    written, n_files = _write_crop_output_maybe_split(
                        output_format, output_dir, base_name, per_channel_crops, setup_ids,
                        per_channel_voxel, box_size_xy, box_size_z_eff, tid, split_timepoints)
                    results.append({"track_id": tid, "setup_ids": setup_ids, "kind": "volume",
                                    "n_frames": len(per_channel_crops[0]), "n_files": n_files,
                                    "output_path": written})
        else:
            for setup_id in setup_ids:
                if setup_id in per_channel_errors:
                    results.append({"track_id": tid, "setup_ids": [setup_id], "kind": "volume",
                                    "error": per_channel_errors[setup_id]})
                    continue
                entry = group_results[(tid, setup_id)]
                crops, voxel, bz = entry
                base_name = (f"{name_stem}{tid_part}_ch{setup_id}" if split_timepoints
                             else f"{name_stem}{tid_part}_ch{setup_id}_longest_track_crop")
                written, n_files = _write_crop_output_maybe_split(
                    output_format, output_dir, base_name, [crops], [setup_id], [voxel],
                    box_size_xy, bz, tid, split_timepoints)
                results.append({"track_id": tid, "setup_ids": [setup_id], "kind": "volume",
                                "n_frames": len(crops), "n_files": n_files, "output_path": written})

        if not mip:
            continue
        if not per_channel_crops:
            results.append({"track_id": tid, "setup_ids": setup_ids, "kind": "mip",
                            "error": "no selected channel had data for this track."})
            continue
        mip_frame_sets = [tuple(f for f, _ in chan) for chan in per_channel_crops]
        if len(set(mip_frame_sets)) > 1:
            results.append({"track_id": tid, "setup_ids": setup_ids, "kind": "mip",
                            "error": "selected channels have data at different timepoints for "
                                     "this track -- can't combine them into one MIP file."})
            continue
        mip_per_channel_crops = [_mip_variant_of_crops(chan) for chan in per_channel_crops]
        mip_setup_ids = [sid for sid in setup_ids if sid not in per_channel_errors]
        mip_out_path = output_dir / f"{name_stem}{mip_tid_part}_MIP.{ext}"
        mip_written = _write_crop_output(output_format, mip_out_path, mip_per_channel_crops,
                                          mip_setup_ids, per_channel_voxel, box_size_xy, 1, tid)
        results.append({"track_id": tid, "setup_ids": mip_setup_ids, "kind": "mip",
                        "n_frames": len(mip_per_channel_crops[0]), "n_files": 1,
                        "output_path": mip_written})

        if mip_of_mip:
            mip_of_mip_per_channel_crops = [_mip_of_mip_variant(chan) for chan in mip_per_channel_crops]
            mip_of_mip_out_path = output_dir / f"{name_stem}{mip_tid_part}_MIP-of-MIP.{ext}"
            mip_of_mip_written = _write_crop_output(
                output_format, mip_of_mip_out_path, mip_of_mip_per_channel_crops, mip_setup_ids,
                per_channel_voxel, box_size_xy, 1, tid)
            results.append({"track_id": tid, "setup_ids": mip_setup_ids, "kind": "mip_of_mip",
                            "n_frames": 1, "n_files": 1, "output_path": mip_of_mip_written})
    return results


def extract_track_crop_multi_channel(csv_path, zarr_path, xml_path, box_size_xy, box_size_z,
                                      output_format, output_dir, name_stem, channel_spec=None,
                                      track_id=None, workers=1, clamp=False):
    """Backward-compatible alias for extract_longest_track_crops with none
    of the newer options engaged (single deterministic longest track, one
    output file per channel) -- kept in case anything else still calls
    this name directly. See extract_longest_track_crops for the current,
    fuller-featured entry point (tie_break/combine_channels/mip)."""
    return extract_longest_track_crops(
        csv_path, zarr_path, xml_path, box_size_xy, box_size_z, output_format, output_dir,
        name_stem, channel_spec=channel_spec, track_id=track_id, workers=workers, clamp=clamp)


def _exclude_fully_missing_setups(setups, missing, n_t):
    """BigStitcher's OME-Zarr/N5 loader determines each setup's pixel data
    type by peeking at one real array from that setup -- there's no separate
    place in the XML that states it for this format. If a setup has ZERO
    successfully-written timepoints, there's nothing to peek at, and
    BigStitcher throws ("All timepoints for setupId N are declared missing")
    and aborts opening the WHOLE file -- not just that one setup.

    So: any setup with no successful timepoints at all gets dropped from the
    XML entirely (with a warning), rather than declared 100% missing. That
    lets BigStitcher still open everything else. Returns (kept_setups,
    dropped_setups, filtered_missing) -- filtered_missing has entries for
    dropped setups removed, since they're no longer declared at all."""
    dropped = [s for s in setups if all((s['id'], t) in missing for t in range(n_t))]
    if not dropped:
        return setups, [], missing
    dropped_ids = {s['id'] for s in dropped}
    kept = [s for s in setups if s['id'] not in dropped_ids]
    filtered_missing = {(sid, t) for sid, t in missing if sid not in dropped_ids}
    return kept, dropped, filtered_missing


def list_xml_channels_and_tiles(xml_path):
    """Read just the <Attributes name="channel"/"tile"> blocks of an existing
    BigStitcher XML -- (id, name) pairs for each -- so a UI can offer a
    dropdown/listbox of what's actually in this dataset before picking a
    flip target. Cheap: doesn't touch ViewRegistrations at all."""
    tree = ET.parse(str(xml_path))
    root = tree.getroot()
    view_setups_el = root.find("SequenceDescription").find("ViewSetups")
    channels, tiles = [], []
    for attr_block in view_setups_el.findall("Attributes"):
        name = attr_block.get("name")
        if name == "channel":
            for ch in attr_block.findall("Channel"):
                channels.append((int(ch.find("id").text), ch.find("name").text))
        elif name == "tile":
            for t in attr_block.findall("Tile"):
                tiles.append((int(t.find("id").text), t.find("name").text))
    channels.sort()
    tiles.sort()
    return channels, tiles


def resolve_flip_ids(spec, names_by_id):
    """spec: comma-separated string of ids and/or name substrings, e.g. '1',
    'camshort', or '1,camshort'. names_by_id: dict {id: name}. Matching
    against names is case-insensitive substring matching. Returns a set of
    resolved integer ids. Raises ValueError if a name token matches nothing."""
    if not spec:
        return set()
    result = set()
    for token in str(spec).split(','):
        token = token.strip()
        if not token:
            continue
        if token.lstrip('-').isdigit():
            result.add(int(token))
        else:
            matches = [i for i, name in names_by_id.items() if token.lower() in name.lower()]
            if not matches:
                raise ValueError(
                    f"no name contains '{token}' -- available: {sorted(names_by_id.items())}")
            result.update(matches)
    return result


# kept as an alias -- this is what convert()/the CLI's --flip-channel calls
resolve_flip_channels = resolve_flip_ids


def apply_axis_flip(setups, flip_ids, axis="channel"):
    """Marks every setup whose `axis` id ('channel' or 'tile') is in
    flip_ids to be mirrored horizontally (x), and -- grouped by the *other*
    axis -- overrides its translation to exactly match the group's
    reference (first non-flipped) setup on that axis.

    Why the translation override: this fixes the situation where one of two
    channels (or, on some setups, tiles) is actually a second camera looking
    at the very same field of view as the other (e.g. two optical paths off
    a beamsplitter with a differing number of fold mirrors, so one image
    comes out mirrored) -- but the acquisition metadata still reports its
    own stage/affine position as if it were physically elsewhere. Overriding
    the translation to match the reference puts it back on top of (not
    beside) the reference, and the mirror ViewTransform (added in
    build_bdv_xml) then corrects the pixel content itself.

    If every setup in a group is flagged for flip (no reference available),
    the mirror is still applied but the translation is left as-is, since
    there's nothing to align to."""
    if not flip_ids:
        return
    other_axis = "tile" if axis == "channel" else "channel"
    by_group = {}
    for s in setups:
        by_group.setdefault(s[other_axis], []).append(s)
    for group in by_group.values():
        reference = None
        for s in sorted(group, key=lambda s: s[axis]):
            if s[axis] not in flip_ids:
                reference = s
                break
        for s in group:
            if s[axis] in flip_ids:
                s['flip_x'] = True
                if reference is not None:
                    s['translation_um'] = reference.get('translation_um', (0.0, 0.0, 0.0))


# kept as an alias for the same reason as resolve_flip_channels above
apply_channel_flip = apply_axis_flip


def flip_existing_xml(xml_path, flip_spec, axis="channel", output_path=None):
    """Add/update the flip correction directly inside an existing BigStitcher
    XML (e.g. from an earlier run of this script), without re-reading the
    original Luxendo/CZI/TIFF source at all. Reads channel/tile ids+names and
    image size straight out of the XML's own <ViewSetups>, then applies the
    same logic as apply_axis_flip() + build_bdv_xml()'s flip block: grouped
    by the axis NOT being flipped, per timepoint, the flipped setup's
    "Translation to Nominal Grid" is replaced with a copy of its group's
    reference (non-flipped) setup's translation for that same timepoint, and
    a "Flip channel (mirror x)" ViewTransform is appended as the last child
    (applied first, to raw pixel data, before calibration/translation).

    axis: 'channel' (default) or 'tile' -- which attribute flip_spec's ids/
    names are matched against.

    Safe to re-run: any previously-added flip/translation entries for the
    targeted setup(s) are replaced, not duplicated.

    Returns (output_path, n_view_registrations_updated)."""
    tree = ET.parse(str(xml_path))
    root = tree.getroot()
    seq = root.find("SequenceDescription")
    view_setups_el = seq.find("ViewSetups")

    setup_info = {}  # setup id -> {channel, tile, size: (x, y, z)}
    for vs in view_setups_el.findall("ViewSetup"):
        sid = int(vs.find("id").text)
        size = tuple(int(v) for v in vs.find("size").text.split())
        attrs = vs.find("attributes")
        setup_info[sid] = {
            "channel": int(attrs.find("channel").text),
            "tile": int(attrs.find("tile").text),
            "size": size,
        }

    names_by_id = {}
    attr_tag = "Channel" if axis == "channel" else "Tile"
    for attr_block in view_setups_el.findall("Attributes"):
        if attr_block.get("name") == axis:
            for item in attr_block.findall(attr_tag):
                names_by_id[int(item.find("id").text)] = item.find("name").text
    if not names_by_id:
        names_by_id = {v[axis]: str(v[axis]) for v in setup_info.values()}

    flip_ids = resolve_flip_ids(flip_spec, names_by_id)
    if not flip_ids:
        raise ValueError(f"--flip-{axis} resolved to no {axis}s")

    other_axis = "tile" if axis == "channel" else "channel"
    view_regs_el = root.find("ViewRegistrations")
    by_group_tp = {}
    for vr in view_regs_el.findall("ViewRegistration"):
        sid = int(vr.get("setup"))
        tp = vr.get("timepoint")
        info = setup_info[sid]
        by_group_tp.setdefault((info[other_axis], tp), {})[info[axis]] = vr

    n_updated = 0
    for (_group_key, _tp), by_axis_id in by_group_tp.items():
        reference_vr = None
        for aid in sorted(by_axis_id):
            if aid not in flip_ids:
                reference_vr = by_axis_id[aid]
                break
        for aid, vr in by_axis_id.items():
            if aid not in flip_ids:
                continue
            sid = int(vr.get("setup"))
            size_x = setup_info[sid]["size"][0]

            for vt in list(vr.findall("ViewTransform")):
                name_el = vt.find("Name")
                if name_el is not None and name_el.text in (
                        "Flip channel (mirror x)", "Translation to Nominal Grid"):
                    vr.remove(vt)

            if reference_vr is not None:
                ref_translation = None
                for vt in reference_vr.findall("ViewTransform"):
                    name_el = vt.find("Name")
                    if name_el is not None and name_el.text == "Translation to Nominal Grid":
                        ref_translation = vt.find("affine").text
                        break
                if ref_translation is not None:
                    vt_translate = ET.Element("ViewTransform", type="affine")
                    ET.SubElement(vt_translate, "Name").text = "Translation to Nominal Grid"
                    ET.SubElement(vt_translate, "affine").text = ref_translation
                    vr.insert(0, vt_translate)

            vt_flip = ET.SubElement(vr, "ViewTransform", type="affine")
            ET.SubElement(vt_flip, "Name").text = "Flip channel (mirror x)"
            ET.SubElement(vt_flip, "affine").text = (
                f"-1.0 0.0 0.0 {size_x} 0.0 1.0 0.0 0.0 0.0 0.0 1.0 0.0"
            )
            n_updated += 1

    out_path = Path(output_path) if output_path else Path(xml_path)
    write_xml(root, out_path)
    return out_path, n_updated



def build_bdv_xml(info, zarr_dirname, setups, missing=None):
    """setups: list of dicts {id, tile, channel, name}
    missing: optional set of (setup_id, timepoint) pairs that failed to read/write
    and have no data -- these get skipped from the ImageLoader and declared in
    <MissingViews> so BigStitcher knows to leave them out instead of erroring."""
    missing = missing or set()
    vx, vy, vz = info.voxel_size_um

    root = ET.Element("SpimData", version="0.2")
    ET.SubElement(root, "BasePath", type="relative").text = "."

    seq = ET.SubElement(root, "SequenceDescription")
    loader = ET.SubElement(seq, "ImageLoader", format="bdv.multimg.zarr", version="1.0")
    ET.SubElement(loader, "zarr", type="relative").text = zarr_dirname
    zgroups = ET.SubElement(loader, "zgroups")
    for s in setups:
        for t in range(info.n_t):
            if (s['id'], t) in missing:
                continue  # no array was written for this view -- leave it out entirely
            zg = ET.SubElement(zgroups, "zgroup", setup=str(s['id']), timepoint=str(t))
            ET.SubElement(zg, "path").text = f"setup{s['id']}/timepoint{t}"

    view_setups = ET.SubElement(seq, "ViewSetups")
    for s in setups:
        vs = ET.SubElement(view_setups, "ViewSetup")
        ET.SubElement(vs, "id").text = str(s['id'])
        ET.SubElement(vs, "name").text = s['name']
        size_x, size_y, size_z = s.get("size", (info.size_x, info.size_y, info.n_z))
        ET.SubElement(vs, "size").text = f"{size_x} {size_y} {size_z}"
        voxel = ET.SubElement(vs, "voxelSize")
        ET.SubElement(voxel, "unit").text = "micrometer"
        ET.SubElement(voxel, "size").text = f"{vx} {vy} {vz}"
        attrs = ET.SubElement(vs, "attributes")
        ET.SubElement(attrs, "channel").text = str(s['channel'])
        ET.SubElement(attrs, "illumination").text = "0"
        ET.SubElement(attrs, "angle").text = "0"
        ET.SubElement(attrs, "tile").text = str(s['tile'])

    def attr_block(name, tag, ids_names):
        block = ET.SubElement(view_setups, "Attributes", name=name)
        for _id, _name in ids_names:
            item = ET.SubElement(block, tag)
            ET.SubElement(item, "id").text = str(_id)
            ET.SubElement(item, "name").text = str(_name)

    attr_block("channel", "Channel", [(c, info.channel_names[c]) for c in sorted(set(s['channel'] for s in setups))])
    attr_block("illumination", "Illumination", [(0, 0)])
    attr_block("angle", "Angle", [(0, 0)])
    attr_block("tile", "Tile", [(t, t) for t in sorted(set(s['tile'] for s in setups))])

    tp = ET.SubElement(seq, "Timepoints", type="range")
    ET.SubElement(tp, "first").text = "0"
    ET.SubElement(tp, "last").text = str(info.n_t - 1)
    missing_views_el = ET.SubElement(seq, "MissingViews")
    for setup_id, t in sorted(missing):
        ET.SubElement(missing_views_el, "MissingView", timepoint=str(t), setup=str(setup_id))

    # BigStitcher's own native convention (confirmed by direct inspection of
    # a real BigStitcher-produced OME-Zarr export, "3_position3_BigStitcher-
    # test.xml", for an anisotropic 0.108333x0.108333x2.5 um/px dataset)
    # normalizes the whole ViewRegistration transform chain to the X pixel
    # size as the reference unit -- NOT identity, and NOT real micrometers.
    # calibration = (1.0, vy/vx, vz/vx): X stays 1.0 (already the reference
    # unit), Y and Z get the ratio needed to express their pixel size in
    # that same unit. That real file's calibration affine was exactly
    # "1.0 ... 1.0 ... 23.076923076923148" for vz/vx = 2.5/0.108333 --
    # confirmed to the last digit. Any translation is normalized the same
    # way (divided by vx, not by each axis' own voxel size), so it composes
    # correctly with a calibration whose X term is 1.0.
    #
    # This single convention resolves three separately-verified symptoms:
    #   1. Tiled dataset fusion bounding box (~6x too small): our computed
    #      tile offset (267.365 um) divided by vx (0.145, square pixels in
    #      that dataset) landed on 1843.9px, matching a real BigStitcher-
    #      resaved reference XML's own value of 1844px -- unaffected by this
    #      change since vx==vy there made "divide by vx" and "divide by vy"
    #      identical.
    #   2. Squeezed-Z display: identity calibration (Z ratio forced to 1.0)
    #      was the actual cause after all -- but the fix isn't real
    #      micrometers, it's the vx-normalized ratio.
    #   3. Quick Display / Fusion preview double-scaling on a single-position
    #      dataset (2304x2304x35px previewed at 251x251x86px): caused
    #      specifically by baking real micrometers into calibration, not by
    #      having a non-identity calibration at all -- X/Y calibration here
    #      stays 1.0 (or vy/vx, usually ~1.0), so the pixel count is not
    #      rescaled the way real micrometers rescaled it.
    # Don't revert any part of this without the same kind of direct
    # comparison against a real BigStitcher-produced reference XML that
    # resolved the contradiction between symptoms 2 and 3 above.
    def _setup_translation_um(s):
        translation_um = s.get("translation_um")
        if translation_um is not None:
            return translation_um
        if info.tile_positions_um and s['tile'] < len(info.tile_positions_um):
            tx, ty = info.tile_positions_um[s['tile']]
            return (tx, ty, 0.0)
        return (0.0, 0.0, 0.0)

    view_regs = ET.SubElement(root, "ViewRegistrations")
    for s in setups:
        for t in range(info.n_t):
            if (s['id'], t) in missing:
                continue
            vr = ET.SubElement(view_regs, "ViewRegistration", timepoint=str(t), setup=str(s['id']))

            tx_um, ty_um, tz_um = _setup_translation_um(s)

            if tx_um != 0.0 or ty_um != 0.0 or tz_um != 0.0:
                # Normalized to vx (the X pixel size), matching calibration
                # below -- NOT each axis' own voxel size. When vx==vy (the
                # common case) this is identical to the old per-axis-divide
                # behavior; it only differs for non-square X/Y pixels.
                tx_n, ty_n, tz_n = tx_um / vx, ty_um / vx, tz_um / vx
                vt_translate = ET.SubElement(vr, "ViewTransform", type="affine")
                ET.SubElement(vt_translate, "Name").text = "Translation to Nominal Grid"
                ET.SubElement(vt_translate, "affine").text = (
                    f"1.0 0.0 0.0 {tx_n} 0.0 1.0 0.0 {ty_n} 0.0 0.0 1.0 {tz_n}"
                )

            vt_cal = ET.SubElement(vr, "ViewTransform", type="affine")
            ET.SubElement(vt_cal, "Name").text = "calibration"
            ET.SubElement(vt_cal, "affine").text = (
                f"1.0 0.0 0.0 0.0 0.0 {vy / vx} 0.0 0.0 0.0 0.0 {vz / vx} 0.0"
            )
            # actual pixel dimensions against a known physical size) as both
            # bugs above, not just "does the viewer look right."

            if s.get("flip_x"):
                # Listed last -> applied first (BigStitcher/BDV convention:
                # transforms are applied last-to-first), i.e. this mirrors
                # the raw pixel data in its own local footprint [0, size_x]
                # *before* calibration/translation place it in the world --
                # so the translation above (already pointing at the
                # reference channel's position, see apply_channel_flip) is
                # what actually lands it in the right spot, mirrored.
                size_x = s.get("size", (info.size_x, info.size_y, info.n_z))[0]
                vt_flip = ET.SubElement(vr, "ViewTransform", type="affine")
                ET.SubElement(vt_flip, "Name").text = "Flip channel (mirror x)"
                ET.SubElement(vt_flip, "affine").text = (
                    f"-1.0 0.0 0.0 {size_x} 0.0 1.0 0.0 0.0 0.0 0.0 1.0 0.0"
                )


    return root


def write_xml(root_element, path):
    rough = ET.tostring(root_element, encoding="unicode")
    pretty = minidom.parseString(rough).toprettyxml(indent="  ")
    # drop blank lines minidom likes to insert
    pretty = "\n".join(line for line in pretty.splitlines() if line.strip())
    Path(path).write_text(pretty, encoding="utf-8")


def write_progress_xml(info, zarr_path, xml_path, setups, all_pairs, succeeded, t_out):
    """Rewrite the XML with whatever's actually on disk right now, marking
    everything else as a missing view -- lets BigDataViewer/BigStitcher open
    the dataset mid-conversion and see the timepoints finished so far,
    instead of only getting a usable XML once everything is done."""
    missing_now = all_pairs - succeeded
    xml_root = build_bdv_xml(info, zarr_path.name, setups, missing=missing_now if missing_now else None)
    write_xml(xml_root, xml_path)
    print(f"  [xml] updated {xml_path.name} after timepoint{t_out} finished -- "
          f"already viewable in BigDataViewer/BigStitcher", flush=True)


def parse_timepoint_selection(spec, total_t):
    """Parse a --timepoints spec into a sorted list of 0-based source indices.

    Accepts a comma-separated mix of single indices and ranges:
        "5"             -> [5]
        "0-9"           -> [0,1,...,9]        (inclusive)
        "0-20:2"        -> [0,2,4,...,20]     (inclusive, with step)
        "0-4,10,20-24"  -> combination of the above
    `total_t` is the number of timepoints actually present, used to validate.
    """
    indices = []
    for part in spec.split(","):
        part = part.strip()
        if not part:
            continue
        if "-" in part:
            range_part, _, step_part = part.partition(":")
            start_s, end_s = range_part.split("-")
            start, end = int(start_s), int(end_s)
            step = int(step_part) if step_part else 1
            indices.extend(range(start, end + 1, step))
        else:
            indices.append(int(part))
    indices = sorted(set(indices))
    if not indices:
        raise ValueError(f"--timepoints '{spec}' did not resolve to any timepoints")
    if indices[0] < 0 or indices[-1] >= total_t:
        raise ValueError(f"--timepoints '{spec}' selects index {indices[-1]} but the "
                          f"input only has timepoints 0..{total_t - 1}")
    return indices



def bigstitcher_box_to_source_ranges(ranges, voxel_size_um, bigstitcher_downsample=1.0):
    """Converts a BigStitcher bounding box ({'x': (min, max), 'y': ..., 'z':
    ...}, any axis may be None) into source pixel/slice ranges for this file.

    BigStitcher shows coordinates in the dataset's "world" units, which for
    datasets written by this converter are one X pixel OF THAT DATASET in
    every axis (see build_bdv_xml: calibration is normalized to the X pixel
    size). So one world unit is vx * bigstitcher_downsample micrometers,
    where bigstitcher_downsample is the XY downsampling the dataset viewed in
    BigStitcher was converted with (1 if none). Isotropic resampling doesn't
    change this -- it only changes how many Z slices there are, not what one
    world unit means physically. Dividing by the SOURCE voxel size per axis
    then gives source pixels/slices: x * u/vx, y * u/vy, z * u/vz.

    Start is rounded down and end rounded up (BigStitcher's max is
    inclusive, our end is exclusive), so the crop never loses a slice at
    either edge. Assumes a single-tile dataset (or tile 0 at the origin):
    for a tiled/stitched dataset, the box also includes each tile's offset."""
    import math
    vx, vy, vz = voxel_size_um
    unit_um = vx * (bigstitcher_downsample or 1.0)
    out = {}
    for ax, v in (("x", vx), ("y", vy), ("z", vz)):
        r = ranges.get(ax)
        if not r:
            out[ax] = None
            continue
        lo = max(0, int(math.floor(r[0] * unit_um / v)))
        hi = int(math.ceil((r[1] + 1) * unit_um / v)) if r[1] == int(r[1]) else \
             int(math.ceil(r[1] * unit_um / v))
        out[ax] = (lo, max(hi, lo + 1))
    return out

def validate_roi_range(name, start, end, total):
    """Validate a (start, end) pixel range (end exclusive) against the full
    source extent along one axis."""
    # An end beyond the real size (e.g. the "max" typed in from a different
    # or already-resampled file) is trimmed to the real size with a note,
    # rather than failing the whole conversion -- the intent ("up to the
    # end") is unambiguous. A start that's out of range, or an empty range,
    # is still an error, since there's no sensible guess for what was meant.
    if end > total and 0 <= start < total:
        print(f"  [note] --{name} end {end} is beyond this file's size ({total}) -- "
              f"using {total} instead (i.e. up to the last one).")
        end = total
    if start < 0 or end <= start or end > total:
        raise ValueError(f"--{name} {start} {end} is out of bounds for size {total} "
                          f"(valid: 0 <= start < end <= {total})")
    return (start, end)


def confirm_pixel_size(voxel_size_um, from_override):
    """Show the voxel size that will be used and, unless it was already
    forced via --pixel-size, let the user type replacement values."""
    vx, vy, vz = voxel_size_um
    if from_override:
        print(f"Pixel size (x, y, z) in micrometers: {vx}  {vy}  {vz}  (from --pixel-size)")
        return voxel_size_um

    print(f"Detected pixel size (x, y, z) in micrometers: {vx}  {vy}  {vz}")
    try:
        answer = input("Press Enter to accept, or type replacement values as "
                        "'x y z' (micrometers): ").strip()
    except EOFError:
        print("  (running non-interactively, keeping detected values)")
        return voxel_size_um
    if not answer:
        return voxel_size_um
    parts = answer.replace(",", " ").split()
    try:
        if len(parts) != 3:
            raise ValueError
        new_size = tuple(float(p) for p in parts)
    except ValueError:
        print(f"  [warn] could not parse '{answer}' as three numbers 'x y z'; "
              f"keeping detected values {vx}  {vy}  {vz}")
        return voxel_size_um
    print(f"  Using pixel size: {new_size[0]}  {new_size[1]}  {new_size[2]}")
    return new_size


def _format_duration(seconds):
    """Human-readable duration, e.g. '42.3s', '2m 5s', '1h 03m 12s'."""
    if seconds < 60:
        return f"{seconds:.1f}s"
    minutes, sec = divmod(int(round(seconds)), 60)
    if minutes < 60:
        return f"{minutes}m {sec:02d}s"
    hours, minutes = divmod(minutes, 60)
    return f"{hours}h {minutes:02d}m {sec:02d}s"


def _sanitize_stem(stem):
    """BigStitcher/BigDataViewer's Java-side path handling can choke on
    spaces and other special characters in filenames (seen in practice: a
    URI-parsing crash on 'file:/D:/...name with spaces.ome.zarr'). Rather
    than rely on every source file being named safely, replace anything
    that isn't alphanumeric/underscore/hyphen/dot with an underscore in
    whatever WE generate -- so our own output is always safe to open,
    independent of how the original CZI/TIFF happened to be named."""
    safe = re.sub(r"[^A-Za-z0-9._-]+", "_", stem)
    safe = safe.strip("_") or "dataset"
    return safe


def compute_output_paths(input_path, output_dir=None, subfolder=True, name_override=None):
    """Where a given input's .ome.zarr and .xml will be written. Shared by
    convert() and by the GUI's folder-watcher (which needs to know the exact
    output XML path to decide whether a file's already been resaved), so the
    two never disagree about the layout.

    name_override replaces the name normally derived from input_path itself
    -- used for a numbered-ND2-series folder, where one input folder can
    hold several series and each needs its own output named after the
    series, not the folder."""
    input_path = Path(input_path)
    naming_path = input_path
    if input_path.is_dir() and input_path.name.lower() == "raw":
        # Luxendo sessions keep their actual data in a folder literally
        # named "raw". Naming outputs after that ("raw.ome.zarr") -- and,
        # worse, putting them in a subfolder also called "raw" -- would land
        # right back inside (or shadow) that same raw/ data folder, mixing
        # converted output in with the stack_.../Cam_*.lux.h5 source files.
        # Use the parent (session) folder's name instead.
        naming_path = input_path.parent
    if output_dir:
        base_dir = Path(output_dir)
    elif name_override is not None:
        # Numbered-ND2-series watch folder -- the only current caller that
        # passes name_override (see convert() and _target_output_paths).
        # Output goes INSIDE the watched folder itself here, not beside it:
        # the watched folder's own *parent* is where the optional
        # completion-marker .txt files live (see nd2_completion_marker in
        # convert()), so defaulting output there too would put converted
        # data at the same level the marker files -- and potentially other,
        # unrelated watched folders -- already occupy.
        base_dir = naming_path
    else:
        base_dir = naming_path.parent
    stem = _sanitize_stem(name_override if name_override is not None else naming_path.stem)
    if subfolder:
        base_dir = base_dir / stem
    return base_dir / f"{stem}.ome.zarr", base_dir / f"{stem}.xml"



# --------------------------------------------------------------------------
# Splitting tiles into separate outputs (convert(..., split_tiles=True))
# --------------------------------------------------------------------------
class ConvertResult(tuple):
    """What convert() returns: unpacks exactly like the plain
    (zarr_path, xml_path) tuple it always returned, plus
    .outputs -- every (zarr_path, xml_path) actually written (one pair
    normally; one per tile for a split conversion) -- and .n_tiles (tiles
    in the SOURCE dataset)."""
    def __new__(cls, zarr_path, xml_path, n_tiles=1, outputs=None, manifest_path=None):
        obj = super().__new__(cls, (zarr_path, xml_path))
        obj.outputs = outputs if outputs is not None else [(zarr_path, xml_path)]
        obj.n_tiles = n_tiles
        obj.manifest_path = manifest_path
        return obj


def split_manifest_path(combined_xml_path):
    """Where a split conversion's manifest lives, given the XML path a
    COMBINED conversion of the same input would use (compute_output_paths):
    <name>.tiles.json, right next to it."""
    combined_xml_path = Path(combined_xml_path)
    return combined_xml_path.with_name(f"{combined_xml_path.stem}.tiles.json")


def _register_split_output(manifest_path, n_tiles, tile_index, label, zarr_path, xml_path):
    """Record one tile's output in the manifest BEFORE its data is written,
    so a stopped/crashed split conversion still leaves a record of every
    output it started (for cleanup/resume)."""
    import json
    manifest_path = Path(manifest_path)
    try:
        data = json.loads(manifest_path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        data = {}
    tiles = {t["index"]: t for t in data.get("tiles", [])}
    tiles[tile_index] = {"index": tile_index, "label": label,
                         "zarr": Path(zarr_path).name, "xml": Path(xml_path).name}
    data.update({"n_tiles": n_tiles, "tiles": [tiles[k] for k in sorted(tiles)]})
    data.setdefault("complete", False)
    manifest_path.write_text(json.dumps(data, indent=2), encoding="utf-8")


def read_split_manifest(combined_xml_path):
    """Returns (complete, [(zarr_path, xml_path), ...]) for a split
    conversion whose combined XML would have been `combined_xml_path`, or
    None if there's no manifest (i.e. it wasn't converted split)."""
    import json
    manifest_path = split_manifest_path(combined_xml_path)
    try:
        data = json.loads(manifest_path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    base = manifest_path.parent
    outputs = [(base / t["zarr"], base / t["xml"]) for t in data.get("tiles", [])]
    return bool(data.get("complete")), outputs


def _convert_split_tiles(**kwargs):
    """convert(..., split_tiles=True): one convert(only_tile=k) call per
    tile. Tile count isn't known until the first call has read the
    metadata, so it's taken from that call's result."""
    import json
    stop_event = kwargs.get("stop_event")
    results = []
    k, n_tiles = 0, 1
    while k < n_tiles:
        if stop_event is not None and stop_event.is_set():
            break
        res = convert(only_tile=k, **kwargs)
        n_tiles = res.n_tiles
        results.append(res)
        k += 1
    if results:
        manifest_path = results[0].manifest_path
        stopped = stop_event is not None and stop_event.is_set()
        try:
            data = json.loads(manifest_path.read_text(encoding="utf-8"))
            data["complete"] = (not stopped) and len(results) == n_tiles
            manifest_path.write_text(json.dumps(data, indent=2), encoding="utf-8")
        except (OSError, ValueError):
            pass
        print(f"Split conversion: wrote {len(results)} of {n_tiles} tile(s) as separate datasets"
              f"{' (stopped early)' if stopped else ''}.")
    if not results:
        raise RuntimeError("split conversion stopped before any tile was converted")
    first = results[0]
    return ConvertResult(first[0], first[1], n_tiles=n_tiles,
                          outputs=[(r[0], r[1]) for r in results],
                          manifest_path=first.manifest_path)


# --------------------------------------------------------------------------
# Orchestration
# --------------------------------------------------------------------------
def _view_marker_path(zarr_path, setup_id, t_out):
    """Path to the marker file (base-resolution zarray) that exists on disk
    exactly when a given (setup, timepoint) view has already been written --
    used both by --xml-only (rebuild the XML from what's actually on disk)
    and by append mode (skip re-reading/re-writing views that are already
    there, so re-running conversion on a growing dataset only does work for
    the new timepoints)."""
    return zarr_path / f"setup{setup_id}" / f"timepoint{t_out}" / "0" / ".zarray"


def _view_already_written(zarr_path, setup_id, t_out):
    return _view_marker_path(zarr_path, setup_id, t_out).exists()


def convert(input_path, output_dir=None, pyramid_levels=3, chunk_z=8,
            compressor_name="zstd", compressor_level=3, order_override=None,
            n_c_override=None, n_z_override=None, n_t_override=None,
            pixel_size_override=None, timepoints_spec=None,
            x_range_arg=None, y_range_arg=None, z_range_arg=None, interactive=True,
            workers=1, subfolder=True, stop_event=None, xml_only=False,
            flip_channel_spec=None, flip_tile_spec=None, append_mode=False,
            downsample_xy_factor=1.0, isotropic=False, nd2_series=None, nd2_completion_marker=True,
            split_tiles=False, only_tile=None, roi_units="pixels",
            roi_bigstitcher_downsample=1.0):
    """...(see module docstring for the supported inputs).

    split_tiles: write every tile (CZI scene/mosaic tile, ND2 position,
    Luxendo stack, OME-companion Position folder) as its OWN independent
    .ome.zarr/.xml dataset instead of one combined multi-tile dataset. Each
    output keeps its tile's physical stage position (where known) but can
    no longer be registered/fused against the other tiles in BigStitcher.
    Outputs land next to where the combined dataset would have gone, named
    <name>_<tile label>, plus a small <name>.tiles.json manifest listing
    them (used by the GUI to find every per-tile XML).

    only_tile: internal -- convert just this one tile (0-based, in tile
    order). split_tiles=True is implemented as one only_tile call per tile.

    Returns a ConvertResult: unpacks like the old (zarr_path, xml_path)
    tuple, plus .outputs (every (zarr, xml) written -- one pair normally,
    one per tile when split) and .n_tiles."""
    if split_tiles and only_tile is None:
        if flip_tile_spec:
            raise ValueError("--flip-tile can't be combined with splitting tiles into separate "
                             "outputs (flipping co-locates tiles against each other)")
        call_kwargs = dict(locals())
        for k in ("split_tiles", "only_tile"):
            call_kwargs.pop(k)
        return _convert_split_tiles(**call_kwargs)
    input_path = Path(input_path)
    suffix = input_path.suffix.lower()
    manifest_path = None
    is_luxendo = input_path.is_dir() and (
        _looks_like_luxendo_dir(input_path) or bool(_LUX_STACK_DIR_RE.match(input_path.name)))

    # A numbered-ND2-series folder can hold several series at once (each
    # its own growing dataset) -- nd2_series picks which one, required
    # unless there's only one, or none is ambiguous.
    # An OME-XML companion dataset: an experiment folder of 'Position <N>...'
    # folders (each one a tile), or a single such Position folder -- see
    # inspect_ome_companion.
    is_ome_companion = (not is_luxendo) and _looks_like_ome_companion_dir(input_path)

    is_numbered_nd2_series = False
    nd2_series_name = None
    nd2_files_by_time = None
    marker_missing_timepoints = set()
    if not is_luxendo and not is_ome_companion and input_path.is_dir():
        all_nd2_series = find_numbered_nd2_series(input_path)
        if all_nd2_series:
            is_numbered_nd2_series = True
            if nd2_series is not None:
                if nd2_series not in all_nd2_series:
                    raise ValueError(
                        f"series '{nd2_series}' not found in '{input_path}'. Series found: "
                        f"{', '.join(sorted(all_nd2_series))}")
                nd2_series_name = nd2_series
            elif len(all_nd2_series) == 1:
                nd2_series_name = next(iter(all_nd2_series))
            else:
                raise ValueError(
                    f"'{input_path}' contains {len(all_nd2_series)} numbered-ND2 series -- "
                    f"specify which one with nd2_series=... (--nd2-series on the CLI). "
                    f"Series found: {', '.join(sorted(all_nd2_series))}")
            nd2_files_by_time = all_nd2_series[nd2_series_name]

    stem = (input_path.parent.name if (input_path.is_dir() and input_path.name.lower() == "raw")
            else nd2_series_name if is_numbered_nd2_series else input_path.stem)
    zarr_path, xml_path = compute_output_paths(
        input_path, output_dir, subfolder,
        name_override=nd2_series_name if is_numbered_nd2_series else None)
    sanitized_stem = _sanitize_stem(stem)
    if sanitized_stem != stem:
        print(f"  [note] output name sanitized to '{sanitized_stem}' (from '{stem}') -- "
              f"spaces and other special characters in filenames have been known to crash "
              f"BigStitcher's own Java-side path handling, so our output avoids them "
              f"regardless of what the source file is named.")
    zarr_path.parent.mkdir(parents=True, exist_ok=True)
    start_time = time.perf_counter()

    if is_luxendo:
        raw_dir = find_luxendo_raw_dir(input_path)
        print(f"Reading Luxendo HDF5 metadata from {raw_dir} ...")
        info, lux_setups = inspect_luxendo(raw_dir, pixel_size_override=pixel_size_override)
        read_volume = lambda s, t: read_luxendo_volume(
            s, t, z_range=z_range, y_range=y_range, x_range=x_range)
    elif is_ome_companion:
        print(f"Reading OME companion metadata from {input_path} ...")
        info, companion_runs = inspect_ome_companion(input_path, pixel_size_override=pixel_size_override)

        def _read_companion_view(s_, t_):
            runs = companion_runs.get((s_['tile'], t_, s_['channel']))
            if runs is None:
                raise ValueError(f"no files listed in the companion file for tile {s_['tile']}, "
                                 f"timepoint {t_}, channel {s_['channel']}")
            return read_ome_companion_volume(runs, info, z_range=z_range, y_range=y_range,
                                              x_range=x_range)
        read_volume = _read_companion_view
    elif is_numbered_nd2_series:
        marker_dir = input_path.parent if nd2_completion_marker else None
        marker_digits = _nd2_time_digit_width(nd2_files_by_time)
        n_available, marker_missing_timepoints = _numbered_nd2_available_timepoints(
            nd2_files_by_time.keys(), marker_dir=marker_dir, marker_digits=marker_digits)
        if n_available == 0:
            if nd2_completion_marker and 0 in nd2_files_by_time:
                marker0 = marker_dir / f"{0:0{marker_digits}d}.txt"
                raise ValueError(
                    f"'{nd2_files_by_time[0].name}' exists for series '{nd2_series_name}' but its "
                    f"completion marker ('{marker0}') doesn't yet -- acquisition of timepoint 0 "
                    f"looks like it's still in progress.")
            raise ValueError(f"no Time00000 file found yet for series '{nd2_series_name}' "
                              f"in '{input_path}'.")
        first_file = nd2_files_by_time[0]
        skip_note = (f", skipping {len(marker_missing_timepoints)} timepoint(s) "
                     f"{sorted(marker_missing_timepoints)} that a later timepoint's marker shows "
                     f"are genuinely missing rather than still in progress"
                     if marker_missing_timepoints else "")
        print(f"Reading ND2 metadata from {first_file} (series '{nd2_series_name}', "
              f"{n_available} timepoint(s) available so far"
              f"{', completion markers required' if nd2_completion_marker else ''}{skip_note}) ...")
        info = inspect_nd2(open_nd2(first_file), pixel_size_override=pixel_size_override)
        info.n_t = n_available
        # Each file is its own single timepoint -- read_nd2_volume only
        # indexes a T axis at all when n_t_source > 1, so this makes it
        # correctly treat every file as "just open it and read the one
        # timepoint it has", regardless of what T looked like in
        # inspect_nd2()'s one representative file above.
        info.n_t_source = 1

        def _read_one_numbered_nd2(path_, tile_, channel_):
            f = open_nd2(path_)
            try:
                return read_nd2_volume(f, info, tile_, 0, channel_,
                                        z_range=z_range, y_range=y_range, x_range=x_range)
            finally:
                f.close()
        read_volume = lambda s, t: _read_one_numbered_nd2(nd2_files_by_time[t], s['tile'], s['channel'])
    elif suffix == ".czi":
        print(f"Reading CZI metadata from {input_path} ...")
        czi = open_czi(input_path)
        info = inspect_czi(czi, pixel_size_override=pixel_size_override)
        read_volume = lambda s, t: read_czi_volume(
            czi, info, s['tile'], t, s['channel'], z_range=z_range, y_range=y_range, x_range=x_range)
    elif suffix == ".nd2":
        print(f"Reading ND2 metadata from {input_path} ...")
        nd2file = open_nd2(input_path)
        info = inspect_nd2(nd2file, pixel_size_override=pixel_size_override)
        read_volume = lambda s, t: read_nd2_volume(
            nd2file, info, s['tile'], t, s['channel'], z_range=z_range, y_range=y_range, x_range=x_range)
    elif suffix in (".tif", ".tiff"):
        print(f"Reading TIFF metadata from {input_path} ...")
        info, tf, series, axes_order = inspect_tiff(
            input_path, order_override=order_override, n_c_override=n_c_override,
            n_z_override=n_z_override, n_t_override=n_t_override,
            pixel_size_override=pixel_size_override)
        read_volume = lambda s, t: read_tiff_volume(
            series, axes_order, info, t, s['channel'], z_range=z_range, y_range=y_range, x_range=x_range)
    elif input_path.is_dir():
        raise ValueError(
            f"'{input_path}' is a directory but doesn't look like a Luxendo dataset, an OME "
            f"companion dataset ('Position <N>...' folders with a .ome file), or a "
            f"numbered-ND2-series folder (files named Time#####_<series>[_Seq####].nd2) -- "
            f"expected one of those, or a single .czi/.nd2/.tif/.tiff file.")
    else:
        raise ValueError(f"unsupported input type '{suffix}'; expected .czi, .nd2, .tif, .tiff, "
                          f"or a Luxendo dataset folder")

    print(f"Detected dataset: {info}")
    if is_luxendo:
        print(summarize_luxendo_views(lux_setups, info.n_t))

    if interactive:
        info.voxel_size_um = confirm_pixel_size(info.voxel_size_um, pixel_size_override is not None)
    else:
        print(f"Pixel size (x, y, z) in micrometers: {info.voxel_size_um[0]}  "
              f"{info.voxel_size_um[1]}  {info.voxel_size_um[2]}"
              f"{'  (from --pixel-size)' if pixel_size_override is not None else ''}")

    if roi_units == "bigstitcher" and (x_range_arg or y_range_arg or z_range_arg):
        # Converted HERE, while info.voxel_size_um is still the source file's
        # own pixel size (before XY downsampling/isotropic resampling below
        # rescale it), since crop ranges are always in source coordinates.
        src = bigstitcher_box_to_source_ranges(
            {"x": x_range_arg, "y": y_range_arg, "z": z_range_arg}, info.voxel_size_um,
            roi_bigstitcher_downsample)
        print(f"Crop given as a BigStitcher bounding box (X {x_range_arg}, Y {y_range_arg}, "
              f"Z {z_range_arg}; dataset downsampled {roi_bigstitcher_downsample or 1:g}x) -> "
              f"source pixels/slices X {src['x']}, Y {src['y']}, Z {src['z']}")
        x_range_arg, y_range_arg, z_range_arg = src["x"], src["y"], src["z"]

    if downsample_xy_factor and downsample_xy_factor != 1.0:
        # Applied once, here, to the single source of truth that both the
        # written pixel data (write_view_array, further down) AND the BDV
        # XML's own calibration (build_bdv_xml/write_progress_xml, which
        # read info.voxel_size_um directly) end up using -- so they can
        # never disagree. Getting this wrong is exactly what made
        # downsampled output look stretched in Z before: the data had
        # fewer X/Y pixels, but the XML still declared the original,
        # smaller pixel size, so BigStitcher/Fiji rendered X/Y as
        # physically smaller than they actually are relative to Z.
        vx0, vy0, vz0 = info.voxel_size_um
        info.voxel_size_um = (vx0 * downsample_xy_factor, vy0 * downsample_xy_factor, vz0)
        print(f"Downsampling X/Y by {downsample_xy_factor:g}x -- effective pixel size (x, y, z) "
              f"in micrometers: {info.voxel_size_um[0]:.4g}  {info.voxel_size_um[1]:.4g}  "
              f"{info.voxel_size_um[2]:.4g}")

    info.z_resample_factor = 1.0
    if isotropic:
        # Independent of -- and applied on top of -- any X/Y downsampling
        # above: whatever the X/Y pixel size ends up being at this point
        # (post-downsample, if any) becomes the isotropic target, and Z is
        # resampled (see resample_z) to match it. This is why "2x
        # downsampled" + "isotropic" combine rather than one overriding the
        # other -- the downsample factor sets the target, isotropic just
        # makes Z follow it.
        vx, vy, vz = info.voxel_size_um
        target_xy = (vx + vy) / 2.0
        if target_xy > 0 and vz != target_xy:
            info.z_resample_factor = vz / target_xy
            info.voxel_size_um = (vx, vy, target_xy)
            direction = ("upsampling -- interpolating additional slices" if info.z_resample_factor > 1
                         else "downsampling")
            print(f"Isotropic output: resampling Z from {vz:.4g} to {target_xy:.4g} um spacing "
                  f"({direction}, factor {info.z_resample_factor:.3g}x) to match the X/Y pixel "
                  f"size ...")
        else:
            print("Isotropic output: Z spacing already matches X/Y pixel size -- nothing to do.")

    total_z, total_y, total_x = info.n_z, info.size_y, info.size_x
    if is_luxendo and z_range_arg:
        # Per-tile Z depth can differ on Luxendo systems (adaptive z-stepping),
        # so there's no single global Z size to validate --z-range against here;
        # just pass it through as given and let each per-view read fail loudly
        # (recorded as a missing view, same as any other read error) if it's
        # out of bounds for a particular tile.
        z_range = tuple(z_range_arg)
    else:
        z_range = validate_roi_range("z-range", *z_range_arg, total_z) if z_range_arg else None
    y_range = validate_roi_range("y-range", *y_range_arg, total_y) if y_range_arg else None
    x_range = validate_roi_range("x-range", *x_range_arg, total_x) if x_range_arg else None
    if z_range and not is_luxendo:
        info.n_z = z_range[1] - z_range[0]
    if y_range:
        info.size_y = y_range[1] - y_range[0]
    if x_range:
        info.size_x = x_range[1] - x_range[0]
    if z_range or y_range or x_range:
        print(f"Cropping to Z={z_range or (0, total_z)}  Y={y_range or (0, total_y)}  "
              f"X={x_range or (0, total_x)}  (source pixel coordinates, end exclusive)")
        if is_luxendo:
            # Per-setup declared size (used for the XML) needs to reflect the
            # crop too -- Z especially, since it otherwise varies per tile.
            for s in lux_setups:
                sx, sy, sz = s["size"]
                if x_range:
                    sx = x_range[1] - x_range[0]
                if y_range:
                    sy = y_range[1] - y_range[0]
                if z_range:
                    sz = z_range[1] - z_range[0]
                s["size"] = (sx, sy, sz)

    total_t = info.n_t
    if timepoints_spec:
        timepoints_src = parse_timepoint_selection(timepoints_spec, total_t)
        info.n_t = len(timepoints_src)
        print(f"Resaving {info.n_t} of {total_t} timepoints "
              f"(source indices: {timepoints_src})")
    else:
        timepoints_src = list(range(total_t))

    if is_luxendo:
        setups = lux_setups
    else:
        setups = []
        setup_id = 0
        for tile in range(info.n_tiles):
            for c in range(info.n_c):
                tile_label = (info.tile_names[tile] if getattr(info, "tile_names", None)
                              else f"tile{tile}")
                setups.append({
                    "id": setup_id, "tile": tile, "channel": c,
                    "name": f"{tile_label}_{info.channel_names[c]}",
                })
                setup_id += 1

    n_tiles_total = len(set(s['tile'] for s in setups))
    if only_tile is not None:
        # One tile of a split conversion (see split_tiles): keep only that
        # tile's setups, renumbered so the output looks like an ordinary
        # single-tile dataset (tile 0, setup ids 0..n_c-1). The source tile
        # index is kept separately as 'src_tile' -- readers must still read
        # the ORIGINAL tile from the source file.
        tile_ids = sorted(set(s['tile'] for s in setups))
        if not 0 <= only_tile < len(tile_ids):
            raise ValueError(f"only_tile={only_tile} out of range -- dataset has {len(tile_ids)} tile(s)")
        src_tile = tile_ids[only_tile]
        tile_setups = [dict(s) for s in setups if s['tile'] == src_tile]
        if is_luxendo:
            first = tile_setups[0]
            tile_label = f"stack{first.get('stack', src_tile)}"
            if sum(1 for s in setups if s.get('stack') == first.get('stack')
                   and s['channel'] == first['channel']) > 1:
                tile_label += f"_{first.get('objective', '')}"
        elif getattr(info, "tile_names", None):
            tile_label = info.tile_names[src_tile]
        else:
            tile_label = f"tile{src_tile}"
        tile_label = _sanitize_stem(tile_label)
        for i, s in enumerate(tile_setups):
            s['src_tile'] = s['tile']
            s['tile'] = 0
            s['id'] = i
        setups = tile_setups
        if info.tile_positions_um and src_tile < len(info.tile_positions_um):
            info.tile_positions_um = [info.tile_positions_um[src_tile]]
        else:
            info.tile_positions_um = None
        info.tile_names = [tile_label]
        info.n_tiles = 1
        _orig_read_volume = read_volume
        read_volume = lambda s, t: _orig_read_volume({**s, 'tile': s.get('src_tile', s['tile'])}, t)

        manifest_path = split_manifest_path(xml_path)
        zarr_path = zarr_path.with_name(f"{sanitized_stem}_{tile_label}.ome.zarr")
        xml_path = xml_path.with_name(f"{sanitized_stem}_{tile_label}.xml")
        _register_split_output(manifest_path, n_tiles_total, only_tile, tile_label, zarr_path, xml_path)
        print(f"Tile {only_tile + 1}/{n_tiles_total} ('{tile_label}') -> {xml_path.name}")

    if flip_channel_spec:
        flip_ids = resolve_flip_ids(flip_channel_spec, dict(enumerate(info.channel_names)))
        print(f"Flipping channel(s) {sorted(flip_ids)} "
              f"({[info.channel_names[c] for c in sorted(flip_ids)]}) horizontally (x) "
              f"and co-locating with their tile's reference channel ...")
        apply_axis_flip(setups, flip_ids, axis="channel")

    if flip_tile_spec:
        tile_names = {t: str(t) for t in sorted(set(s['tile'] for s in setups))}
        flip_ids = resolve_flip_ids(flip_tile_spec, tile_names)
        print(f"Flipping tile(s) {sorted(flip_ids)} horizontally (x) and co-locating "
              f"with their channel's reference tile ...")
        apply_axis_flip(setups, flip_ids, axis="tile")

    if xml_only:
        # Don't read or write any pixel data -- just look at what's actually
        # sitting in the zarr store already (e.g. from an earlier full or
        # partial/stopped run) and (re)build the XML to match it exactly.
        print(f"Scanning existing {zarr_path} for what's already written "
              f"(--xml-only: no data will be read or written) ...")
        succeeded = set()
        for s in setups:
            for t_out in range(info.n_t):
                if _view_already_written(zarr_path, s['id'], t_out):
                    succeeded.add((s['id'], t_out))
        all_pairs = {(s['id'], t_out) for s in setups for t_out in range(info.n_t)}
        missing_pairs = all_pairs - succeeded
        print(f"  found {len(succeeded)} of {len(all_pairs)} views already written; "
              f"{len(missing_pairs)} will be recorded as missing views in the XML.")
        kept_setups, dropped_setups, missing_pairs = _exclude_fully_missing_setups(
            setups, missing_pairs, info.n_t)
        if dropped_setups:
            print(f"  [warn] {len(dropped_setups)} setup(s) have NO successful timepoints at all "
                  f"and will be left out of the XML entirely (a setup with zero data makes "
                  f"BigStitcher's OME-Zarr loader abort opening the whole file):")
            for s in dropped_setups:
                print(f"    - setup{s['id']} ({s['name']})")
        print(f"Writing BigStitcher-compatible XML to {xml_path} ...")
        xml_root = build_bdv_xml(info, zarr_path.name, kept_setups,
                                  missing=missing_pairs if missing_pairs else None)
        write_xml(xml_root, xml_path)
        elapsed = time.perf_counter() - start_time
        print("Done (XML only -- no data was read or written).")
        print(f"  XML dataset:  {xml_path}")
        print(f"  Took {_format_duration(elapsed)}")
        return ConvertResult(zarr_path, xml_path, n_tiles=n_tiles_total, manifest_path=manifest_path)

    print(f"Writing OME-Zarr to {zarr_path} ...")
    store = zarr.storage.LocalStore(str(zarr_path))
    zarr_root = zarr.open_group(store=store, mode=("a" if append_mode else "w"), zarr_format=2)

    total = len(setups) * info.n_t
    done = 0
    stopped = False

    # Tracked across both the sequential and parallel paths so we can rewrite
    # the XML the moment every setup for a given timepoint has resolved
    # (written or given up on) -- see write_progress_xml().
    all_pairs = {(s['id'], t_out) for s in setups for t_out in range(info.n_t)}
    timepoint_remaining = {t_out: len(setups) for t_out in range(info.n_t)}
    succeeded = set()

    def _resolve_view(t_out):
        """Call once a view has resolved (succeeded OR failed/cancelled).
        When every setup for this timepoint has resolved, rewrite the XML."""
        timepoint_remaining[t_out] -= 1
        if timepoint_remaining[t_out] == 0:
            write_progress_xml(info, zarr_path, xml_path, setups, all_pairs, succeeded, t_out)

    already_done_pairs = set()
    if append_mode:
        # This is what makes re-running conversion on a still-growing dataset
        # (e.g. a Luxendo acquisition writing new timepoints continuously)
        # cheap and safe: anything already on disk from an earlier run is
        # left completely untouched -- not re-read from the source, not
        # re-written -- so each run only does work for genuinely new (or
        # previously-failed, now-retried) views.
        for s in setups:
            for t_out in range(info.n_t):
                if _view_already_written(zarr_path, s['id'], t_out):
                    already_done_pairs.add((s['id'], t_out))
        if already_done_pairs:
            print(f"Append mode: {len(already_done_pairs)} of {len(all_pairs)} view(s) are "
                  f"already on disk from an earlier run -- skipping those, converting the rest.")
            for setup_id, t_out in already_done_pairs:
                succeeded.add((setup_id, t_out))
                done += 1
                _resolve_view(t_out)

    # Timepoints a later marker has confirmed are genuinely missing (not
    # just still being written) -- see _numbered_nd2_available_timepoints.
    # Recorded straight into `failed` (same bucket a real read error lands
    # in) so they end up as missing views in the XML rather than blocking
    # every timepoint after them. Nothing is attempted for these -- no
    # read, no write -- and since no view ever gets written to disk for
    # them, a later run (once/if the marker shows up) will find them still
    # absent from disk and simply convert them like anything else new.
    failed = []
    if marker_missing_timepoints:
        print(f"  [note] {len(marker_missing_timepoints)} timepoint(s) "
              f"{sorted(marker_missing_timepoints)} have no completion marker even though a "
              f"later timepoint's marker is already present -- treating them as a "
              f"corrupted/dropped timepoint and skipping just those, not the rest. If a "
              f"marker file for one of them shows up later, the next run will fill it in.")
        for t_out in sorted(marker_missing_timepoints):
            for s in setups:
                key = (s['id'], t_out)
                if key in already_done_pairs:
                    continue  # was already written before its marker went missing -- keep it
                done += 1
                failed.append((s['id'], t_out, s['name'], t_out,
                                "completion marker missing for this timepoint -- skipped"))
                _resolve_view(t_out)

    if workers <= 1:
        # Sequential path (default): single process, but let blosc itself use
        # several internal compression threads since nothing else is competing
        # for cores. Loop timepoint-major (not setup-major) so each timepoint
        # actually finishes soon after it starts, instead of only resolving
        # near the very end -- that's what makes the progressive XML rewrite
        # (see _resolve_view / write_progress_xml) actually useful.
        numcodecs.blosc.set_nthreads(min(4, max(1, os.cpu_count() or 1)))
        for t_out, t_src in enumerate(timepoints_src):
            for s in setups:
                if stop_event is not None and stop_event.is_set():
                    stopped = True
                    break
                if (s['id'], t_out) in already_done_pairs or t_out in marker_missing_timepoints:
                    continue
                try:
                    volume = read_volume(s, t_src)
                    write_view_array(zarr_root, s['id'], t_out, volume, info.voxel_size_um,
                                      pyramid_levels, chunk_z, compressor_name, compressor_level,
                                      downsample_xy_factor=downsample_xy_factor,
                                      z_resample_factor=getattr(info, 'z_resample_factor', 1.0))
                except Exception as exc:
                    done += 1
                    failed.append((s['id'], t_out, s['name'], t_src, str(exc)))
                    print(f"  [{done}/{total}] FAILED setup{s['id']} ({s['name']}) "
                          f"timepoint{t_out} (source t={t_src}): {exc}  -- skipping, continuing "
                          f"with the rest", flush=True)
                    _resolve_view(t_out)
                    continue
                done += 1
                succeeded.add((s['id'], t_out))
                print(f"  [{done}/{total}] wrote setup{s['id']} ({s['name']}) "
                      f"timepoint{t_out} (source t={t_src})  shape={volume.shape}", flush=True)
                _resolve_view(t_out)
            if stopped:
                break
        if stopped:
            print(f"  Stopped by user after {done}/{total} views -- finishing up with what's done so far.")
            already_failed = {(f[0], f[1]) for f in failed}
            for s in setups:
                for t_out, t_src in enumerate(timepoints_src):
                    key = (s['id'], t_out)
                    if key not in succeeded and key not in already_failed:
                        failed.append((s['id'], t_out, s['name'], t_src, "cancelled by user"))
    else:
        # Parallel path: one process per worker, each handling whole
        # (tile, channel, timepoint) views independently -- this is the part
        # that actually costs CPU time (CZI decompression, downsampling,
        # zarr/blosc compression), so this is what uses multiple cores.
        from concurrent.futures import ProcessPoolExecutor, as_completed
        if os.name == "nt" and workers > 61:
            # Windows' ProcessPoolExecutor waits on the worker processes via
            # WaitForMultipleObjects, which tops out at 64 handles -- minus a
            # few concurrent.futures reserves for its own bookkeeping, that's
            # a hard ceiling of 61. Above that it raises "ValueError:
            # max_workers must be <= 61" before doing any work at all, no
            # matter how many CPU cores or views are actually available (this
            # is a Python/OS limit, not something tunable). The GUI's workers
            # spinbox goes up to 64 and a single-file batch hands the whole
            # total straight through as this file's per-file worker count, so
            # clamp here rather than let a legal-looking spinbox value blow up
            # the conversion.
            print(f"  [note] requested {workers} worker processes, but Windows caps "
                  f"ProcessPoolExecutor at 61 -- using 61 instead.")
            workers = 61
        if is_luxendo:
            # No shared file handle to init in each worker -- every (setup,
            # timepoint) is just its own Cam_*.lux.h5 file, opened directly
            # inside the task. So the setup dict (with its lux_files map)
            # rides along in the job tuple instead of living in worker state.
            jobs = [
                (s['id'], s.get('src_tile', s['tile']), s['channel'], t_src, t_out, info, z_range, y_range, x_range,
                 str(zarr_path), pyramid_levels, chunk_z, compressor_name, compressor_level,
                 downsample_xy_factor, s['name'], s)
                for s in setups
                for t_out, t_src in enumerate(timepoints_src)
                if (s['id'], t_out) not in already_done_pairs
            ]
        elif is_ome_companion:
            # Same idea as Luxendo -- every view is its own plain TIFF file(s);
            # its plane runs from the companion file ride along in the job.
            jobs = [
                (s['id'], s.get('src_tile', s['tile']), s['channel'], t_src, t_out, info, z_range, y_range, x_range,
                 str(zarr_path), pyramid_levels, chunk_z, compressor_name, compressor_level,
                 downsample_xy_factor, s['name'],
                 companion_runs.get((s.get('src_tile', s['tile']), t_src, s['channel'])))
                for s in setups
                for t_out, t_src in enumerate(timepoints_src)
                if (s['id'], t_out) not in already_done_pairs
            ]
        elif is_numbered_nd2_series:
            # Same idea as Luxendo above -- every timepoint is its own
            # separate .nd2 file, so there's no single shared file handle to
            # init per worker either. The file path for each timepoint rides
            # along in the job tuple instead.
            jobs = [
                (s['id'], s.get('src_tile', s['tile']), s['channel'], t_src, t_out, info, z_range, y_range, x_range,
                 str(zarr_path), pyramid_levels, chunk_z, compressor_name, compressor_level,
                 downsample_xy_factor, s['name'], nd2_files_by_time[t_src])
                for s in setups
                for t_out, t_src in enumerate(timepoints_src)
                if (s['id'], t_out) not in already_done_pairs
                and t_out not in marker_missing_timepoints
            ]
        else:
            jobs = [
                (s['id'], s.get('src_tile', s['tile']), s['channel'], t_src, t_out, info, z_range, y_range, x_range,
                 str(zarr_path), pyramid_levels, chunk_z, compressor_name, compressor_level,
                 downsample_xy_factor, s['name'])
                for s in setups
                for t_out, t_src in enumerate(timepoints_src)
                if (s['id'], t_out) not in already_done_pairs
            ]
        print(f"Using {workers} worker processes for {len(jobs)} views ...")
        if is_luxendo:
            # Nothing to set up per worker -- every (setup, timepoint) is just
            # its own Cam_*.lux.h5 file, opened and closed directly in the task.
            init_fn, init_args, task_fn = _init_worker_noop, (), _task_luxendo
        elif is_ome_companion:
            init_fn, init_args, task_fn = _init_worker_noop, (), _task_ome_companion
        elif is_numbered_nd2_series:
            # Likewise -- every (setup, timepoint) opens and closes its own
            # .nd2 file directly in the task.
            init_fn, init_args, task_fn = _init_worker_noop, (), _task_numbered_nd2
        elif suffix in (".tif", ".tiff"):
            print(f"  [note] each worker process loads its own copy of the TIFF into RAM; "
                  f"for a very large single TIFF, prefer --workers 1")
            init_fn, init_args, task_fn = _init_worker_tiff, (str(input_path), axes_order), _task_tiff
        elif suffix == ".nd2":
            init_fn, init_args, task_fn = _init_worker_nd2, (str(input_path),), _task_nd2
        else:
            init_fn, init_args, task_fn = _init_worker_czi, (str(input_path),), _task_czi

        failed = []
        job_by_future = {}
        executor = ProcessPoolExecutor(max_workers=workers, initializer=init_fn, initargs=init_args)
        try:
            futures = []
            for job in jobs:
                fut = executor.submit(task_fn, job)
                job_by_future[fut] = job
                futures.append(fut)
            pending = set(futures)
            for fut in as_completed(futures):
                pending.discard(fut)
                job = job_by_future[fut]
                setup_id_j, _tile_j, _c_j, t_src_j, t_out_j, _info_j = job[0], job[1], job[2], job[3], job[4], job[5]
                setup_name_j = job[14]
                try:
                    setup_id, t_out, setup_name, shape, t_src = fut.result()
                except Exception as exc:
                    done += 1
                    failed.append((setup_id_j, t_out_j, setup_name_j, t_src_j, str(exc)))
                    print(f"  [{done}/{total}] FAILED setup{setup_id_j} ({setup_name_j}) "
                          f"timepoint{t_out_j} (source t={t_src_j}): {exc}  -- skipping, "
                          f"continuing with the rest", flush=True)
                    _resolve_view(t_out_j)
                    continue
                done += 1
                succeeded.add((setup_id, t_out))
                print(f"  [{done}/{total}] wrote setup{setup_id} ({setup_name}) "
                      f"timepoint{t_out} (source t={t_src})  shape={shape}", flush=True)
                _resolve_view(t_out)

                if stop_event is not None and stop_event.is_set():
                    stopped = True
                    break

            if stopped:
                # cancel whatever hasn't actually started yet; anything already
                # running in a worker process will still finish that one view
                cancelled_count = sum(1 for f in pending if f.cancel())
                still_running = [f for f in pending if not f.cancelled()]
                print(f"  Stopped by user after {done}/{total} views -- cancelled "
                      f"{cancelled_count} not-yet-started views; waiting for "
                      f"{len(still_running)} already in progress to finish their current view ...")
                for fut in list(pending):
                    job = job_by_future[fut]
                    setup_id_j, t_out_j, t_src_j = job[0], job[4], job[3]
                    setup_name_j = job[14]
                    if fut.cancelled():
                        failed.append((setup_id_j, t_out_j, setup_name_j, t_src_j, "cancelled by user"))
                        continue
                    try:
                        setup_id, t_out, setup_name, shape, t_src = fut.result()
                    except Exception:
                        failed.append((setup_id_j, t_out_j, setup_name_j, t_src_j, "cancelled by user"))
                        continue
                    done += 1
                    print(f"  [{done}/{total}] wrote setup{setup_id} ({setup_name}) "
                          f"timepoint{t_out} (source t={t_src})  shape={shape} "
                          f"(finished after stop was requested)", flush=True)
        finally:
            executor.shutdown(wait=True, cancel_futures=True)

    if failed:
        print(f"\n  [warn] {len(failed)} of {total} view(s) could not be read/written and were "
              f"skipped (recorded as missing views in the XML so BigStitcher won't choke on them):")
        for setup_id, t_out, setup_name, t_src, err in failed:
            print(f"    - setup{setup_id} ({setup_name}) timepoint{t_out} (source t={t_src}): {err}")

    missing_final = {(f[0], f[1]) for f in failed}
    kept_setups, dropped_setups, missing_final = _exclude_fully_missing_setups(
        setups, missing_final, info.n_t)
    if dropped_setups:
        print(f"\n  [warn] {len(dropped_setups)} setup(s) have NO successful timepoints at all "
              f"and will be left out of the XML entirely (a setup with zero data makes "
              f"BigStitcher's OME-Zarr loader abort opening the whole file):")
        for s in dropped_setups:
            print(f"    - setup{s['id']} ({s['name']})")

    print(f"Writing BigStitcher-compatible XML to {xml_path} ...")
    xml_root = build_bdv_xml(info, zarr_path.name, kept_setups,
                              missing=missing_final if missing_final else None)
    write_xml(xml_root, xml_path)

    elapsed = time.perf_counter() - start_time
    print("Done.")
    print(f"  Zarr dataset: {zarr_path}")
    print(f"  XML dataset:  {xml_path}")
    print(f"  Took {_format_duration(elapsed)}")
    print("  Open the .xml directly in Fiji (drag & drop, or BigStitcher > "
          "Load/Save Multi-View Dataset) to continue with registration/fusion.")
    return ConvertResult(zarr_path, xml_path, n_tiles=n_tiles_total, manifest_path=manifest_path)


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("input", nargs="?", default=None,
                    help="path to .czi file, .nd2 file, a single .tif/.tiff file, or a Luxendo "
                                  "dataset folder (the session root containing 'raw/', the "
                                  "'raw/' folder itself, or one 'stack_..._channel_..._obj_...' "
                                  "subfolder), or an OME companion experiment folder ('Position "
                                  "<N>...' subfolders with a .ome file each) or one such Position "
                                  "folder. Not needed when using --modify-xml.")
    p.add_argument("-o", "--output-dir", default=None,
                    help="directory to write <name>.ome.zarr and <name>.xml into "
                         "(default: same directory as input)")
    p.add_argument("--pixel-size", nargs=3, type=float, metavar=("X_UM", "Y_UM", "Z_UM"),
                    default=None, help="override voxel size in micrometers "
                                        "(otherwise read from file metadata)")
    p.add_argument("--pyramid-levels", type=int, default=3,
                    help="number of resolution levels to write per view, including "
                         "full resolution (default: 3). Use 1 to disable the pyramid.")
    p.add_argument("--chunk-z", type=int, default=8,
                    help="chunk size along Z (default: 8)")
    p.add_argument("--compressor", default="zstd", choices=["zstd", "lz4", "blosclz", "zlib"],
                    help="blosc compressor codec (default: zstd)")
    p.add_argument("--compression-level", type=int, default=3,
                    help="blosc compression level 0-9 (default: 3)")
    p.add_argument("--downsample-xy", type=float, default=1.0, metavar="FACTOR",
                    help="downsample each view in X/Y by this factor before writing (e.g. 2, "
                         "4, 6, 8, or a fractional value like 6.25). Z is left alone. The "
                         "written pixel size is scaled up to match, so physical calibration "
                         "stays correct. Whole-number factors need no extra dependency; "
                         "fractional factors need 'scipy' (pip install scipy). Default: 1 "
                         "(no downsampling).")
    p.add_argument("--isotropic", action="store_true",
                    help="resample Z so the written voxels are cubic (Z spacing matches the "
                         "final X/Y pixel size -- i.e. after --downsample-xy, if given). "
                         "Combines with --downsample-xy: e.g. --downsample-xy 2 --isotropic "
                         "downsamples X/Y by 2x first, then resamples Z to match that. "
                         "Needs 'scipy' (pip install scipy).")
    p.add_argument("--roi-bigstitcher", type=float, default=None, metavar="DOWNSAMPLE",
                    help="treat --x-range/--y-range/--z-range as a BigStitcher bounding box "
                         "(read from the dataset written by this converter) instead of source "
                         "pixels, and convert them per file using its own pixel size. The value "
                         "is the XY downsampling that BigStitcher dataset was converted with "
                         "(1 if none).")
    p.add_argument("--split-tiles", action="store_true",
                    help="write every tile (CZI scene/tile, ND2 position, Luxendo stack, OME "
                         "companion 'Position N' folder) as its own separate .ome.zarr/.xml "
                         "dataset instead of one combined multi-tile dataset. Tiles can then no "
                         "longer be stitched against each other in BigStitcher.")
    p.add_argument("--nd2-series", default=None, metavar="NAME",
                    help="for a numbered-ND2-series folder (files named "
                         "Time#####_<series>[_Seq####].nd2) containing more than one series, "
                         "which one to convert. Not needed if the folder only has one, or if "
                         "you omit it and let this tool convert every series it finds.")
    p.add_argument("--nd2-no-completion-marker", action="store_true",
                    help="for a numbered-ND2-series folder, don't require a completion-marker "
                         "file (\"{parent folder of the watched folder}/{t:05d}.txt\", e.g. "
                         "'00000.txt' for timepoint 0) before treating a timepoint as available "
                         "-- by default (i.e. without this flag), a timepoint's .nd2 file(s) "
                         "existing isn't enough on its own; some acquisition tools pre-allocate "
                         "each .nd2 file at its final size immediately, so file existence/size "
                         "doesn't reliably mean that timepoint has actually finished being "
                         "written across every position.")
    # TIFF-only overrides, for files with no usable axis metadata
    p.add_argument("--order", default=None,
                    help="TIFF axis order override, e.g. TZCYX (only needed if the "
                         "TIFF has no ImageJ/OME axis metadata)")
    p.add_argument("--channels", type=int, default=None, help="TIFF: number of channels")
    p.add_argument("--slices", type=int, default=None, help="TIFF: number of Z slices")
    p.add_argument("--frames", type=int, default=None, help="TIFF: number of timepoints")
    p.add_argument("--timepoints", default=None, metavar="SPEC",
                    help="only resave a subset of timepoints, e.g. '0-9' (first ten), "
                         "'20-40:2' (every 2nd from 20 to 40), or '0-4,10,20-24' "
                         "(combination). Default: all timepoints. Selected timepoints "
                         "are renumbered starting at 0 in the output.")
    p.add_argument("--x-range", type=int, nargs=2, default=None, metavar=("START", "END"),
                    help="crop to X pixels [START, END) in source pixel coordinates "
                         "(END exclusive). Default: full width.")
    p.add_argument("--y-range", type=int, nargs=2, default=None, metavar=("START", "END"),
                    help="crop to Y pixels [START, END) in source pixel coordinates "
                         "(END exclusive). Default: full height.")
    p.add_argument("--z-range", type=int, nargs=2, default=None, metavar=("START", "END"),
                    help="crop to Z planes [START, END) in source pixel coordinates "
                         "(END exclusive). Default: full stack. For CZI input, only the "
                         "requested planes are read from disk.")
    p.add_argument("-y", "--yes", action="store_true",
                    help="don't prompt to confirm/edit the detected pixel size "
                         "(for unattended/batch runs); the detected or --pixel-size "
                         "value is used as-is")
    p.add_argument("--workers", type=int, default=1,
                    help="number of views (channel/tile/timepoint) to process in "
                         "parallel using separate processes (default: 1, sequential). "
                         "Set this to make use of multiple cores on a powerful machine.")
    p.add_argument("--no-subfolder", action="store_true",
                    help="write <name>.ome.zarr and <name>.xml directly into the output "
                         "directory instead of the default: their own <name>/ subfolder "
                         "(handy when watching a folder, so each resave's zarr+xml stay "
                         "grouped together instead of piling up flat in one directory).")
    p.add_argument("--xml-only", action="store_true",
                    help="don't read or write any pixel data -- just scan whatever's "
                         "already in the .ome.zarr (e.g. from an earlier full or "
                         "stopped/partial run) and (re)write the .xml to match it exactly. "
                         "Useful for regenerating a lost/stale XML, or getting an XML for "
                         "a run you stopped early, without redoing the conversion.")
    p.add_argument("--append", action="store_true",
                    help="incremental mode for a dataset that keeps growing (e.g. a Luxendo "
                         "acquisition that's still writing new timepoints): open the existing "
                         ".ome.zarr without wiping it, skip any (setup, timepoint) view that's "
                         "already written on disk, and only read+write what's new -- then "
                         "rewrite the .xml with the current (larger) timepoint count. Safe to "
                         "re-run repeatedly on the same still-growing input; without this flag, "
                         "every run overwrites the whole .ome.zarr from scratch.")
    p.add_argument("--modify-xml", metavar="XML_PATH", default=None,
                    help="don't convert from source data at all -- just add/update a flip "
                         "transform directly inside an existing BigStitcher XML (e.g. one "
                         "produced by an earlier run of this script, with or without a flip "
                         "already applied). Channel/tile ids+names and image size are read "
                         "straight from the XML's own <ViewSetups>. Requires --flip-channel or "
                         "--flip-tile. Safe to re-run -- it replaces, not duplicates, any "
                         "flip/translation entries from an earlier run for the same target(s).")
    p.add_argument("--output-xml", metavar="PATH", default=None,
                    help="with --modify-xml: where to write the updated XML (default: "
                         "overwrite the --modify-xml file in place)")
    p.add_argument("--flip-channel", default=None, metavar="SPEC",
                    help="mirror the given channel(s) horizontally (x) and align them on top "
                         "of their tile's reference (non-flipped) channel, instead of wherever "
                         "their own metadata places them. For dual-camera systems where one "
                         "camera's image comes out mirrored relative to the other (e.g. two "
                         "optical paths off a beamsplitter with a different number of fold "
                         "mirrors) even though both cameras see the same field of view. SPEC "
                         "is a comma-separated list of BigStitcher channel ids and/or "
                         "case-insensitive channel-name substrings, e.g. '1', 'camshort', or "
                         "'1,camshort'. Applies to every tile and every timepoint of that "
                         "channel. Mutually exclusive with --flip-tile -- use whichever axis "
                         "your dataset actually encodes the mirrored camera as. Run once "
                         "without this flag (or with --xml-only after an earlier run) to see "
                         "the channel names/ids in the printed dataset summary first.")
    p.add_argument("--flip-tile", default=None, metavar="SPEC",
                    help="same as --flip-channel, but for the 'tile' axis instead of "
                         "'channel' -- use this if your dataset instead encodes the mirrored "
                         "camera as a separate tile (rather than channel) sharing the same "
                         "channel index as its reference. Mutually exclusive with "
                         "--flip-channel.")
    return p.parse_args()


def main():
    args = parse_args()

    if args.flip_channel and args.flip_tile:
        print("error: --flip-channel and --flip-tile are mutually exclusive -- "
              "pick whichever axis your dataset actually encodes the mirrored camera as",
              file=sys.stderr)
        sys.exit(1)

    if args.modify_xml:
        if not args.flip_channel and not args.flip_tile:
            print("error: --modify-xml requires --flip-channel or --flip-tile", file=sys.stderr)
            sys.exit(1)
        axis, spec = ("channel", args.flip_channel) if args.flip_channel else ("tile", args.flip_tile)
        out_path, n_updated = flip_existing_xml(
            args.modify_xml, spec, axis=axis, output_path=args.output_xml)
        print(f"Updated {n_updated} view registration(s) (all timepoints) in {out_path}")
        print("Reload this .xml in Fiji/BigStitcher (Load/Save Multi-View Dataset, or "
              "drag & drop) to see the change -- no need to redo the conversion.")
        return

    if args.input is None:
        print("error: input is required (unless using --modify-xml)", file=sys.stderr)
        sys.exit(1)

    pixel_size = tuple(args.pixel_size) if args.pixel_size else None
    convert_kwargs = dict(
        output_dir=args.output_dir,
        pyramid_levels=args.pyramid_levels, chunk_z=args.chunk_z,
        compressor_name=args.compressor, compressor_level=args.compression_level,
        order_override=args.order, n_c_override=args.channels,
        n_z_override=args.slices, n_t_override=args.frames,
        pixel_size_override=pixel_size, timepoints_spec=args.timepoints,
        x_range_arg=args.x_range, y_range_arg=args.y_range, z_range_arg=args.z_range,
        interactive=not args.yes, workers=args.workers, subfolder=not args.no_subfolder,
        xml_only=args.xml_only, flip_channel_spec=args.flip_channel,
        flip_tile_spec=args.flip_tile, append_mode=args.append,
        downsample_xy_factor=args.downsample_xy,
        isotropic=args.isotropic, split_tiles=args.split_tiles,
        roi_units="bigstitcher" if args.roi_bigstitcher is not None else "pixels",
        roi_bigstitcher_downsample=args.roi_bigstitcher or 1.0,
        nd2_completion_marker=not args.nd2_no_completion_marker,
    )

    input_path = Path(args.input)
    all_nd2_series = (find_numbered_nd2_series(input_path)
                       if input_path.is_dir() and not _looks_like_luxendo_dir(input_path)
                       and not _LUX_STACK_DIR_RE.match(input_path.name) else {})
    if args.nd2_series is None and len(all_nd2_series) > 1:
        # Plain CLI convenience: convert() itself requires --nd2-series to
        # be given when a folder is ambiguous (see convert()'s docstring/
        # error message) -- here, with nothing specified, just convert
        # every series found rather than making the user run this once per
        # series by hand.
        print(f"'{args.input}' contains {len(all_nd2_series)} numbered-ND2 series -- "
              f"converting all of them: {', '.join(sorted(all_nd2_series))}")
        for series_name in sorted(all_nd2_series):
            print(f"\n=== Series '{series_name}' ===")
            convert(args.input, nd2_series=series_name, **convert_kwargs)
    else:
        convert(args.input, nd2_series=args.nd2_series, **convert_kwargs)


if __name__ == "__main__":
    main()
