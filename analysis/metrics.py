"""Shared geometry and symmetric nearest-neighbor scores for both modalities."""
import json
import math
import xml.etree.ElementTree as ET
import numpy as np
from PIL import Image
from scipy.spatial import cKDTree

def centers(path):
    data = json.loads(path.read_text(encoding='utf-8-sig'))
    features = data if isinstance(data, list) else data['features']
    points = []
    for f in features:
        prop = f.get('properties', {})
        kind = prop.get('object_type', prop.get('objectType', f.get('id')))
        if kind not in ('cell', 'PathCellObject'):
            continue
        g = f['geometry']
        if g['type'] != 'Polygon' or len(g['coordinates']) != 1:
            raise ValueError('Unsupported cell polygon structure')
        v = np.asarray(g['coordinates'][0], dtype=float)[:, :2]
        # Shift the origin for numerical stability of the polygon area formula.
        w = v - v[0]
        n = np.roll(w, -1, axis=0)
        cross = w[:, 0]*n[:, 1] - n[:, 0]*w[:, 1]
        if not np.isfinite(cross).all() or abs(cross.sum()) < 1e-9:
            raise ValueError('Nonfinite or degenerate cell polygon')
        points.append(v[0] + ((w+n)*cross[:, None]).sum(axis=0)/(3*cross.sum()))
    if not points:
        raise ValueError('No cell polygons')
    return np.asarray(points)

def score(a, b):
    for pts in (a,b):
        if pts.ndim != 2 or pts.shape[1] != 2 or not len(pts) or not np.isfinite(pts).all():
            raise ValueError('Need two nonempty finite arrays of XY points')
    ab = cKDTree(b).query(a)[0]
    ba = cKDTree(a).query(b)[0]
    mse = (ab@ab + ba@ba)/(len(a)+len(b))
    if not math.isfinite(mse):
        raise ValueError('Distance overflow. Verify coordinate units and scale.')
    return mse

def spacing(path):
    with Image.open(path) as im:
        px = ET.fromstring(im.tag_v2[270]).find('.//{*}Pixels').attrib
    for axis in 'XY':
        if px.get(f'PhysicalSize{axis}Unit', 'µm').replace('Â','') not in ('µm','μm','um'):
            raise ValueError('Expected micrometer OME calibration')
    sizes = np.array([float(px['PhysicalSizeX']), float(px['PhysicalSizeY'])])
    if not np.all(np.isfinite(sizes) & (sizes>0)):
        raise ValueError('Invalid output spacing')
    return sizes


QC_FIELDS = ['before_rms_um','delta_um','flag','sparse']


def add_options(parser):
    parser.add_argument('--flag-um', type=float, default=2.0, help='Flag increases strictly above this many micrometers')
    parser.add_argument('--min-cells', type=int, default=500, help='Label a pair sparse below this count on either side')


def check_options(threshold, minimum):
    if threshold < 0 or not math.isfinite(threshold) or minimum < 0:
        raise ValueError('Thresholds must be finite and nonnegative')


def enrich(row, threshold=2., minimum=500):
    check_options(threshold,minimum)
    if row['status'] in ('paired','post_only'):
        keys = ('n_he','n_ihc') if 'n_he' in row else ('n_immune','n_dc')
        row['sparse'] = min(row[key] for key in keys) < minimum
    if row['status']=='paired':
        row['before_rms_um'] = math.sqrt(row['before_um2'])
        row['delta_um'] = float(row['after_rms_um']) - row['before_rms_um']
        row['flag'] = row['delta_um'] > threshold
    return row


def positive(value):
    value = float(value)
    if value <= 0 or not math.isfinite(value):
        raise ValueError('Expected positive pixel spacing')
    return value
