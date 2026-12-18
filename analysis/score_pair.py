"""Evaluate a LUMINA pixel transform using polygons or VectraTools pixel tables."""
import argparse
import csv
import json
from pathlib import Path
import sys
import numpy as np

if __package__:
    from .metrics import centers, score, add_options, check_options, positive
else:
    from metrics import centers, score, add_options, check_options, positive

XY = ('center:geometric:x','center:geometric:y')
MAPPED = ('lumina:reference:x','lumina:reference:y')


def read_points(path):
    if path.suffix.lower() != '.tsv':
        return centers(path), None
    with path.open(encoding='utf-8-sig', newline='') as src:
        reader = csv.DictReader(src,delimiter='\t')
        if not set(XY).issubset(reader.fieldnames or []):
            raise ValueError(f'Require columns {XY}')
        rows = list(reader)
    points = np.array([[float(row[k]) for k in XY] for row in rows])
    if not len(points) or not np.isfinite(points).all():
        raise ValueError('Missing or invalid coordinates')
    return points, rows


def write_mapped(path, rows, query, mapped):
    if rows is None:
        rows = [dict(zip(XY, point)) for point in query]
    if any(k in rows[0] for k in MAPPED):
        raise ValueError('Output coordinate columns already present')
    path.parent.mkdir(parents=True,exist_ok=True)
    with path.open('x',encoding='utf-8',newline='') as out:
        writer=csv.DictWriter(out,fieldnames=[*rows[0],*MAPPED],delimiter='\t')
        writer.writeheader()
        for row, point in zip(rows,mapped):
            writer.writerow({**row,**dict(zip(MAPPED,point))})


def transform(query,matrix):
    if (matrix.shape != (3,3) or not np.isfinite(matrix).all()
            or not np.allclose(matrix[2],[0,0,1]) or np.linalg.matrix_rank(matrix)<3):
        raise ValueError('Invalid affine matrix')
    return query @ matrix[:2,:2].T + matrix[:2,2]


def evaluate(reference,query,matrix,pixel_um,threshold=2.,minimum=500):
    check_options(threshold,minimum)
    pixel_um=positive(pixel_um)
    mapped=transform(query,matrix)
    before,after=[float(np.sqrt(score(reference*pixel_um,x*pixel_um))) for x in (query,mapped)]
    return dict(n_reference=len(reference),n_query=len(query),before_rms_um=before,
                after_rms_um=after,delta_um=after-before,flag=after-before>threshold,
                sparse=min(len(reference),len(query))<minimum)


def read_matrix(settings):
    if (settings.get('units')!='pixels' or settings.get('direction')!='query-to-reference'
            or settings.get('origin')!='zero-based pixel centers'):
        raise ValueError('Expected a moving-to-reference pixel map from LUMINA Viewer')
    return np.asarray(settings['matrix'],dtype=float)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('reference',type=Path)
    p.add_argument('query',type=Path)
    p.add_argument('transform',type=Path)
    p.add_argument('--pixel-um',type=float,required=True)
    p.add_argument('--mapped-tsv',type=Path,help='Write original and mapped moving centroids')
    add_options(p)
    args=p.parse_args()
    settings=json.loads(args.transform.read_text(encoding='utf-8'))
    matrix=read_matrix(settings)
    print('Confirm image grids:',settings['barcode:query'],'->',settings['barcode:reference'],file=sys.stderr)
    ref,_=read_points(args.reference)
    query,rows=read_points(args.query)
    result=evaluate(ref,query,matrix,args.pixel_um,args.flag_um,args.min_cells)
    if args.mapped_tsv:
        write_mapped(args.mapped_tsv,rows,query,transform(query,matrix))
    print(json.dumps(result,indent=2))


if __name__=='__main__':
    main()
