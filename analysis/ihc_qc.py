"""Score IHC core folders using cell polygon centroids. See docs/METHODS.md."""
import argparse
import csv
import json
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np
import yaml

if __package__:
    from .metrics import centers, spacing, score, positive, enrich, QC_FIELDS, add_options, check_options
else:
    from metrics import centers, spacing, score, positive, enrich, QC_FIELDS, add_options, check_options


MARKERS = ('cd8', 'ctnnb1', 'p38', 'phos_p38')

def raw_source(config, marker, core):
    shapes = config['attachment_shapes'][marker+'_gjson']
    raw = shapes['shape_files']
    if isinstance(raw,list):
        raw, = raw
    p = Path(raw)
    candidates = [base/'core_gjson'/p.name for base in (core.parent, core.parent.parent)] + [p]
    return next((q for q in candidates if q.is_file()), None), positive(shapes['image_res'])

def expected_markers(core):
    meta = core/'lumina_run.json'
    if not meta.exists():
        return MARKERS
    record = json.loads(meta.read_text())
    names = record['moving']
    if record['mode']!='ihc' or not names or not set(names).issubset(MARKERS):
        raise ValueError('Expected IHC registration metadata')
    return names


def measure(core):
    prefix = core/core.name
    files = lambda suffix: Path(str(prefix)+suffix)
    ref_spacing = spacing(files('-he_registered.ome.tiff'))
    ref = centers(files('-he_gjson-he-registered.geojson')) * ref_spacing
    configs = [yaml.safe_load(p.read_text()) for p in sorted(core.glob('*configuration-setup.yaml'))]
    for marker in expected_markers(core):
        row = dict(core=core.name, marker=marker, n_he=len(ref))
        try:
            moving = centers(files(f'-{marker}_gjson-{marker}_to_he-transformed_shapes.geojson'))
            mov_spacing = spacing(files(f'-{marker}_to_he_registered.ome.tiff'))
            if not np.allclose(ref_spacing, mov_spacing):
                raise ValueError('Reference and registered output spacing differ')
            after = score(ref, moving*mov_spacing)
            row.update(n_ihc=len(moving), after_um2=after, after_rms_um=np.sqrt(after), status='post_only')
            config = next((c for c in reversed(configs) if marker+'_gjson' in (c.get('attachment_shapes') or {})), None)
            if config:
                paths = config.get('reg_paths') or {}
                if paths and not any((p['src_modality_name'],p['tgt_modality_name']) == (marker,'he')
                                     for p in paths.values()):
                    raise ValueError('Unexpected IHC registration direction')
                raw_he, he_res = raw_source(config,'he',core)
                raw_ihc, ihc_res = raw_source(config,marker,core)
                if raw_he and raw_ihc:
                    a,b = centers(raw_he),centers(raw_ihc)
                    if len(a)!=len(ref) or len(b)!=len(moving):
                        raise ValueError('Input and exported cell counts differ')
                    before = score(a*he_res,b*ihc_res)
                    row.update(before_um2=before, reduction_um2=before-after, status='paired')
            if row['status']=='post_only':
                row['detail']='Missing original cell pair or configuration'
        except (OSError, ValueError, KeyError, TypeError, ET.ParseError, yaml.YAMLError, IndexError, AttributeError) as e:
            row.update(status='error', detail=str(e))
        yield row

def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('root',type=Path)
    cli.add_argument('csv',type=Path)
    cli.add_argument('--complete-only',action='store_true',help='Require all four registered IHC TIFFs')
    add_options(cli)
    cli.add_argument('--core', help='Select an exact core folder name')
    args = cli.parse_args()
    check_options(args.flag_um,args.min_cells)
    headers='core marker n_he n_ihc before_um2 after_um2 reduction_um2 after_rms_um status detail'.split()+QC_FIELDS
    cores=sorted({p.parent for p in args.root.rglob('*-he_registered.ome.tiff')})
    if args.core:
        cores=[c for c in cores if c.name==args.core]
    if args.complete_only:
        cores=[c for c in cores if all((c/f'{c.name}-{m}_to_he_registered.ome.tiff').is_file() for m in MARKERS)]
    if not cores:
        cli.error('No matching H&E core folders found')
    from collections import Counter
    counts=Counter()
    args.csv.parent.mkdir(exist_ok=True,parents=True)
    with args.csv.open('x',newline='',encoding='utf-8') as out:
        writer=csv.DictWriter(out,fieldnames=headers)
        writer.writeheader()
        for core in cores:
            markers=MARKERS
            try:
                markers=expected_markers(core)
                for row in measure(core):
                    counts[row['status']]+=1
                    writer.writerow(enrich(row,args.flag_um,args.min_cells))
            except (OSError,ValueError,KeyError,TypeError,ET.ParseError,yaml.YAMLError,IndexError,AttributeError) as e:
                for m in markers:
                    counts['error']+=1
                    writer.writerow(dict(core=core.name,marker=m,status='error',detail=str(e)))
            out.flush()
    print(dict(counts))

if __name__=='__main__':
    main()
