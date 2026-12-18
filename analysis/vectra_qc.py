"""Score DC-to-Immune registrations; one audit row per core directory."""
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


def source_file(core, folder, panel, image_path, configured=None):
    """Treat square brackets in the acquisition barcode literally."""
    basename = Path(image_path).name
    ending = basename + ' - resolution #1cells.geojson'
    names = [Path(configured).name] if configured else []
    names.extend([basename.split('_Scan', 1)[0] + ending, ending])
    for parent in (core, folder):
        for name in names:
            path = parent / name
            if path.is_file():
                return path
    if configured and Path(configured).is_file():
        return Path(configured)
    hits = [p for p in folder.glob('*cells.geojson') if p.name.endswith(ending)]
    if len(hits) == 1:
        return hits[0]
    raise ValueError(f'{panel}: expected one source ending in {ending}; found {len(hits)}')

def measure(core, source):
    exports = list(core.glob('*-DC_cells_gjson-DC_to_Immune-transformed_shapes.geojson'))
    if not exports:
        return dict(status='no_registered_cells')
    configs = list(core.glob('*configuration-setup.yaml'))
    if len(configs) != 1 or len(exports) != 1:
        raise ValueError('Expected exactly one configuration and one registered DC cell export')
    cfg = yaml.safe_load(configs[0].read_text())
    path, = cfg['reg_paths'].values()
    if (path['src_modality_name'],path['tgt_modality_name']) != ('DC','Immune'):
        raise ValueError('Unexpected registration direction')
    mods = cfg['modalities']
    if (mods['Immune'].get('preprocessing') or {}).get('rot_cc',0):
        raise ValueError('Verify fixed reference rotation before scoring untransformed Immune polygons')
    att = cfg['attachment_shapes']['DC_cells_gjson']
    original = att['shape_files']
    if isinstance(original,list):
        original, = original
    if exports[0].name != cfg['project_name']+'-DC_cells_gjson-DC_to_Immune-transformed_shapes.geojson':
        raise ValueError('Project name differs between setup and transformed DC cells')
    sources = core / 'lumina_sources.json'
    saved = json.loads(sources.read_text()) if sources.exists() else {}
    dc = Path(saved['DC']) if 'DC' in saved else source_file(core,source,'DC',mods['DC']['image_filepath'],original)
    immune = (Path(saved['Immune']) if 'Immune' in saved
              else source_file(core,source,'Immune',mods['Immune']['image_filepath']))
    registered = core/(cfg['project_name']+'-DC_to_Immune_registered.ome.tiff')
    ref_res = positive(mods['Immune']['image_res'])
    out_res = spacing(registered)
    if not np.allclose(out_res,ref_res):
        raise ValueError('Output spacing differs from reference; inspect coordinate frame')
    ref = centers(immune)*ref_res
    before_pts = centers(dc)*positive(att['image_res'])
    after_pts = centers(exports[0])*out_res
    if len(before_pts) != len(after_pts):
        raise ValueError('Original and transformed DC cell counts differ')
    before,after = score(ref,before_pts),score(ref,after_pts)
    return dict(status='paired',n_immune=len(ref),n_dc=len(before_pts),before_um2=before,
                after_um2=after,reduction_um2=before-after,after_rms_um=np.sqrt(after))

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('rigid',type=Path)
    parser.add_argument('csv',type=Path)
    parser.add_argument('--source-dir',type=Path,help='Default: results/cores beside results/registration')
    parser.add_argument('--core',help='Optional exact core folder name for a pilot')
    add_options(parser)
    args=parser.parse_args()
    check_options(args.flag_um,args.min_cells)
    root=args.rigid.resolve()
    source=args.source_dir or root.parent.parent/'cores'
    cores=sorted(p for p in root.iterdir() if p.is_dir() and not p.name.startswith('.') and (args.core is None or args.core==p.name))
    if not cores:
        parser.error('No matching core folders')
    fields='core status n_immune n_dc before_um2 after_um2 reduction_um2 after_rms_um detail'.split()+QC_FIELDS
    from collections import Counter
    counts=Counter()
    args.csv.parent.mkdir(exist_ok=True,parents=True)
    with args.csv.open('x',newline='',encoding='utf-8') as out:
        writer=csv.DictWriter(out,fieldnames=fields)
        writer.writeheader()
        for core in cores:
            try:
                row=measure(core, source)
            except (OSError, ValueError, KeyError, TypeError, ET.ParseError, yaml.YAMLError, IndexError, StopIteration, AttributeError) as e:
                row=dict(status='error',detail=str(e))
            row['core']=core.name
            writer.writerow(enrich(row,args.flag_um,args.min_cells))
            counts[row['status']]+=1
            out.flush()
    print(dict(counts))

if __name__=='__main__':
    main()
