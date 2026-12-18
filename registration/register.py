"""Run per-core registrations with wsireg from an explicit CSV manifest."""
import argparse
import csv
import json
from pathlib import Path
import math
import re

PANELS = {
    'vectra': ('Immune', 'DC'),
    'ihc': ('he', 'cd8', 'ctnnb1', 'p38', 'phos_p38'),
}
NAMES = {
    'Immune': ['DAPI (DAPI)', 'CD8 (Opal 480)', 'PD1 (Opal 520)', 'p-p38 (Opal 570)',
               'CD68 (Opal 620)', 'CD3 (Opal 690)', 'CK (Opal 780)', 'Autofluorescence'],
    'DC': ['DAPI (DAPI)', 'CD11c (Opal 480)', 'PD-L1 (Opal 520)', 'CD163 (Opal 570)',
           'CD68 (Opal 620)', 'HMCII (Opal 690)', 'CK (Opal 780)', 'Autofluorescence'],
}
COLORS = {
    'Immune': ['65535','16777215','-8388353','16711935','-16776961','-65281','-1','255'],
    'DC': ['65535','-16711681','16711935','-65281','-16776961','16777215','-1','255'],
}


COLUMNS = ('core','panel','image','cells','pixel_um','rot_cc')
METHODS = {'rigid': ['rigid'], 'rigid_affine': ['rigid','affine']}


def read_manifest(path, mode, check=True, allow_partial=False, images_only=False):
    groups = {}
    with path.open(encoding='utf-8-sig', newline='') as f:
        reader = csv.DictReader(f)
        required = set(COLUMNS) - ({'cells'} if images_only else set())
        if not required.issubset(reader.fieldnames or []):
            raise ValueError(f'Expected columns {sorted(required)}')
        for row in reader:
            if None in row or any(row[k] is None for k in required):
                raise ValueError(f'Malformed CSV at line {reader.line_num}')
            key, panel = row['core'], row['panel']
            if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9 _.-]*', key) or key != key.strip(' .'):
                raise ValueError(f'Invalid core identifier {key!r}')
            group = groups.setdefault(key, {})
            if panel not in PANELS[mode] or panel in group:
                raise ValueError(f'Unexpected or duplicate panel {key} / {panel}')
            if images_only:
                row['cells'] = ''
            for field in ('image',) if images_only else ('image','cells'):
                file = (path.parent / row[field]).resolve()
                if not row[field].strip() or (check and not file.is_file()):
                    raise FileNotFoundError(f'{key} {panel} {field}: {file}')
                row[field] = str(file)
            row['pixel_um'] = float(row['pixel_um'])
            row['rot_cc'] = float(row['rot_cc'])
            if not math.isfinite(row['pixel_um']) or row['pixel_um'] <= 0 or not math.isfinite(row['rot_cc']):
                raise ValueError('Invalid spacing or angle')
            if panel == 'Immune' and row['rot_cc'] and not images_only:
                raise ValueError('Immune polygons stay on the input grid. Supply a pre-oriented reference with rot_cc=0.')
            group[panel] = row
    if not groups:
        raise ValueError('Empty manifest')
    for key, group in groups.items():
        if set(group) != set(PANELS[mode]):
            if not (mode=='ihc' and allow_partial and 'he' in group and len(group)>1):
                raise ValueError(f'Incomplete {key}, expected {PANELS[mode]}')
        for field in ('image',) if images_only else ('image','cells'):
            if len({item[field] for item in group.values()}) != len(group):
                raise ValueError(f'Repeated {field} for {key}')
    return groups


def run_core(factory, key, group, mode, output, method='rigid'):
    dest = output / key
    dest.mkdir(parents=True, exist_ok=False)
    graph = factory(key, str(dest.resolve()))
    fixed, *moving = [name for name in PANELS[mode] if name in group]
    for name in [fixed, *moving]:
        row = group[name]
        options = dict(image_type='FL' if mode=='vectra' else 'BF', as_uint8=True,
                       rot_cc=row['rot_cc'], downsampling=5, invert_intensity=name!='Immune')
        if name == 'Immune':
            options.update(ch_indices=[0,6], contrast_enhance=True)
        channels = {}
        if name in NAMES:
            channels = dict(channel_names=NAMES[name], channel_colors=COLORS[name])
        graph.add_modality(name,row['image'], image_res=row['pixel_um'],
                           preprocessing=options, **channels)
        if name != 'Immune' and row['cells']:
            label = 'DC_cells_gjson' if name=='DC' else name+'_gjson'
            graph.add_attachment_shapes(attachment_modality=name,shape_set_name=label,
                                        shape_files=row['cells'])
    for name in moving:
        graph.add_reg_path(name,fixed,thru_modality=None,reg_params=list(METHODS[method]))
    graph.register_images()
    graph.save_transformations()
    graph.transform_images(file_writer='ome.tiff',transform_non_reg=mode=='ihc')
    if group[fixed]['cells']:
        graph.transform_shapes()
        sources = {n:v['cells'] for n,v in group.items()}
        (dest/'lumina_sources.json').write_text(json.dumps(sources,indent=2))
    run = dict(mode=mode, method=method, fixed=fixed, moving=moving, inputs=group)
    (dest/'lumina_run.json').write_text(json.dumps(run,indent=2))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('mode',choices=PANELS)
    p.add_argument('manifest',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--plan',action='store_true',help='Check schema and pairing only, without input files or wsireg')
    p.add_argument('--method',choices=METHODS,default='rigid')
    p.add_argument('--images-only',action='store_true',help='Skip all cell inputs and shape exports')
    p.add_argument('--allow-partial',action='store_true',help='Permit H&E with one or more listed stains')
    p.add_argument('--check',action='store_true',help='Validate manifest and file existence, then stop')
    sel=p.add_mutually_exclusive_group()
    sel.add_argument('--core',help='Run just one core identifier')
    sel.add_argument('--task-index',type=int,help='Zero-based core index in first-appearance order')
    args=p.parse_args()
    if args.check and args.plan:
        p.error('Choose --check or --plan')
    groups=read_manifest(args.manifest,args.mode,False,args.allow_partial,args.images_only)
    jobs=list(enumerate(groups))
    if args.core is not None:
        jobs=[job for job in jobs if job[1]==args.core]
    if args.task_index is not None:
        jobs=[job for job in jobs if job[0]==args.task_index]
    if not jobs:
        p.error('No matching core or task index')
    fixed,*moving=PANELS[args.mode]
    for index,key in jobs:
        group=groups[key]
        print(index,key,', '.join(m for m in moving if m in group),'->',fixed,args.method)
        if not args.plan:
            for row in group.values():
                for column in ('image','cells'):
                    if row[column] and not Path(row[column]).is_file():
                        raise FileNotFoundError(row[column])
            if not args.check and (args.output/key).exists():
                raise FileExistsError(args.output/key)
    if args.plan or args.check:
        return
    from wsireg import WsiReg2D
    for _,key in jobs:
        run_core(WsiReg2D,key,groups[key],args.mode,args.output,args.method)


if __name__=='__main__':
    main()
