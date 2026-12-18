"""Discover core images and cell files and build a checked, editable manifest."""
import argparse
from collections import defaultdict
import csv
import math
from pathlib import Path
import re

if __package__:
    from .register import COLUMNS, PANELS
else:
    from register import COLUMNS, PANELS


def position(label):
    text = label.upper().replace('-', '')
    match = re.fullmatch(r'([A-Z]+)(\d+)', text)
    if match:
        row, col = match.groups()
    else:
        match = re.fullmatch(r'(\d+)([A-Z]+)', text)
        if not match:
            raise ValueError(f'Unrecognized core position {label}')
        col, row = match.groups()
    return row + str(int(col))


def identify(mode, filename):
    """Only interpret known naming schemes. Do not infer slide aliases."""
    if mode == 'ihc':
        m = re.fullmatch(r'(.+?)_(h&?e|cd8|ctnnb1|phos[ _-]p38|p38)_([A-Z]+-?\d+|\d+-?[A-Z]+)\.tiff?',
                         filename, re.I)
        if m:
            slide, panel, label = m.groups()
            panel = panel.lower().replace('&','')
            return slide+'_'+position(label), 'phos_p38' if panel.startswith('phos') else panel
    else:
        m = re.fullmatch(r'(.+?)[ _](Immune|DC)_Scan\d+_Core\[1,(\d+),([A-Z]+)\]_.+_component_data\.tiff?',
                         filename, re.I)
        if m:
            slide, panel, col, row = m.groups()
            return slide+'_'+position(row+col), 'Immune' if panel.lower()=='immune' else 'DC'
    return None


def rotations(path,mode):
    angles={}
    with path.open(encoding='utf-8-sig',newline='') as stream:
        for row in csv.DictReader(stream):
            key=(row['slide'],row['panel'])
            angle=float(row['rot_cc'])
            if key in angles or key[1] not in PANELS[mode] or not math.isfinite(angle):
                raise ValueError(f'Invalid or duplicate rotation {key}')
            angles[key]=angle
    return angles


def discover(root, mode, pixel_um, partial=False, images_only=False, angles=None):
    if not math.isfinite(pixel_um) or pixel_um <= 0:
        raise ValueError('Supply a positive isotropic spacing')
    groups = defaultdict(lambda: defaultdict(list))
    cells = defaultdict(list)
    inventory, rows = [], []
    for file in sorted(root.rglob('*')):
        if not file.is_file():
            continue
        if file.suffix.lower() == '.geojson':
            cells[file.name.casefold()].append(file)
        if file.suffix.lower() not in {'.tif','.tiff'}:
            continue
        key = identify(mode, file.name)
        if not key:
            inventory.append(('', 'ignored', str(file)))
        else:
            groups[key[0]][key[1]].append(file)
    angles=angles or {}
    unused=set(angles)-{(key.rsplit('_',1)[0],k) for key,panels in groups.items() for k in panels}
    if unused:
        raise ValueError(f'Rotation rows without matching images: {sorted(unused)}')
    for core, panels in sorted(groups.items()):
        fixed, *moving = PANELS[mode]
        missing = [k for k in PANELS[mode] if k not in panels]
        errors, selected = [], []
        if fixed in missing or not any(m in panels for m in moving) or (missing and not partial):
            errors.append('missing images '+','.join(missing))
        for name in PANELS[mode]:
            if name not in panels:
                continue
            if len(panels[name]) != 1:
                errors.append('duplicate images for '+name)
                continue
            image, = panels[name]
            source = ''
            if not images_only:
                names = [image.stem+'.geojson']
                if mode == 'vectra':
                    suffix = image.name+' - resolution #1cells.geojson'
                    names.extend([suffix, re.split('_scan', image.name, flags=re.I)[0]+suffix])
                hits = [p for n in names for p in cells.get(n.casefold(), [])]
                if len(hits) != 1:
                    errors.append(f'{len(hits)} cell files for {name}')
                    continue
                source = str(hits[0].resolve())
            angle=angles.get((core.rsplit('_',1)[0],name),0)
            selected.append((core, name, str(image.resolve()), source, pixel_um, angle))
        detail = '; '.join(errors) or ('absent '+','.join(missing) if missing else '')
        inventory.append((core, 'excluded' if errors else 'included', detail))
        if not errors:
            rows.extend(selected)
    return rows, inventory


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('mode', choices=PANELS)
    p.add_argument('root', type=Path)
    p.add_argument('output', type=Path, help='New folder for manifest and inventory')
    p.add_argument('--pixel-um', type=float, required=True)
    p.add_argument('--allow-partial', action='store_true')
    p.add_argument('--images-only', action='store_true')
    p.add_argument('--rotations',type=Path,help='Optional slide,panel,rot_cc CSV')
    args = p.parse_args()
    if not args.root.is_dir():
        p.error('Input directory missing')
    angles=rotations(args.rotations,args.mode) if args.rotations else {}
    rows, audit = discover(args.root,args.mode,args.pixel_um,args.allow_partial,args.images_only,angles)
    args.output.mkdir(exist_ok=False,parents=True)
    for name,fields,records in [('cores.manifest.csv',COLUMNS,rows),
                                ('cores.inventory.csv',('core','status','detail'),audit)]:
        with (args.output/name).open('x',encoding='utf-8',newline='') as out:
            writer = csv.writer(out)
            writer.writerow(fields)
            writer.writerows(records)
    print(f'{len(set(r[0] for r in rows))} cores included. Check inventory, spacing and rot_cc before running.')
    if not rows:
        p.error('No usable cores. See cores.inventory.csv or supply a manual manifest.')


if __name__ == '__main__':
    main()
