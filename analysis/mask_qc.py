"""Measure overlap of already co-gridded binary masks before and after registration."""
import argparse
import json
from pathlib import Path
import numpy as np
from PIL import Image


def mask(path):
    with Image.open(path) as image:
        if getattr(image,'n_frames',1)!=1:
            raise ValueError('Export a single mask plane')
        data=np.asarray(image)
    if data.ndim!=2 or not np.isin(data,[0,1,255]).all():
        raise ValueError('Use a binary mask with background 0 and foreground 1 or 255')
    return data!=0


def overlap(ref,moving):
    if ref.shape!=moving.shape:
        raise ValueError('Masks must already share the same grid')
    size=int(ref.sum()+moving.sum())
    if size==0:
        raise ValueError('Overlap undefined for two empty masks')
    intersection=int((ref & moving).sum())
    return 2*intersection/size


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('reference','before','after'):
        p.add_argument(name,type=Path)
    a=p.parse_args()
    ref=mask(a.reference)
    before,after=[overlap(ref,mask(path)) for path in (a.before,a.after)]
    print(json.dumps(dict(dice_before=before,dice_after=after,delta_dice=after-before),indent=2))


if __name__=='__main__':
    main()
