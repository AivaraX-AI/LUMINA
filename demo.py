"""Create a deterministic synthetic pair and exercise scoring and landmark export offline."""
from pathlib import Path
import argparse
import json

import numpy as np
from PIL import Image
from scipy.ndimage import gaussian_filter

from analysis.metrics import centers, score


def polygons(points,path):
    features=[]
    for x,y in points.tolist():
        ring=[[x-2,y-2],[x+2,y-2],[x+2,y+2],[x-2,y+2],[x-2,y-2]]
        features.append(dict(type='Feature',properties={'object_type':'cell'},
                             geometry=dict(type='Polygon',coordinates=[ring])))
    path.write_text(json.dumps(dict(type='FeatureCollection',features=features)))
    return centers(path)


def run(folder):
    folder.mkdir(exist_ok=False,parents=True)
    rng=np.random.default_rng(2027)
    sites=np.array([[72,74],[218,52],[175,184],[82,207]])
    reference=np.round(np.vstack([s+rng.normal(size=(n,2))*rad for s,n,rad in
                                  zip(sites,[100,60,160,40],[13,9,20,7])])).astype(int)
    shift=[24,11]
    query=reference+shift
    for label,points,offset in [('reference',reference,[0,0]),('query',query,shift)]:
        arr=np.zeros((280,320),float)
        np.add.at(arr,tuple(points[:,::-1].T),1)
        arr=gaussian_filter(arr,1.2)
        for x,y in sites+offset:
            arr[y-2:y+3,x-2:x+3]=arr.max()
        arr=(255*arr/arr.max()).astype('uint8')
        Image.fromarray(arr).save(folder/(label+'.png'))
        Image.fromarray(np.repeat(arr[:,:,None],3,axis=2)).save(folder/('Example_'+('he' if label=='reference' else 'cd8')+'_A-1.tiff'))
    ref=polygons(reference,folder/'reference.geojson')
    raw=polygons(query,folder/'query.geojson')
    # Stand-in for an imperfect rigid output. No registration engine is run here.
    moved=polygons(query+[13,5],folder/'simulated_output.geojson')
    matrix=np.eye(3)
    matrix[:2,2]=-np.array(shift)
    settings={'barcode:reference':'reference','barcode:query':'query','units':'pixels',
              'direction':'query-to-reference','origin':'zero-based pixel centers',
              'coordinates:reference':sites.tolist(),'coordinates:query':(sites+shift).tolist(),
              'matrix':matrix.tolist()}
    (folder/'example_affine.json').write_text(json.dumps(settings,indent=2))
    (folder/'Example_he_A-1.geojson').write_bytes((folder/'reference.geojson').read_bytes())
    (folder/'Example_cd8_A-1.geojson').write_bytes((folder/'query.geojson').read_bytes())
    corrected=raw@matrix[:2,:2].T+matrix[:2,2]
    rms=[float(np.sqrt(score(ref*.5,other*.5))) for other in [raw,moved,corrected]]
    summary=dict(synthetic=True,pixel_um=0.5,baseline_um=rms[0],simulated_output_um=rms[1],
                 delta_um=rms[1]-rms[0],flag=rms[1]-rms[0]>2,corrected_rms_um=rms[2])
    (folder/'scores.json').write_text(json.dumps(summary,indent=2))
    for label,points in [('reference',reference),('query',query),('aligned',corrected.astype(int))]:
        mask=np.zeros((280,320),dtype='uint8')
        mask[tuple(points[:,::-1].T)]=255
        Image.fromarray(mask).save(folder/(label+'_mask.png'))
    assert summary['flag'] and summary['corrected_rms_um']<1e-8
    print(json.dumps(summary,indent=2))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder',type=Path)
    run(parser.parse_args().folder)
