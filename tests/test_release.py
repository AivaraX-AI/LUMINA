from pathlib import Path
import json
import tempfile
import unittest
from unittest.mock import Mock

import numpy as np
import yaml
from PIL import Image

from analysis import ihc_qc, vectra_qc, metrics, mask_qc, score_pair
from analysis.score_pair import evaluate
from registration.register import PANELS, read_manifest, run_core
from registration.prepare import position, identify, discover

ROOT = Path(__file__).resolve().parents[1]


def polygon(path,x):
    ring=[[x-1,0],[x+1,0],[x+1,2],[x-1,2],[x-1,0]]
    data=[{'properties':{'object_type':'cell'},'geometry':{'type':'Polygon','coordinates':[ring]}}]
    path.write_text(json.dumps(data))


def ome(path):
    Image.new('L',(20,20)).save(path,tiffinfo={270:'<OME><Image><Pixels PhysicalSizeX="0.5" PhysicalSizeY="0.5"/></Image></OME>'})


class TestRelease(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory()
        self.p=Path(tmp.name)
        self.addCleanup(tmp.cleanup)

    def test_pooled_score(self):
        a=np.array([[0.,0.],[3.,0.]])
        b=np.array([[0.,0.]])
        for f in [ihc_qc.score,vectra_qc.score]:
            self.assertEqual(f(a,b),3.)
            self.assertEqual(f(b,a),3.)


    def test_vectra_exports(self):
        p=self.p
        cfg={'project_name':'ex','reg_paths':{'p':{'src_modality_name':'DC','tgt_modality_name':'Immune'}},
             'modalities':{k:{'image_filepath':k+'.tif','image_res':.5} for k in ('DC','Immune')},
             'attachment_shapes':{'DC_cells_gjson':{'shape_files':'dc.geojson','image_res':.5}}}
        (p/'ex-configuration-setup.yaml').write_text(yaml.safe_dump(cfg))
        polygon(p/'dc.geojson',7)
        polygon(p/'immune.geojson',1)
        (p/'lumina_sources.json').write_text(json.dumps({'Immune':str(p/'immune.geojson')}))
        polygon(p/'ex-DC_cells_gjson-DC_to_Immune-transformed_shapes.geojson',1)
        ome(p/'ex-DC_to_Immune_registered.ome.tiff')
        row=vectra_qc.measure(p,p)
        self.assertEqual((row['before_um2'],row['after_um2']),(9.,0.))

    def test_ihc_exports(self):
        core=self.p/'X_A1'
        core.mkdir()
        shapes={}
        for stain in PANELS['ihc']:
            raw=self.p/(stain+'.geojson')
            polygon(raw,1 if stain=='he' else 7)
            shapes[stain+'_gjson']=dict(shape_files=str(raw),image_res=.5)
            image='he' if stain=='he' else stain+'_to_he'
            geo='he_gjson-he-registered' if stain=='he' else stain+'_gjson-'+image+'-transformed_shapes'
            ome(core/('X_A1-'+image+'_registered.ome.tiff'))
            polygon(core/('X_A1-'+geo+'.geojson'),1)
        (core/'ex-configuration-setup.yaml').write_text(yaml.safe_dump({'attachment_shapes':shapes}))
        rows=list(ihc_qc.measure(core))
        self.assertEqual(len(rows),4)
        self.assertTrue(all((r['status'],r['before_um2'],r['after_um2'])==('paired',9.,0.) for r in rows))

        (self.p/'cd8.geojson').unlink()
        row=next(ihc_qc.measure(core))
        self.assertEqual(row['status'],'post_only')
        self.assertNotIn('delta_um',metrics.enrich(row))
        self.assertNotIn('flag',row)

    def test_call_graph(self):
        for mode,(fixed,*moving) in PANELS.items():
            manifest=ROOT/'examples'/(mode+'.csv')
            sample=read_manifest(manifest,mode,check=False)['Example_A1']
            factory=Mock()
            run_core(factory,'Example_A1',sample,mode,self.p/mode)
            graph=factory.return_value
            self.assertEqual(graph.add_reg_path.call_count,len(moving))
            for name in moving:
                graph.add_reg_path.assert_any_call(name,fixed,thru_modality=None,reg_params=['rigid'])
            for call in graph.add_modality.call_args_list:
                prep=call.kwargs['preprocessing']
                self.assertEqual(prep['downsampling'],5)
                self.assertEqual(prep.get('ch_indices'),[0,6] if call.args[0]=='Immune' else None)
            if mode == 'vectra':
                self.assertEqual(graph.add_modality.call_args_list[0].kwargs['channel_colors'][5],'-65281')
                self.assertEqual(graph.add_attachment_shapes.call_count,1)
            else:
                self.assertEqual(graph.add_attachment_shapes.call_count,5)
            graph.transform_shapes.assert_called_once()
            graph.transform_images.assert_called_once_with(file_writer='ome.tiff',transform_non_reg=mode=='ihc')
            with self.assertRaises(FileExistsError):
                run_core(factory,'Example_A1',sample,mode,self.p/mode)

    def test_bad_manifest(self):
        incomplete=self.p/'partial.csv'
        incomplete.write_text('core,panel,image,cells,pixel_um,rot_cc\nX,DC,a,b,0.5,0\n')
        with self.assertRaises(ValueError):
            read_manifest(incomplete,'vectra',check=False)

    def test_partial_and_images_only(self):
        manifest=self.p/'partial.csv'
        manifest.write_text('core,panel,image,pixel_um,rot_cc\nX,cd8,c.tif,0.5,0\nX,he,h.tif,0.5,180\n')
        with self.assertRaises(ValueError):
            read_manifest(manifest,'ihc',False,False,True)
        sample=read_manifest(manifest,'ihc',False,True,True)['X']
        factory=Mock()
        run_core(factory,'X',sample,'ihc',self.p,method='rigid_affine')
        graph=factory.return_value
        self.assertEqual(graph.add_modality.call_args_list[0].kwargs['preprocessing']['rot_cc'],180)
        graph.add_reg_path.assert_called_once_with('cd8','he',thru_modality=None,reg_params=['rigid','affine'])
        graph.add_attachment_shapes.assert_not_called()
        graph.transform_shapes.assert_not_called()
        self.assertEqual(ihc_qc.expected_markers(self.p/'X'),['cd8'])

    def test_discovery(self):
        self.assertEqual(position('2-A'),'A2')
        self.assertEqual(identify('ihc','Test_phos_p38_A-2.tiff'),('Test_A2','phos_p38'))
        for name in ['Test_H&E_A-2','Test_CD8_2-A']:
            for ext in ['.geojson','.tiff']:
                (self.p/(name+ext)).touch()
        self.assertEqual(len(discover(self.p,'ihc',.5)[0]),0)
        rows,audit=discover(self.p,'ihc',.5,True)
        self.assertEqual([r[1] for r in rows],['he','cd8'])
        (self.p/'Test_CD8_A-2.tif').touch()
        rows,audit=discover(self.p,'ihc',.5,True)
        self.assertFalse(rows)
        self.assertIn('duplicate',audit[0][-1])

    def test_rotations(self):
        for label in ['he','cd8']:
            (self.p/f'Example_{label}_A1.tiff').touch()
        from registration.prepare import rotations
        angles = rotations(ROOT/'examples/rotations.csv','ihc')
        rows,_=discover(self.p,'ihc',.25,True,True,angles)
        self.assertEqual([x[-1] for x in rows],[180.,0])
        with self.assertRaises(ValueError):
            discover(self.p,'ihc',.25,True,True,{('Other','he'):180})

    def test_vectra_pairing(self):
        for panel in ['Immune','DC']:
            base='Slide '+panel
            filename=base+'_Scan1_Core[1,10,A]_[30,40]_component_data.tif'
            (self.p/filename).touch()
            (self.p/(base+filename+' - resolution #1cells.geojson')).touch()
        rows,audit=discover(self.p,'vectra',.4967)
        self.assertEqual([(r[0],r[1]) for r in rows],[('Slide_A10','Immune'),('Slide_A10','DC')])

    def test_qc_fields(self):
        row=metrics.enrich(dict(status='paired',before_um2=9,after_rms_um=5,n_dc=499,n_immune=500))
        self.assertEqual(row['delta_um'],2.)
        self.assertFalse(row['flag'])
        self.assertTrue(row['sparse'])
        self.assertTrue(metrics.enrich(row,1.5,499)['flag'])
        self.assertFalse(row['sparse'])
        self.assertNotIn('flag',metrics.enrich(dict(status='post_only',n_ihc=200,n_he=100)))
        with self.assertRaises(ValueError):
            metrics.check_options(float('nan'),1)

    def test_pixel_map(self):
        settings=dict(direction='query-to-reference',units='pixels',origin='zero-based pixel centers',
                      matrix=[[1,0,2.5],[0,1,-1],[0,0,1]])
        table=self.p/'test.tsv'
        table.write_text('id\tcenter:geometric:x\tcenter:geometric:y\nA\t1\t2\n')
        q,rows=score_pair.read_points(table)
        mapped=score_pair.transform(q,score_pair.read_matrix(settings))
        np.testing.assert_allclose(mapped,[[3.5,1]])
        score_pair.write_mapped(self.p/'out.tsv',rows,q,mapped)
        self.assertIn('A\t1\t2\t3.5\t1.0',(self.p/'out.tsv').read_text())
        with self.assertRaises(FileExistsError):
            score_pair.write_mapped(table,rows,q,mapped)
        settings['direction']='reference-to-query'
        with self.assertRaises(ValueError):
            score_pair.read_matrix(settings)
        with self.assertRaises(ValueError):
            score_pair.transform(q,np.zeros((3,3)))

    def test_dice(self):
        a=np.array([[True,True],[False,False]])
        b=np.array([[True,False],[False,False]])
        self.assertAlmostEqual(mask_qc.overlap(a,b),2/3)
        with self.assertRaises(ValueError):
            mask_qc.overlap(a,b[:1])
        with self.assertRaises(ValueError):
            mask_qc.overlap(a & ~a,b & ~b)

    def test_invalid_geometry(self):
        p=self.p/'cells.geojson'
        p.write_text('[]')
        with self.assertRaises(ValueError):
            metrics.centers(p)
        data=[dict(properties={'objectType':'cell'},geometry=dict(type='Polygon',coordinates=[[[0,0],[1,1],[0,0]]]))]
        p.write_text(json.dumps(data))
        with self.assertRaises(ValueError):
            metrics.centers(p)

    def test_flag_boundary(self):
        # A translation of four pixels at 0.5 micrometers per pixel is exactly 2 µm.
        x = np.array([[0., 0.]])
        transform = np.eye(3)
        transform[0, 2] = 4.0
        self.assertFalse(evaluate(x, x, transform, 0.5)['flag'])
        transform[0, 2] = 4.1
        self.assertTrue(evaluate(x, x, transform, 0.5)['flag'])


if __name__=='__main__':
    unittest.main()
