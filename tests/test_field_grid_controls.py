"""Shared editor controls must reach every field command and survive plan export."""
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

from minibeam.gui.fields import FieldEditor, FieldForm
from minibeam.simulation.multifield import prepare

ROOT=Path(__file__).resolve().parents[1]


class Variable:
    def __init__(self,value): self.value=value
    def get(self): return self.value
    def set(self,value): self.value=value


class FieldGridTests(unittest.TestCase):
    def test_exported_editor_grids_reach_all_ct_field_commands(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            for name in ('ct.mha','body.mha','target.mha','beam.root'):
                (root/name).touch()
            settings={'target':'ct','ct':str(root/'ct.mha'),'body-mask':str(root/'body.mha'),
                'target-mask':str(root/'target.mha'),'ct-positioning':'patient',
                'dose-spacing-mm':'1.25 1.25 1.25','ct-voxel-mm':''}
            form=SimpleNamespace(key='egg',values=lambda:dict(settings))
            editor=SimpleNamespace(form=form,task='egg',repo=ROOT,app=SimpleNamespace(repo=Variable(str(ROOT))),
                shared_grid={'dose-spacing-mm':Variable('0.5 0.5 1'),'ct-voxel-mm':Variable('1 1 1.25')},
                fields=[dict(name=name,weight=.5,settings={'source-model':'phase-space',
                    'phase-space':str(root/'beam.root'),'events':'100','replay-threads':'1'}) for name in ('A','B')],
                normalization=Variable('Accumulated simulation dose'),output=Variable(str(root/'out')),store=lambda:None)
            editor.base=lambda:FieldEditor.base(editor)
            document=FieldEditor.document(editor)
            self.assertEqual(document['settings']['ct-voxel-mm'],'1 1 1.25')
            self.assertEqual(document['settings']['dose-spacing-mm'],'0.5 0.5 1')
            for field in document['fields']:
                self.assertNotIn('ct-voxel-mm',field['settings'])
                self.assertNotIn('dose-spacing-mm',field['settings'])
            with patch('minibeam.simulation.multifield.saved_metadata',return_value={'status':'complete'}):
                fields=prepare(document,ROOT,root/'out')
            for field in fields:
                command=field['command']
                for flag,expected in (('--ct-voxel-mm',['1','1','1.25']),('--dose-spacing-mm',['0.5','0.5','1'])):
                    start=command.index(flag)+1
                    self.assertEqual(command[start:start+3],expected)

    def test_field_placement_keeps_shared_editor_controls_synchronized(self):
        form=SimpleNamespace(workflow=None,values=lambda:{},render=lambda values:None)
        editor=SimpleNamespace(task='egg',form=form,fields=[{'settings':{}}],
            shared_grid={'ct-voxel-mm':Variable('old'),'dose-spacing-mm':Variable('old')},refresh=lambda i:None)
        editor.sync_shared_grid=lambda values:FieldEditor.sync_shared_grid(editor,values)
        proxy=FieldForm(editor,0)
        proxy.render({'ct-voxel-mm':'1 1 1.25','dose-spacing-mm':'0.5 0.5 1','beam-direction':'+x'})
        self.assertEqual(editor.shared_grid['ct-voxel-mm'].get(),'1 1 1.25')
        self.assertEqual(editor.shared_grid['dose-spacing-mm'].get(),'0.5 0.5 1')
        self.assertEqual(editor.fields[0]['settings'],{'beam-direction':'+x'})
