"""One GUI configuration for Full beamline, Disc and saved-beam transport."""
from dataclasses import dataclass
from decimal import Decimal
from pathlib import Path
import argparse
import json
import math
import sys
from minibeam.simulation.collimation import template_options
from minibeam.simulation.ct_geometry import DIRECTIONS
from minibeam.simulation.ct_resources import EGG_ENCLOSURE_MODES
from minibeam.simulation.materials import APPLICATOR_MATERIALS, TARGET_MATERIALS


@dataclass(frozen=True)
class Field:
    key:str
    label:str
    default:str=''
    kind:str='text'
    choices:tuple=()
    optional:bool=False


@dataclass(frozen=True)
class Workflow:
    task:str
    label:str
    command:tuple
    fields:tuple
    description:str
    analytical:bool=False


def f(key,label,default='',kind='text',choices=(),optional=False):
    return Field(key,label,str(default),kind,tuple(choices),optional)


TASKS={
    'water-box':('Box dose','Transport directly into a homogeneous target or replay a saved beam.'),
    'beam':('Save phase space','Record a target-free beam after the final collimator.'),
    'ct':('Patient CT','Clinical planning: position saved beams on patient CT and inspect its structures.'),
    'mouse':('Mouse','Preclinical planning: position saved beams on the mouse CT.'),
    'egg':('Egg dose','Transport a saved beam or a direct disc into the egg CT.'),
}
PHASE_PLANE_FIELDS = {
    'phase-space-planes-mm': 'Z planes (mm; applicator exit = 0)',
    'phase-space-x-planes-mm': 'X side planes (mm; downstream)',
    'phase-space-y-planes-mm': 'Y side planes (mm; downstream)',
}


WORKING_POINTS=('1.6','1.2','1.0','0.8','0.6','0.5','0.4','0.2','conv')


def workflow_for(task,source='full-machine',stage='auto',pattern=None,target='water',field_mode='open',
                 beam_input='direct',diameter=None,ct_positioning=None,extra_phase_planes=False):
    if task=='article':task={'beam':'beam','water':'water-box','ct':'ct'}[target]
    if task=='slab':task='water-box'
    if source=='egs-machine':source='full-machine'
    if source=='phase-space' and beam_input!='exit-disc':beam_input='phase-space'
    ct_task=task in ('ct','mouse','egg')
    preclinical=task in ('mouse','egg')
    diameter=diameter or ('10' if preclinical else '70')
    if preclinical and (beam_input=='exit-disc' or source=='exit-disc' and beam_input=='direct'):
        beam_input='exit-disc';source='exit-disc'
    elif ct_task and beam_input!='new-beam':beam_input='phase-space'
    if task=='ct':ct_positioning='patient'
    if task=='mouse':ct_positioning=ct_positioning or 'mouse'
    if task=='egg':ct_positioning='patient'
    if task=='beam':beam_input='direct'
    new_beam=beam_input=='new-beam'
    if new_beam:source='full-machine'
    source='phase-space' if beam_input=='phase-space' else source if source in ('full-machine','exit-disc') else 'full-machine'
    label,description=TASKS[task]
    fields=[f('target','Target',{'beam':'beam','water-box':'water','ct':'ct','mouse':'ct','egg':'ct'}[task],'hidden')]
    # new-beam: generate a target-free beam first, then replay it (here or on a cluster).
    if preclinical:fields.append(f('beam-input','Beam input',beam_input,'ui',('phase-space','exit-disc','new-beam')))
    elif task=='water-box':fields.append(f('beam-input','Box input',beam_input,'ui',('direct','phase-space','new-beam')))
    elif task=='ct':fields.append(f('beam-input','Beam input',beam_input,'ui',('phase-space','new-beam')))
    else:fields.append(f('beam-input','Beam input',beam_input,'hidden'))
    fields.append(f('source-model','Model',source,'hidden') if beam_input=='phase-space' or preclinical or new_beam else f('source-model','Model',source,'ui',('full-machine','exit-disc')))
    if beam_input=='phase-space':
        fields.extend((f('phase-space','Saved phase space after the final collimator (.root)',kind='file'),
                       f('events','Replay records (blank = all forward records)',kind='count',optional=True),
                       f('replay-threads','Replay threads per job',1,'count'),f('batch-size','Replay batch size',10000,'count')))
    else:
        if source=='full-machine':
            fields.extend((f('energy-mev','Spectrum energy (MeV)',9,choices=('7','9','12','15','20','25','30')),
                f('geometry-profile','Geometry dimensions','estimated-energy',choices=('estimated-energy','reference')),
                f('applicator-length-mm','Applicator length (mm; blank = auto)',kind='positive',optional=True),
                f('applicator-bore-mm','Exit bore diameter (mm; blank = preset)',kind='positive',optional=True),
                f('applicator-material','Applicator wall','reference',choices=tuple(APPLICATOR_MATERIALS))))
        fields.append(f('applicator-mm','Applicator diameter (mm)',diameter,choices=('10','30','40','70','100')))
        templates=template_options(int(diameter));choices=('open','jaws','template') if templates else ('open','jaws')
        field_mode=field_mode if field_mode in choices else 'open'
        fields.append(f('field-mode','Collimator',field_mode,choices=choices))
        if field_mode=='template':fields.append(f('pattern','Minibeam template',pattern if pattern in templates else templates[0],choices=templates))
        if field_mode=='jaws':
            fields.extend((f('jaw-positions-mm','Rectangular limits Xmin Xmax Ymin Ymax (mm)','-5 5 -5 5','quad'),
                f('jaw-thickness-mm','Tungsten per pair (mm; blank = auto)',kind='positive',optional=True)))
        if field_mode!='open':
            fields.extend((f('collimator-gap-mm','Applicator-to-collimator gap (mm)',0,'nonnegative'),
                           f('collimator-angle-deg','Collimator rotation around the beam (degrees)',0,'number')))
        if source=='exit-disc':
            fields.extend((f('source-radius-mm','Disc radius override (mm)',kind='positive',optional=True),
                           f('spectrum','Disc energy spectrum CSV',kind='file',optional=True),
                           f('particle','Particle','e-',choices=('e-','e+','gamma'))))
        if new_beam:
            fields.extend((f('beam-events','Beam histories (at least; a library beam is reused)',10000,'count'),
                           f('threads','Beam threads per job',2,'count'),
                           f('replay-threads','Replay threads per job',1,'count')))
        else:
            fields.extend((f('events','Upstream histories' if source=='full-machine' else 'Disc source particles',10000,'count'),f('threads','Threads per job',2,'count')))
    if task=='beam':
        fields.append(f('extra-phase-planes','Record additional phase spaces','0','toggle'))
        if extra_phase_planes:
            fields.extend(f(key, label, kind='sequence', optional=True)
                          for key, label in PHASE_PLANE_FIELDS.items())
    if task=='water-box':
        fields.extend((f('target-material','Target material','water',choices=tuple(TARGET_MATERIALS)),
                       f('water-size-mm','Box size X Y Z (mm)','100 100 100','triplet'),
                       f('dose-spacing-mm','Dose voxel X Y Z (mm)','1.25 1.25 1.25','triplet'),
                       f('clearance-mm','Final collimator to water gap (mm)',1,'positive')))
        fields.extend((f('beam-direction','Beam direction in native water coordinates','+z',choices=tuple(DIRECTIONS)),
            f('beam-vector','Direction vector override X Y Z',kind='triplet',optional=True),
            f('gantry-angle-deg','Polar angle from native +Z (degrees)',kind='number',optional=True),
            f('couch-angle-deg','Azimuth from native +X toward +Y (degrees)',0,'number'),
            f('beam-target-mm','Water isocentre X Y Z (mm; blank = centre)',kind='triplet',optional=True)))
    if ct_task:
        fields.extend((f('ct','CT volume or DICOM folder',kind='ct-input'),
                       f('ct-series-id','DICOM series UID',optional=True),
                       f('ct-voxel-mm','CT transport voxel X Y Z (mm; blank = native)',kind='triplet',optional=True),
                       f('ct-region','Calculation zone','body',choices=('full','body','box')),
                       f('ct-region-margin-mm','Body-box margin (mm)',5,'nonnegative'),
                       f('ct-exterior-air','Exterior air material','body',choices=('body','off')),
                       f('ct-air-keep-mask','Keep outside Body: support / foam mask',kind='file',optional=True),
                       f('ct-air-support-hu','Dense-support protection threshold (HU)',-500,'number'),
                       f('ct-air-support-min-mm3','Minimum dense-support volume (mm³)',.05,'nonnegative'),
                       f('ct-region-mm','Calculation box Xmin Xmax Ymin Ymax Zmin Zmax (physical mm)',kind='sextet',optional=True),
                       f('structures','Structures: RTSTRUCT, manifest or mask folder',kind='structures-input',optional=True),f('body-mask','Aligned Body mask',kind='file'),
                       f('ct-positioning','CT positioning',ct_positioning,'hidden',choices=('mouse','patient'))))
        if ct_positioning=='patient':fields.append(f('target-mask','Aligned target / lesion mask',kind='file'))
        fields.extend((f('beam-direction','Beam direction in CT coordinates','+y',choices=tuple(DIRECTIONS)),
                       f('beam-vector','Direction vector override X Y Z',kind='triplet',optional=True),
                       f('gantry-angle-deg','Polar angle from CT +Z (degrees)',kind='number',optional=True),
                       f('couch-angle-deg','Azimuth from CT +X toward +Y (degrees)',0,'number'),
                       f('beam-target-mm','Isocentre override in CT physical X Y Z (mm)',kind='triplet',optional=True),
                       f('clearance-mm','Beam-plane to Body gap (mm)' if ct_positioning=='patient' else 'Beam-plane to CT-box gap (mm)',1,'positive'),
                       f('dose-spacing-mm','Dose voxel X Y Z (mm)','1.25 1.25 1.25','triplet'),
                       f('ct-calibration','CT material mapping','egs-ge-provisional',choices=('egs-ge-provisional','schneider'))))
    if ct_task:
        fields.extend((f('prescription-gy','Prescription dose (Gy; blank = unscaled)',kind='positive',optional=True),
                       f('prescription-reference','Prescribe to (auto = target mean, else isocentre)','auto',
                         choices=('auto','target-mean','target-d50','target-d95','isocentre')),
                       f('working-point','Working point Wp (pulses, when calibrated)','1.6','choice-or-text',WORKING_POINTS)))
    replay=beam_input=='phase-space'
    if new_beam:
        fields.extend((f('beam-jobs','Beam jobs (auto or count)','auto','jobs'),
                       f('replay-jobs','Replay jobs',2,'count')))
    else:
        fields.append(f('jobs','Jobs (auto or count)', 'auto', 'jobs'))
    fields.extend((f('job-workers','Simultaneous jobs',1,'count'),
                   f('seed','Random seed',20261102,'count'),
                   f('physics','Physics override (blank = inherit)' if replay else 'Physics list','' if replay else 'standard','choice-or-text',('standard','livermore'),optional=replay),
                   f('world-cut-mm','Air production cut (mm)','' if replay else '.1','nonnegative',optional=replay),
                   f('collimator-cut-mm','Collimator production cut (mm)','' if replay else '.01','nonnegative',optional=replay),
                   f('phantom-cut-mm','Target production cut (mm)','' if replay else '.01','nonnegative',optional=replay),
                   f('output','Save results in','runs/gui-'+task,'outdir')))
    if task=='mouse':
        from dataclasses import replace
        preset={'ct':'data/phantoms/mouse/ct.nii.gz','body-mask':'data/phantoms/mouse/structures/001_BODY.nii.gz',
                'target-mask':'data/phantoms/mouse/structures/003_Tumore.nii.gz',
                'structures':'data/phantoms/mouse/structures/structures.json','ct-voxel-mm':'.2 .2 .2'}
        fields=[replace(field,default=preset[field.key]) if field.key in preset else field for field in fields]
        # Manual mouse positioning initially aims at the selected target centroid.
        if not any(field.key=='target-mask' for field in fields):
            fields.append(f('target-mask','Aligned target / lesion ROI (optional)',preset['target-mask'],'file',optional=True))
    if task=='egg':
        from dataclasses import replace
        fields.append(f('ct-egg-enclosure', 'Acrylic enclosure', 'off', choices=EGG_ENCLOSURE_MODES))
        preset={'ct':'data/phantoms/egg/ct.nii.gz','body-mask':'data/phantoms/egg/structures/001_BODY.nii.gz',
            'target-mask':'data/phantoms/egg/structures/004_Embryo_EDD6.nii.gz',
            'structures':'data/phantoms/egg/structures/structures.json','ct-positioning':'patient'}
        fields=[replace(field,default=preset[field.key]) if field.key in preset else field for field in fields]
    return Workflow(task,label,('simulations/electronflash.py',),tuple(fields),description)


SIMULATIONS={task:workflow_for(task) for task in TASKS}


def article_workflow(source='full-machine',target='water',stage='auto',field_mode='open'):
    return workflow_for('article',source,stage,target=target,field_mode=field_mode)


def defaults(workflow):
    return {field.key:field.default for field in workflow.fields}


def selected_workflow(workflow,values,repo):
    if workflow.analytical:
        from .analytical_dose import workflow as analytical_workflow
        return analytical_workflow(workflow.task, values)
    return workflow_for(workflow.task,values.get('source-model','full-machine'),pattern=values.get('pattern'),
        target=values.get('target','water'),field_mode=values.get('field-mode','open'),
        beam_input=values.get('beam-input','direct'),diameter=values.get('applicator-mm','10' if workflow.task in ('mouse','egg') else '70'),
        ct_positioning=values.get('ct-positioning'),extra_phase_planes=values.get('extra-phase-planes') in ('1', True))


def input_file_types(workflow,field):
    if field.key=='fermi-eyges-calibration':return (('Fermi–Eyges model JSON','*.json'),)
    if field.key=='spectrum':return (('Energy spectrum CSV','*.csv'),)
    if field.key=='structures':return (('Structure manifests / RTSTRUCT','*.json *.dcm'),)
    if field.key=='phase-space':return (('Phase-space files','*.root'),)
    return (('Volume images','*.mhd *.mha *.nii *.nii.gz *.nrrd *.nhdr'),)


def validate_input_format(workflow,field,path):
    if path.is_dir() and field.kind in ('ct-input','structures-input'):return
    formats={'spectrum':('.csv',),'phase-space':('.root',),'structures':('.json','.dcm'),
             'fermi-eyges-calibration':('.json',)}
    if field.key in ('ct','body-mask','target-mask','ct-air-keep-mask'):suffixes=('.mhd','.mha','.nii','.nii.gz','.nrrd','.nhdr')
    else:suffixes=formats.get(field.key)
    if suffixes and not str(path).lower().endswith(suffixes):raise ValueError(f"{field.label}: expected {' or '.join(suffixes)}")


def numeric_tokens(field,value):
    tokens=value.replace(',',' ').split()
    numbers=[int(token) if field.kind=='count' else float(token) for token in tokens]
    count = {'triplet': 3, 'quad': 4, 'sextet': 6, 'sequence': len(numbers)}.get(field.kind, 1)
    valid = bool(numbers) and len(numbers) == count and all(math.isfinite(n) for n in numbers)
    if field.kind in ('positive','count'):valid=valid and all(n>0 for n in numbers)
    if field.kind=='nonnegative':valid=valid and all(n>=0 for n in numbers)
    if not valid:raise ValueError(value)
    if field.kind!='count':tokens=[format(Decimal(token),'f') for token in tokens]
    return tokens,numbers


def build_command(workflow,values,repo,python=sys.executable,check_paths=True):
    repo=Path(repo).resolve();python=str(Path(python).expanduser().absolute())
    if check_paths and not Path(python).is_file():raise ValueError('Choose an existing Python interpreter')
    workflow=selected_workflow(workflow,values,repo)
    if (workflow.task == 'beam' and values.get('extra-phase-planes') in ('1', True)
            and not any(str(values.get(key, '')).strip() for key in PHASE_PLANE_FIELDS)):
        raise ValueError('Enter at least one additional phase-space position on X, Y or Z')
    command=[python,*workflow.command,'--repo',str(repo)] if workflow.analytical else [python,str(repo/workflow.command[0])]
    chosen={}
    fermi = workflow.analytical and str(values.get('fermi-eyges-calibration', '')).strip()
    if fermi and str(values.get('applicator-mm', '70')) != '70':
        raise ValueError('Choose the 70 mm applicator for the Fermi–Eyges model')
    for field in workflow.fields:
        value=str(values.get(field.key,field.default)).strip()
        if field.kind=='hidden':value=field.default
        if field.kind in ('ui', 'toggle') or field.key=='beam-input' or workflow.analytical and field.kind=='hidden':continue
        if fermi and field.key == 'preset':continue
        if not value and field.optional:continue
        if not value:raise ValueError(f'{field.label} is required')
        if field.choices and field.kind!='choice-or-text' and value not in field.choices:raise ValueError(f'Choose a valid {field.label.lower()}')
        tokens=[value]
        if field.kind == 'jobs' and value != 'auto' and (not value.isdecimal() or int(value) < 1):
            raise ValueError('Jobs must be auto or a positive integer. Use 1 for a single simulation.')
        if field.kind in ('count','positive','nonnegative','triplet','quad','sextet','number','sequence'):
            try:tokens,numbers=numeric_tokens(field,value)
            except (ValueError,OverflowError):raise ValueError(f'Invalid {field.label.lower()}: {value}') from None
            if workflow.analytical and field.key in ('water-size-mm','spacing-mm') and min(numbers)<=0:
                raise ValueError(f'{field.label} must be positive')
        if field.kind in ('file','outdir','ct-input','structures-input'):
            path=Path(value).expanduser();path=path if path.is_absolute() else repo/path
            if check_paths:
                if field.kind in ('file','ct-input','structures-input'):
                    if not (path.is_file() or field.kind in ('ct-input','structures-input') and path.is_dir()):raise ValueError(f'Input file does not exist: {path}')
                    validate_input_format(workflow,field,path)
                elif path.exists() and not path.is_dir():raise ValueError(f'Output must be a folder: {path}')
                elif workflow.analytical and path.exists():raise ValueError(f'Choose a new output folder: {path}')
            tokens=[str(path)]
        chosen[field.key]=' '.join(tokens)
        if field.key=='beam-direction':command.append('--beam-direction='+value)
        else:command.extend(['--'+field.key,*tokens])
    if workflow.analytical:
        from .analytical_dose import direction_vector, field_aperture
        direction_vector(values)
        field_aperture({**defaults(workflow), **values})
        return command
    if values.get('beam-input')=='new-beam':return chain_command(chosen,repo,python)
    from minibeam.simulation.workflow import arguments,normalize,validate
    source='phase-space' if values.get('beam-input')=='phase-space' else values.get('source-model','full-machine')
    if not any(token=='--source-model' for token in command):command.extend(['--source-model',source])
    parser=argparse.ArgumentParser();arguments(parser)
    try:validate(normalize(parser.parse_args(command[2:])))
    except SystemExit as error:raise ValueError('Invalid simulation configuration') from error
    return command


def chain_command(chosen,repo,python):
    """Generate the beam, then replay it: one command for Run and Prepare for cluster."""
    from minibeam.simulation import beam_chain
    settings={key:value for key,value in chosen.items() if key not in ('output','source-model')}
    settings['beam-input']='new-beam'
    beam_chain.check(settings,repo)
    return [python,str(Path(repo)/'simulations/beam_chain.py'),'--settings-json',json.dumps(settings,sort_keys=True),
            '--repo',str(repo),'--output',chosen['output'],'--job-workers',chosen.get('job-workers','1')]


def result_folder(workflow,values,repo):
    path=Path(values.get('output',defaults(workflow)['output'])).expanduser()
    return path if path.is_absolute() else Path(repo)/path
