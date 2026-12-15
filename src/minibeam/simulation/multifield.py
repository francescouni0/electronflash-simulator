"""Sequential field transport and weighted dose addition on one physical target grid."""
import argparse
from copy import deepcopy
import json
import math
import os
from pathlib import Path
import shlex
import signal
import sys

import numpy as np

from minibeam.io.runs import fingerprint
from .workflow import arguments,normalize,validate,configuration_tokens,saved_metadata
from .phase_space_source import original_histories
from .materials import TARGET_MATERIALS
from .output import run_logged

REPO=Path(__file__).resolve().parents[3]
NORMALIZATIONS=('per-original-primary','accumulated-dose')
# Target/scoring settings stay shared; a field can change only its beam and execution.
FIELD_KEYS={'source-model','beam-input','energy-mev','geometry-profile','applicator-mm','applicator',
    'applicator-length-mm','applicator-bore-mm','applicator-material','field-mode','pattern','jaw-positions-mm','jaw-thickness-mm',
    'collimator-gap-mm','collimator-angle-deg','phase-space','phase-space-stage','events','threads',
    'replay-threads','batch-size','seed','jobs','job-workers','physics','world-cut-mm','collimator-cut-mm','phantom-cut-mm',
    'spectrum','source-radius-mm','particle','beam-direction','beam-vector','beam-target-mm',
    'gantry-angle-deg','couch-angle-deg','beam-start-mm','clearance-mm',
    # A field that generates its own beam (beam-input new-beam; see beam_chain).
    'beam-events','beam-jobs','replay-jobs'}
PATH_KEYS={'phase-space','ct','body-mask','target-mask','structures','spectrum','ct-air-keep-mask'}
TARGET_KEYS={'target','target-material','water-size-mm','dose-spacing-mm','ct','ct-series-id','structures','body-mask',
    'target-mask','ct-positioning','ct-calibration','density-tolerance-g-cm3','case',
    'prescription-gy','prescription-isodose-percent','prescription-reference','working-point','ct-voxel-mm',
    'ct-region','ct-region-mm','ct-region-margin-mm', 'ct-exterior-air','ct-air-keep-mask',
    'ct-air-support-hu','ct-air-support-min-mm3','ct-egg-enclosure'}


def field_settings(values):
    return {key:deepcopy(value) for key,value in values.items() if key in FIELD_KEYS}


def resolve_settings(values,repo):
    result=deepcopy(values)
    for key in PATH_KEYS:
        if result.get(key):
            path=Path(str(result[key])).expanduser()
            result[key]=str(path if path.is_absolute() else Path(repo)/path)
    return result


def prepare(plan,repo,output):
    if not isinstance(plan,dict) or not isinstance(plan.get('settings'),dict):
        raise ValueError('A field plan must be an object with shared target settings')
    if plan.get('schema_version')!=1:raise ValueError('Unsupported multiple-field plan schema')
    if plan.get('normalization') not in NORMALIZATIONS:raise ValueError('Choose an explicit dose normalization')
    common=resolve_settings(plan.get('settings',{}),repo)
    unknown=set(common)-TARGET_KEYS
    if unknown:raise ValueError('Unknown shared settings: '+', '.join(sorted(unknown)))
    if common.get('target') not in ('water','ct'):raise ValueError('Multiple fields require water or CT dose, not phase-space generation')
    from minibeam.analysis.prescription import requested_prescription
    requested_prescription(common)
    definitions=plan.get('fields')
    if not isinstance(definitions,list) or not definitions:raise ValueError('Add at least one field')
    prepared=[];names=set()
    for index,field in enumerate(definitions,1):
        if not isinstance(field,dict) or not isinstance(field.get('name'),str):raise ValueError('Each field must be a named object')
        name=str(field.get('name','')).strip()
        if not name or name in names:raise ValueError('Fields need distinct nonempty names')
        names.add(name)
        weight=float(field.get('weight',1.))
        if not math.isfinite(weight) or weight<=0:raise ValueError('Each field weight must be finite and positive')
        overrides=field.get('settings',{})
        if not isinstance(overrides,dict) or set(overrides)-FIELD_KEYS:
            raise ValueError('Per-field settings cannot change the shared target or scoring grid')
        values=resolve_settings({**common,**overrides},repo)
        # Prescription applies once to the weighted sum, never independently to fields.
        values.pop('prescription-gy',None)
        values.pop('prescription-isodose-percent',None)
        values.pop('prescription-reference',None)
        if values.get('beam-input')=='new-beam':
            raise ValueError(f'{name}: generates a new beam; run this plan with simulations/beam_chain.py --plan')
        if not values.get('source-model'):raise ValueError(f'{name}: select an explicit source model or saved phase space')
        # An explicit per-field source clears incompatible inactive source controls.
        if values.get('source-model')=='phase-space':
            if (any(overrides.get(key) not in (None,'') for key in ('applicator-length-mm','applicator-bore-mm',
                                                                  'jaw-thickness-mm','spectrum','source-radius-mm'))
                    or overrides.get('applicator-material') not in (None, '', 'reference')):
                raise ValueError(f'{name}: saved phase space cannot change its original applicator, shaper or spectrum')
            values.update({'field-mode':'open','pattern':'open','applicator-length-mm':'','jaw-thickness-mm':'',
                'applicator-bore-mm':'','applicator-material':'reference',
                'geometry-profile':'estimated-energy','spectrum':'','source-radius-mm':'','particle':'e-'})
        if common['target']=='water' and not values.get('beam-start-mm'):
            values['water-native-placement']=True
        folder=Path(output)/f'field-{index:02d}'
        tokens=configuration_tokens(values,repo,folder)
        parser=argparse.ArgumentParser();arguments(parser)
        try:args=normalize(parser.parse_args(tokens))
        except SystemExit:raise ValueError(f'{name}: invalid simulation settings') from None
        validate(args)
        for key in PATH_KEYS:
            value=values.get(key)
            if value and not Path(value).exists():raise FileNotFoundError(f'{name}: {key} input not found: {value}')
        if args.source_model=='phase-space':
            if not args.phase_space or not args.phase_space.is_file():raise FileNotFoundError(f'{name}: select an existing saved phase space')
            upstream=saved_metadata(args.phase_space,args.phase_space_stage)
            if plan['normalization']=='per-original-primary':
                count=original_histories(upstream)
                if not count or count<=0:raise ValueError(f'{name}: original source history count is unavailable')
                if args.events is not None:raise ValueError(f'{name}: leave replay records blank to transport the complete forward phase space for per-primary dose')
        command=[sys.executable,str(Path(repo)/'simulations/electronflash.py'),*tokens]
        prepared.append(dict(name=name,weight=weight,settings=values,output=str(folder),command=command))
    return prepared


def combine(plan,prepared,output):
    import SimpleITK as sitk
    from .water_placement import native_dose
    reference=None;total=None;upper=None;records=[];target_signature=None;target_metadata={}
    material_id = plan['settings'].get('target-material', 'water')
    material_label = TARGET_MATERIALS[material_id][0]
    unit = 'Gy' if material_id == 'water' else f'Gy to {material_label}'
    for field in prepared:
        folder=Path(field['output']);run=json.loads((folder/'run.json').read_text())
        if run.get('status')!='complete':raise ValueError('Every field must complete before dose summation')
        ct=plan['settings']['target']=='ct'
        if ct:
            signature=dict(voxels=run['ct']['voxel_sha256'],calibration=run['ct_calibration'],
                calculation_zone=run.get('ct_calculation_zone'),
                transport=run.get('ct_transport'),
                body=(run.get('body_scoring_crop') or {}).get('mask',{}).get('sha256'),
                target=run.get('beam_placement',{}).get('target_mask',{}).get('sha256'))
            if target_signature is not None and signature!=target_signature:
                raise ValueError('CT pixels, material calibration or Body mask changed between fields; summation refused')
            target_signature=signature
            target_metadata=dict(ct=deepcopy(run['ct']),ct_calibration=deepcopy(run['ct_calibration']),
                ct_calculation_zone=deepcopy(run.get('ct_calculation_zone')),
                body_scoring_crop=deepcopy(run.get('body_scoring_crop')),ct_transport=deepcopy(run.get('ct_transport')))
        else:
            material = run.get('target_material', {'id': 'water'})
            if material['id'] != material_id:
                raise ValueError('Field target material differs from the shared plan material')
            target_metadata['target_material'] = material
        name='ct' if ct else 'phantom'
        image=sitk.ReadImage(str(folder/f'{name}_dose.mhd'))
        uncertainty=sitk.ReadImage(str(folder/f'{name}_edep_uncertainty.mhd'))
        for attribute in ('GetSize','GetSpacing','GetOrigin','GetDirection'):
            if not np.allclose(getattr(image,attribute)(),getattr(uncertainty,attribute)(),rtol=0,atol=1e-6):
                raise ValueError('A field dose and uncertainty have different physical grids')
        if not ct:
            image=native_dose(image,run);uncertainty=native_dose(uncertainty,run)
        if reference is None:
            reference=image
            total=np.zeros(image.GetSize()[::-1],dtype=np.float64);upper=np.zeros_like(total)
        else:
            for attribute in ('GetSize','GetSpacing','GetOrigin','GetDirection'):
                if not np.allclose(getattr(image,attribute)(),getattr(reference,attribute)(),rtol=0,atol=1e-5):
                    raise ValueError('Fields do not share a native physical scoring grid; summation refused without resizing')
        denominator=1.
        if plan['normalization']=='per-original-primary':
            source=run['source']
            if source.get('model')=='saved phase-space replay':
                if not source.get('replay_all_forward_records'):raise ValueError('Per-primary combination requires complete forward-record replay')
                denominator=source.get('original_source_histories')
            else:denominator=run.get('actual_events')
            if not denominator or not np.isfinite(denominator) or denominator<=0:
                raise ValueError('A field is missing its original primary normalization')
        values=np.asarray(sitk.GetArrayViewFromImage(image),dtype=np.float64)
        relative=sitk.GetArrayViewFromImage(uncertainty)
        positive=values>0
        if (not np.isfinite(values).all() or np.any(values<0) or
                np.any(~np.isfinite(relative[positive])) or np.any(relative[positive]<0)):
            raise ValueError('A field has invalid dose or voxel uncertainty')
        scaled=values/denominator
        total+=field['weight']*scaled
        sigma=np.zeros_like(values);sigma[positive]=values[positive]*relative[positive]
        upper+=field['weight']/denominator*sigma
        individual=sitk.GetImageFromArray(scaled);individual.CopyInformation(reference)
        sitk.WriteImage(individual,str(folder/'native_dose.mhd'))
        (folder/'native_dose.json').write_text(json.dumps(dict(normalization=plan['normalization'],
            original_primary_denominator=denominator,field_weight=field['weight'],weight_applied=False,
            units=f'{unit} per original source primary' if plan['normalization']=='per-original-primary' else f'{unit} accumulated',
            coordinates='native CT' if ct else 'native box: X/Y from centre, Z from entrance; mm'),indent=2)+'\n')
        records.append(dict(name=field['name'],weight=field['weight'],original_primary_denominator=denominator,
            run=fingerprint(folder/'run.json'),dose=fingerprint(folder/'native_dose.mhd'),
            dose_pixels=fingerprint(folder/'native_dose.raw'),original_dose=fingerprint(folder/f'{name}_dose.mhd'),
            original_dose_pixels=fingerprint(folder/f'{name}_dose.raw'),command=field['command']))
    combined=sitk.GetImageFromArray(total);combined.CopyInformation(reference)
    sitk.WriteImage(combined,str(Path(output)/'combined_dose.mhd'))
    relative=np.divide(upper,total,out=np.zeros_like(total),where=total>0)
    error=sitk.GetImageFromArray(relative);error.CopyInformation(reference)
    sitk.WriteImage(error,str(Path(output)/'combined_uncertainty_upper_bound.mhd'))
    units=f'{unit} per original source primary, weighted across fields' if plan['normalization']=='per-original-primary' else f'{unit}, weighted accumulated simulation doses'
    return dict(**target_metadata,fields=records,dose_units=units,normalization=plan['normalization'],
        target_kind=plan['settings']['target'],
        weights_renormalized=False,combined_dose=fingerprint(Path(output)/'combined_dose.mhd'),
        combined_dose_pixels=fingerprint(Path(output)/'combined_dose.raw'),
        combined_uncertainty_bound=fingerprint(Path(output)/'combined_uncertainty_upper_bound.mhd'),
        scoring_grid=dict(size=list(reference.GetSize()),spacing_mm=list(reference.GetSpacing()),
            origin_mm=list(reference.GetOrigin()),direction=list(reference.GetDirection())),
        uncertainty='Sum of weighted marginal voxel standard errors is a covariance upper bound, not an exact plan uncertainty. Original phase-space generation uncertainty is not included. Zero scored dose does not establish zero true error.',
        coordinates='Native CT physical coordinates' if plan['settings']['target']=='ct' else 'Native box: X/Y from centre, Z from entrance; mm')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--plan',type=Path,required=True)
    parser.add_argument('--repo',type=Path,default=REPO)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--dry-run',action='store_true')
    parser.add_argument('--resume',action='store_true',help='Reuse completed fields and restart unfinished fields in this run folder')
    parser.add_argument('--prepare-only',action='store_true',
                        help='Split every field into native jobs without transport, to finish with efsim-run')
    args=parser.parse_args();repo=args.repo.expanduser().resolve();output=args.output.expanduser().resolve()
    if args.prepare_only and args.resume:parser.error('--prepare-only starts a new plan; it cannot be combined with --resume')
    plan=json.loads(args.plan.read_text());prepared=prepare(plan,repo,output)
    from .resume import inspect_resume,run_lock
    if args.dry_run:
        reused=inspect_resume(plan,prepared,output,repo,verify_inputs=False) if args.resume else set()
        print(json.dumps(dict(plan=plan,commands=prepared,reuse_fields=sorted(reused)),indent=2));return
    with run_lock(output):
        execute_plan(args,repo,output,plan,prepared)


def execute_plan(args,repo,output,plan,prepared):
    from .resume import inspect_resume,archive_attempts,read_report
    from minibeam.io.phase_space_cache import write_json
    reused=set();history=None
    if args.resume:
        reused=inspect_resume(plan,prepared,output,repo)
        previous=read_report(output/'run.json',tolerate_damage=True) or {}
        if previous.get('status')=='complete' and len(reused)==len(prepared):
            print('All fields and dose summation already completed; nothing to resume.',flush=True);return
        from .native_jobs import resumable_fields
        native=resumable_fields(prepared,reused)
        history=archive_attempts(output,prepared,reused,preserve=native)
    else:
        native=set()
        if (output/'run.json').exists():raise FileExistsError('Choose a fresh multiple-field result folder, or use --resume')
        if any(Path(field['output']).exists() for field in prepared):raise FileExistsError('A field output folder already exists; choose a fresh plan output')
    write_json(output/'plan.json',plan)
    report=dict(schema_version=1,kind='multi_field',target_kind=plan['settings']['target'],status='running',stage='transport',plan=plan,run=dict(fields=len(prepared)),fields=[],
        simulation_script=fingerprint(__file__),coordinate_implementation=fingerprint(Path(__file__).with_name('water_placement.py')))
    if args.resume:report['resume']=dict(reused_fields=sorted(reused),previous_attempt=history)
    report_path=output/'run.json'
    write_json(report_path,report)
    environment=dict(os.environ,PYTHONFAULTHANDLER='1',PYTHONPATH=os.pathsep.join(filter(None,[str(repo/'src'),os.environ.get('PYTHONPATH')])) )
    environment.setdefault('GLIBC_TUNABLES','glibc.rtld.optional_static_tls=2000000')
    try:
        for index,field in enumerate(prepared,1):
            folder=Path(field['output'])
            if field['name'] in reused:
                print(f'Reuse completed field {index}/{len(prepared)}: {field["name"]}',flush=True)
                report['fields'].append(dict(name=field['name'],status='complete',output=str(folder),reused=True))
                write_json(report_path,report)
                continue
            resuming_native=field['name'] in native
            folder.mkdir(exist_ok=resuming_native)
            command=field['command']
            if resuming_native:
                parser=argparse.ArgumentParser();arguments(parser)
                worker_count=parser.parse_args(command[2:]).job_workers
                command=[sys.executable,'-m','minibeam.simulation.native_jobs','resume',
                         '--output',str(folder),'--job-workers',str(worker_count)]
            else:
                if getattr(args,'prepare_only',False):command=[*command,'--prepare-only']
                (folder/'command.txt').write_text(shlex.join(command)+'\n')
            print(f'Field {index}/{len(prepared)}: {field["name"]}',flush=True)
            with (folder/'transport.log').open('a' if resuming_native else 'w') as log:
                returncode=run_logged(command,repo,environment,log,resource_path=folder/'process-resources.jsonl')
            if returncode:
                with (folder/'transport.log').open('rb') as log:
                    log.seek(max(0, log.seek(0, 2) - 12000))
                    print(log.read().decode(errors='replace'), flush=True)
                reason = f'exit code {returncode}' if returncode >= 0 else f'signal {signal.Signals(-returncode).name} ({returncode})'
                field_report = folder/'run.json'
                if field_report.is_file():
                    failed = json.loads(field_report.read_text())
                    if failed.get('status') != 'complete':
                        failed.setdefault('error', f'Transport process terminated with {reason}')
                        failed.update(status='failed', process_returncode=returncode)
                        write_json(field_report, failed)
                raise RuntimeError(f'{field["name"]} transport failed with {reason}; summation was not started. See {folder/"transport.log"}')
            report['fields'].append(dict(name=field['name'],status='prepared' if getattr(args,'prepare_only',False) else 'complete',output=str(folder)))
            write_json(report_path,report)
        if getattr(args,'prepare_only',False):
            report.update(status='prepared',stage='prepared',prepared_root=str(output),
                          prepared_fields=[dict(name=field['name'],weight=field['weight'],folder=Path(field['output']).name,
                                                settings=field['settings'],command=field['command'])
                                           for field in prepared])
            write_json(report_path,report)
            from minibeam.cluster import write_bundle
            bundle=write_bundle(output)
            print(f"Prepared {len(prepared)} fields as {bundle['jobs']} native jobs: {output}",flush=True)
            print(f"Next steps: {bundle['readme']}",flush=True)
            return
        summarize(plan,prepared,output,report,report_path)
    except Exception as error:
        report.update(status='failed',failed_stage=report['stage'],error=str(error));write_json(report_path,report);raise
    print('Completed weighted field plan:',output,flush=True)


def summarize(plan,prepared,output,report,report_path):
    """Sum the completed fields and apply the plan prescription."""
    from minibeam.io.phase_space_cache import write_json
    report['stage']='summation';write_json(report_path,report)
    report.update(combine(plan,prepared,output))
    from minibeam.analysis.prescription import requested_prescription
    request=requested_prescription(plan['settings'])
    if request:
        report['stage']='prescription'
        import SimpleITK as sitk
        from minibeam.analysis.prescription import prescription_for_image
        image=sitk.ReadImage(str(output/'combined_dose.mhd'))
        report.pop('prescription',None)
        report.update(prescription_for_image(image,request,report,output))
        if 'prescription' in report:
            report['prescription']['dose_filename']='combined_dose.mhd'
    from minibeam.analysis.output_calibration import run_record,DEFAULT_WORKING_POINT
    report['delivery_request']=dict(working_point=str(plan['settings'].get('working-point') or DEFAULT_WORKING_POINT))
    report['absolute_dose']=run_record(output/'combined_dose.mhd',report)
    report.update(status='complete',stage='complete')
    write_json(report_path,report)


def finalize_prepared(output):
    """Sum a prepared plan whose fields were finished elsewhere (efsim-run)."""
    from minibeam.io.phase_space_cache import write_json
    output=Path(output).resolve();report_path=output/'run.json'
    report=json.loads(report_path.read_text())
    if report.get('status')=='complete':
        print('This multiple-field plan is already complete.',flush=True);return
    plan=report['plan']
    prepared=[dict(name=field['name'],weight=field['weight'],output=str(output/field['folder']),
                   settings=field.get('settings',{}),command=field.get('command',[]))
              for field in report['prepared_fields']]
    report['fields']=[dict(name=field['name'],status='complete',output=field['output']) for field in prepared]
    try:
        summarize(plan,prepared,output,report,report_path)
    except Exception as error:
        report.update(status='failed',failed_stage=report['stage'],error=str(error));write_json(report_path,report);raise
    print('Completed weighted field plan:',output,flush=True)


if __name__=='__main__':main()
