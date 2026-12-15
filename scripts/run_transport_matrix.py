#!/usr/bin/env python3
"""Prepare explicit validation jobs; execute only selected cases or a small shared-input smoke check."""
import argparse
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from minibeam.io.egs_phase_space import write_native,export_root


def prepare_smoke(output,histories):
    if histories<1:raise ValueError('Histories must be positive')
    output.mkdir(parents=True,exist_ok=True)
    rng=np.random.default_rng(20261102)
    particles=dict(KineticEnergy=np.full(histories,9.),Weight=np.ones(histories),PDGCode=np.full(histories,11),
        PrePosition_X=rng.uniform(-20,20,histories),PrePosition_Y=rng.uniform(-20,20,histories),
        PrePosition_Z=np.full(histories,-.1),PreDirection_X=np.zeros(histories),PreDirection_Y=np.zeros(histories),
        PreDirection_Z=np.ones(histories),OriginalHistoryID=np.arange(histories))
    phase=output/'common.egsphsp1'
    write_native(phase,particles,histories)
    export_root(phase,output/'common.root',-.1,'post-collimator')
    folder=output/'egs-home/dosxyznrc';folder.mkdir(parents=True)
    template=(ROOT/'configs/transport-smoke.egsinp').read_text()
    (folder/'smoke.egsinp').write_text(template.format(phase_space=phase,histories=histories))
    contract=dict(geometry=dict(water_bounds_mm=[[-50,-50,0],[50,50,100]]),
        materials=dict(target='water, density 1 g/cm3; archived elemental fractions'),
        source_distribution=dict(phase_space=str(phase),kinetic_energy_MeV=9,plane_z_mm=-.1),
        scoring=dict(size_xyz=[80,80,80],spacing_mm=[1.25]*3),coordinates='Explicit common Cartesian XYZ in mm')
    beam=dict(origin_mm=[0,0,0],direction=[0,0,1],u_direction=[1,0,0],depth_range_mm=[.625,99.375],
        depth_step_mm=1.25,sampling_step_mm=1.25,pdd_roi=dict(shape='disk',radius_mm=5),
        profile_depths_mm=[10,20,30],profile_range_mm=[-30,30],profile_band_mm=5)
    case=dict(name='shared-water-smoke',family='broad',analysis_roi_mm=[[-50,-50,0],[50,50,100]],beam_sampling=beam,
        gate=dict(dose=str(output/'gate/water/phantom_dose.mhd'),run=str(output/'gate/water/run.json'),normalization='accumulated',contract=contract),
        egs=dict(dose=dict(path=str(folder/'smoke.3ddose'),coordinate_system='LPS'),normalization='per_original_primary',contract=contract,zero_high_uncertainty_voxels=True),
        criterion='article_broad_3percent_3mm')
    (output/'comparison.json').write_text(json.dumps(dict(cases=[case]),indent=2)+'\n')
    return folder


def fixtures(output):
    import SimpleITK as sitk
    folder=output/'fixtures';folder.mkdir(parents=True,exist_ok=True)
    for name in ('water','air-water','water-bone'):
        values=np.zeros((40,40,40),np.int16)
        if name=='air-water':values[:10]=-1000
        if name=='water-bone':values[20:30]=1000
        image=sitk.GetImageFromArray(values);image.SetSpacing((1.25,)*3);image.SetOrigin((-24.375,-24.375,.625))
        sitk.WriteImage(image,str(folder/(name+'.mhd')))
    mask=sitk.GetImageFromArray(np.ones((40,40,40),np.uint8));mask.CopyInformation(image)
    sitk.WriteImage(mask,str(folder/'body.mhd'))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--config',type=Path,default=ROOT/'configs/transport-validation-matrix.json')
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--case',action='append',default=[])
    p.add_argument('--all',action='store_true')
    p.add_argument('--engine',choices=('gate','both'),default='both')
    p.add_argument('--execute',action='store_true')
    p.add_argument('--smoke',action='store_true',help='Prepare the deterministic common-incident water check')
    p.add_argument('--histories',type=int,default=1000)
    p.add_argument('--egs-root',type=Path,default=Path.home()/'EGSnrc')
    p.add_argument('--prepare-fixtures',action='store_true')
    args=p.parse_args();output=args.output.expanduser().resolve()
    if args.smoke:
        folder=prepare_smoke(output,args.histories)
        executable=shutil.which('dosxyznrc')
        if not executable:executable=str(args.egs_root/'egs_home/bin/linux/dosxyznrc')
        commands=[[executable,'-e',str(output/'egs-home')+'/', '-H',str(args.egs_root/'HEN_HOUSE')+'/', '-i','smoke','-p','700icru','-o','smoke'],
            [sys.executable,str(ROOT/'simulations/egs_article.py'),'--source-model','phase-space','--phase-space',str(output/'common.root'),
             '--phase-space-stage','post-collimator','--target','water','--clearance-mm','0.1','--output',str(output/'gate')],
            [sys.executable,str(ROOT/'scripts/validate_transport.py'),'compare','--config',str(output/'comparison.json'),'--output',str(output/'comparison')]]
        for command in commands:
            print(shlex.join(command),flush=True)
            if args.execute:
                env=dict(os.environ);env['PYTHONPATH']=str(ROOT/'src');env.setdefault('GLIBC_TUNABLES','glibc.rtld.optional_static_tls=2000000')
                subprocess.run(command,cwd=folder if command is commands[0] else ROOT,env=env,check=True)
        return
    config=json.loads(args.config.read_text());cases=config['cases']
    if args.case:
        known={case['name'] for case in cases}
        if not set(args.case)<=known:p.error('Unknown case name')
        cases=[case for case in cases if case['name'] in args.case]
    if args.execute and not (args.case or args.all):p.error('Execution requires --case NAME or --all; default only lists commands')
    output.mkdir(parents=True,exist_ok=True)
    if args.prepare_fixtures:fixtures(output)
    report=[]
    for case in cases:
        jobs=[]
        for engine in ('gate','egs'):
            command=case.get(engine+'_command')
            if command:
                command=[part.format(python=sys.executable,repo=str(ROOT),output=str(output)) for part in command]
                jobs.append((engine,command));print(case['name'],engine,shlex.join(command))
        complete=bool(case.get('gate_command') and case.get('egs_command'))
        if args.execute and (complete or args.engine=='gate'):
            for engine,command in jobs:
                if engine=='egs' and args.engine=='gate':continue
                subprocess.run(command,cwd=ROOT,check=True)
        report.append(dict(name=case['name'],status='unvalidated',commands=jobs,
                           reason='Run scripts do not certify agreement; compare matched references explicitly' if complete else 'Matched EGS reference job is not configured'))
    (output/'matrix_plan.json').write_text(json.dumps(report,indent=2)+'\n')

if __name__=='__main__':main()
