"""Analyze saved historical staged open-field runs; no new transport."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
import json
import os
from pathlib import Path
import shlex
import subprocess
import sys
import time

REPO = Path(__file__).resolve().parents[1]


def save_json(path, value):
    temporary = path.with_suffix('.tmp')
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False)+'\n')
    temporary.replace(path)


def analyze(folder, study, output=None):
    import numpy as np
    import SimpleITK as sitk
    import uproot
    from minibeam.analysis.article_profiles import sample_beam, lateral_coverage
    from minibeam.analysis.phase_space import distributions
    from minibeam.simulation.phase_space_source import original_histories
    from minibeam.io.runs import fingerprint

    water = folder/'water'
    run = json.loads((water/'run.json').read_text())
    head = json.loads((folder/'head/run.json').read_text())
    settings = json.loads((folder/'settings.json').read_text())
    histories = original_histories(run)
    if run['status'] != 'complete' or head['actual_events'] != study.events or histories != study.events:
        raise ValueError('Requested original histories were not completed and preserved')
    if settings['field_mode'] != 'open' or not run['source']['replay_all_forward_records']:
        raise ValueError('Study requires no jaws and complete incident phase-space replay')
    if settings['water_size_mm'] != [200.,200.,200.] or settings['dose_spacing_mm'] != [1.25,1.25,1.25]:
        raise ValueError('Existing case does not match the study water geometry and voxel dimensions')
    image = sitk.ReadImage(str(water/'phantom_dose.mhd'))
    if not np.allclose(image.GetDirection(), np.eye(3).ravel()):
        raise ValueError('This study expects axis-aligned water dose')
    front = run['geometry']['water_entrance_mm']
    spacing = image.GetSpacing()
    size = image.GetSize()
    selected = dict(origin_mm=front, direction=[0,0,1], u_direction=[1,0,0],
        pdd_roi=dict(shape='disk', radius_mm=study.pdd_radius_mm),
        depth_range_mm=[spacing[2]/2, size[2]*spacing[2]-spacing[2]/2],
        depth_step_mm=spacing[2], sampling_step_mm=study.sampling_step_mm,
        profile_range_mm=[-size[0]*spacing[0]/2+spacing[0]/2, size[0]*spacing[0]/2-spacing[0]/2],
        profile_band_mm=study.profile_band_mm, profile_depths_mm=[])
    origin = np.array(image.GetOrigin())
    roi = [origin.tolist(), (origin+(np.array(size)-1)*spacing).tolist()]
    sampled = sample_beam(image, selected, roi)
    pdd = sampled['dose_Gy']/histories
    if not np.isfinite(pdd).all() or pdd.max() <= 0:
        raise ValueError('Expected finite positive water dose')
    dmax = float(sampled['depth_mm'][np.argmax(pdd)])
    selected['profile_depths_mm'] = sorted(set([dmax, 10., 30., 50., 100.]))
    sampled = sample_beam(image, selected, roi)
    output = folder/'analysis' if output is None else output
    output.mkdir(parents=True,exist_ok=True)
    np.savetxt(output/'pdd.csv', np.column_stack([sampled['depth_mm'],pdd,pdd/pdd.max()*100,
        np.full_like(pdd,study.pdd_radius_mm),np.full_like(pdd,front[0]),np.full_like(pdd,front[1]),np.full_like(pdd,front[2])]),
        delimiter=',', header='depth_mm,dose_Gy_per_original_history,pdd_percent,pdd_roi_radius_mm,roi_center_x_mm,roi_center_y_mm,water_entrance_z_mm', comments='')
    width = None
    for profile in sampled['profiles']:
        values = profile['dose_Gy']/histories
        depth = profile['requested_depth_mm']
        normalized = values/values.max()*100 if values.max()>0 else np.zeros_like(values)
        np.savetxt(output/f'profile-depth-{depth:g}mm.csv',
            np.column_stack([sampled['profile_position_mm'],values,normalized,
                np.full_like(values,depth),np.full_like(values,study.profile_band_mm),np.full_like(values,front[1]),np.full_like(values,front[2])]), delimiter=',',
            header='x_mm,dose_Gy_per_original_history,profile_percent,depth_mm,averaging_band_mm,band_center_y_mm,water_entrance_z_mm', comments='')
        if depth == dmax:
            width = lateral_coverage(sampled['profile_position_mm'],values,.5)['width_mm']
    _, phase = distributions(folder/'head/applicator_exit.root', np.linspace(0,40,161),
        np.linspace(0,90,91), np.linspace(-100,100,81), np.linspace(-90,90,91))
    electron = phase['species'].get('11',{})
    photons = phase['species'].get('22',{})
    with (folder/'head/applicator_exit.root').open('rb') as stream, uproot.open(stream) as file:
        tree=next(t for t in file.values() if hasattr(t,'num_entries'))
        data=tree.arrays(['EventID','TrackID','PDGCode','Weight','KineticEnergy',
                         'PreDirection_Z','PrePosition_X','PrePosition_Y'],library='np')
    forward=data['PreDirection_Z']>0
    inside_aperture=forward & (data['PrePosition_X']**2+data['PrePosition_Y']**2 <= (settings['applicator_mm']/2)**2)
    core_electrons=inside_aperture & (data['PDGCode']==11)
    core_weight=float(data['Weight'][core_electrons].sum())
    core_mean=float(np.sum(data['Weight'][core_electrons]*data['KineticEnergy'][core_electrons])/core_weight) if core_weight else None
    pairs=np.rec.fromarrays([data['EventID'][forward],data['TrackID'][forward]],names='event,track')
    repeated=int(forward.sum())-len(np.unique(pairs))
    record = dict(case=folder.name, energy_MeV=settings['energy_mev'], applicator_mm=settings['applicator_mm'],
        original_histories=histories, replayed_records=run['actual_events'],
        head_threads=head['run']['threads'], replay_threads=run['run']['threads'],
        electron_crossing_weight_per_history=electron.get('weight',0.)/histories,
        photon_crossing_weight_per_history=photons.get('weight',0.)/histories,
        mean_exit_electron_energy_MeV=electron.get('mean_energy_MeV'),
        aperture_electron_weight_per_history=core_weight/histories,
        mean_aperture_electron_energy_MeV=core_mean,
        repeated_forward_crossings=repeated,
        dmax_mm=dmax, R90_mm=sampled['R90_mm'], R80_mm=sampled['R80_mm'],
        central_roi_max_Gy_per_history=float(pdd.max()), profile_dmax_fwhm_mm=width,
        pdd_roi_radius_mm=study.pdd_radius_mm,profile_band_mm=study.profile_band_mm,
        sampling_step_mm=study.sampling_step_mm,dose_voxel_x_mm=spacing[0],dose_voxel_y_mm=spacing[1],dose_voxel_z_mm=spacing[2])
    save_json(output/'report.json',dict(measurements=record, analysis_roi_mm=roi, beam_sampling=selected,
        phase_space=phase, requested_original_histories=study.events,
        phase_aperture_roi=dict(shape='disk',center_xy_mm=[0,0],radius_mm=settings['applicator_mm']/2),
        phase_crossing_note='Whole-plane moments include the off-aperture halo. Aperture moments use the nominal exit aperture disk. Repeated forward history/track pairs are reported; replay retains all recorded forward crossings.',
        normalization='Accumulated physical Gy / original upstream electron histories; no D95 scaling',
        uncertainty='ROI covariance across descendants is unavailable after particle replay; no ROI uncertainty or convergence claim',
        validation_status='OpenGATE results only; no matched experimental or EGS reference supplied',
        implementation=fingerprint(__file__), dose=fingerprint(water/'phantom_dose.mhd')))
    return record


def summarize(root, rows, states):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import numpy as np
    save_json(root/'status.json', states)
    if not rows:
        (root/'results.md').write_text('No completed million-history cases yet. See status.json and individual transport.log files.\n')
        return
    rows = sorted(rows, key=lambda r:(r['energy_MeV'],r['applicator_mm']))
    with (root/'measurements.csv').open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    energies=sorted(set(r['energy_MeV'] for r in rows))
    columns=min(2,len(energies))
    panels=(len(energies)+columns-1)//columns
    roi_note=f"PDD: {rows[0]['pdd_roi_radius_mm']:g} mm-radius disk; profiles: {rows[0]['profile_band_mm']:g} mm-wide band; dose voxels: 1.25 mm"
    for filename, column, ylabel in [('pdd-normalized.png',2,'Central ROI depth dose (%)'),
                                     ('pdd-per-history.png',1,'Central ROI dose (Gy / original history)')]:
        fig, axes=plt.subplots(panels,columns,figsize=(7*columns,3.6*panels),squeeze=False)
        for energy,ax in zip(energies,axes.flat):
            for row in (r for r in rows if r['energy_MeV']==energy):
                curve=np.loadtxt(root/row['case']/'analysis/pdd.csv',delimiter=',',skiprows=1)
                ax.plot(curve[:,0],curve[:,column],label=f"{row['applicator_mm']} mm")
            ax.set(xlabel='Depth from water entrance (mm)',ylabel=ylabel,title=f'{energy} MeV nominal spectrum')
            ranges=[r['R80_mm'] for r in rows if r['energy_MeV']==energy and r['R80_mm'] is not None]
            if ranges:ax.set_xlim(0,min(200,np.ceil(1.5*max(ranges)/10)*10))
            ax.grid(alpha=.25)
            ax.legend(title='Applicator')
        for ax in axes.flat[len(energies):]:ax.set_visible(False)
        fig.suptitle(roi_note,fontsize=11)
        fig.tight_layout()
        fig.savefig(root/filename,dpi=150)
        plt.close(fig)
    fig,axes=plt.subplots(panels,columns,figsize=(7*columns,3.6*panels),squeeze=False)
    for energy,ax in zip(energies,axes.flat):
        for row in (r for r in rows if r['energy_MeV']==energy):
            curve=np.loadtxt(root/row['case']/f"analysis/profile-depth-{row['dmax_mm']:g}mm.csv",delimiter=',',skiprows=1)
            ax.plot(curve[:,0],curve[:,1],label=f"{row['applicator_mm']} mm; depth {row['dmax_mm']:g} mm")
        ax.set(xlabel='Physical x (mm)',ylabel='Dose (Gy / original history)',title=f'{energy} MeV · profiles at each PDD maximum')
        ax.grid(alpha=.25)
        ax.legend(fontsize=8)
    for ax in axes.flat[len(energies):]:ax.set_visible(False)
    fig.suptitle(roi_note,fontsize=11)
    fig.tight_layout()
    fig.savefig(root/'profiles-at-dmax.png',dpi=150)
    for ax in axes.flat[:len(energies)]:ax.set_yscale('log')
    fig.savefig(root/'profiles-at-dmax-log.png',dpi=150)
    plt.close(fig)
    lines=['# OpenGATE open-field study','',f'{len(rows)}/{len(states["cases"])} cases completed; each uses {rows[0]["original_histories"]:,} original upstream electron histories.',
        '', 'No jaws. Water: 200 × 200 × 200 mm; voxels: 1.25 mm isotropic. Gap: 1 mm from recorded plane.',
        'Full ROI selections are saved in each analysis/report.json. Raw per-history dose and normalized PDD are exported separately.',
        'These are simulation estimates, not evidence of agreement with EGS or measurements. No ROI uncertainty/convergence claim is made.',
        '', '| Energy (MeV) | Applicator (mm) | Whole-plane e− weight / history | Mean aperture e− energy (MeV) | Dmax (mm) | R90 (mm) | R80 (mm) |',
        '|---|---|---|---|---|---|---|']
    for r in rows:
        keys=('energy_MeV','applicator_mm','electron_crossing_weight_per_history','mean_aperture_electron_energy_MeV','dmax_mm','R90_mm','R80_mm')
        formats=('g','g','.3f','.2f','.1f','.1f','.1f')
        lines.append('| '+' | '.join('unavailable' if r[k] is None else format(r[k],f) for k,f in zip(keys,formats))+' |')
    lines.extend(['','![Normalized PDD](pdd-normalized.png)','','![Dose per original history](pdd-per-history.png)','','![Profiles at Dmax](profiles-at-dmax.png)','','![Profile tails, logarithmic scale](profiles-at-dmax-log.png)',''])
    (root/'results.md').write_text('\n'.join(lines))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=Path('runs/openfield-million'))
    parser.add_argument('--report-output',type=Path,help='Write analysis separately, for a snapshot while another batch is running')
    parser.add_argument('--events',type=int,default=1000000)
    parser.add_argument('--energies',type=int,nargs='+',choices=(7,9,12,15,20,25,30),default=[9,7,12,15,20,25,30])
    parser.add_argument('--applicators',type=int,nargs='+',choices=(10,30,40,70,100),default=[30,10,40,70,100])
    parser.add_argument('--threads',type=int,default=4)
    parser.add_argument('--jobs',type=int,default=2)
    parser.add_argument('--pdd-radius-mm',type=float,default=2.)
    parser.add_argument('--profile-band-mm',type=float,default=5.)
    parser.add_argument('--sampling-step-mm',type=float,default=.625,help='Physical ROI quadrature step; interpolates the scored 1.25 mm grid')
    parser.add_argument('--execute',action='store_true',help='Run incomplete cases; otherwise summarize existing outputs only')
    args=parser.parse_args()
    if args.execute:
        parser.error('Historical staged results only. Use simulations/electronflash.py for the current coupled H/C/O model; choose a fresh output folder.')
    if args.events<=0 or args.threads<=0 or args.jobs<=0 or args.events%args.threads:
        parser.error('Positive histories/threads/jobs required, and histories must divide exactly across head threads')
    if not 0<args.pdd_radius_mm<=min(args.applicators)/2 or not 0<=args.profile_band_mm<=200:
        parser.error('PDD radius must fit the smallest applicator; profile band must be within the water box')
    if not 0<args.sampling_step_mm<=args.pdd_radius_mm:
        parser.error('Sampling step must be positive and no greater than the PDD ROI radius')
    if len(set(args.energies))!=len(args.energies) or len(set(args.applicators))!=len(args.applicators):
        parser.error('Each energy and applicator must appear once')
    root=args.output.resolve()
    root.mkdir(parents=True,exist_ok=True)
    report_root=root if args.report_output is None else args.report_output.resolve()
    report_root.mkdir(parents=True,exist_ok=True)
    states=dict(events_per_case=args.events,mode='transport_and_analysis' if args.execute else 'analysis_only',
        runner_pid=os.getpid(),started_at=time.strftime('%Y-%m-%dT%H:%M:%S%z'),
        jobs=args.jobs,head_threads_per_case=args.threads,cases={},
        simulation_directory=str(root),report_directory=str(report_root),
        analysis=dict(pdd_roi_radius_mm=args.pdd_radius_mm,profile_band_mm=args.profile_band_mm,sampling_step_mm=args.sampling_step_mm))
    rows=[]

    def run(energy,applicator,index):
        folder=root/f'{energy}MeV-app{applicator}'
        command=[sys.executable,str(REPO/'simulations/electronflash.py'),'--field-mode','open','--target','water',
            '--energy-mev',str(energy),'--applicator-mm',str(applicator),'--events',str(args.events),
            '--threads',str(args.threads),'--water-size-mm','200','200','200','--dose-spacing-mm','1.25','1.25','1.25',
            '--seed',str(20261102+index),'--output',str(folder)]
        manifest=folder/'workflow.json'
        status=json.loads(manifest.read_text())['status'] if manifest.is_file() else 'missing'
        if status=='running':
            return folder,None,'already running; not restarted'
        if args.execute and status!='complete':
            if manifest.is_file():
                raise ValueError(f'Refusing to overwrite {folder}; preserve/remove the failed folder explicitly before retrying')
            folder.mkdir(parents=True,exist_ok=True)
            (folder/'command.txt').write_text(shlex.join(command)+'\n')
            environment=dict(os.environ,PYTHONPATH=str(REPO/'src'),GLIBC_TUNABLES=os.environ.get('GLIBC_TUNABLES','glibc.rtld.optional_static_tls=2000000'))
            print('Starting',folder.name,flush=True)
            with (folder/'transport.log').open('w') as log:
                process=subprocess.run(command,cwd=REPO,env=environment,stdout=log,stderr=subprocess.STDOUT)
            if process.returncode:
                return folder,None,f'failed (exit {process.returncode}); see transport.log'
            status='complete'
        if status=='complete':
            return folder,analyze(folder,args,report_root/folder.name/'analysis'),'complete'
        return folder,None,status

    cases=[(energy,app,index) for index,(energy,app) in enumerate((e,a) for e in args.energies for a in args.applicators)]
    states['cases']={f'{e}MeV-app{a}':'queued' for e,a,_ in cases}
    summarize(report_root,rows,states)
    with ThreadPoolExecutor(max_workers=args.jobs) as executor:
        tasks={executor.submit(run,*case):case for case in cases}
        for future in as_completed(tasks):
            energy,app,_=tasks[future]
            name=f'{energy}MeV-app{app}'
            try:
                folder,row,status=future.result()
            except Exception as error:
                row,status=None,f'failed: {error}'
            if row is not None:rows.append(row)
            states['cases'][name]=status
            summarize(report_root,rows,states)
            print(name,status,flush=True)
    # A case launched separately before this batch may have finished meanwhile.
    for name,status in list(states['cases'].items()):
        manifest=root/name/'workflow.json'
        if status.startswith('already running') and json.loads(manifest.read_text())['status']=='complete':
            rows.append(analyze(root/name,args,report_root/name/'analysis'))
            states['cases'][name]='complete'
    states['finished_at']=time.strftime('%Y-%m-%dT%H:%M:%S%z')
    summarize(report_root,rows,states)
    if any(value.startswith('failed') for value in states['cases'].values()):
        raise SystemExit(1)


if __name__=='__main__':
    main()
