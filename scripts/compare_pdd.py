"""Compare a scored water PDD with an explicitly selected CSV reference."""
import argparse
import json
from pathlib import Path

import numpy as np
import SimpleITK as sitk
from matplotlib.figure import Figure

from minibeam.analysis.water_box import roi_weights
from minibeam.analysis.article_profiles import distal_range
from minibeam.io.runs import fingerprint


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run',type=Path,required=True)
    parser.add_argument('--dose',type=Path,required=True)
    parser.add_argument('--reference',type=Path,required=True,help='CSV: depth_mm,relative_dose')
    parser.add_argument('--axis-x-roi-mm',type=float,nargs=2,required=True)
    parser.add_argument('--axis-y-roi-mm',type=float,nargs=2,required=True)
    parser.add_argument('--depth-roi-mm',type=float,nargs=2,required=True)
    parser.add_argument('--normalization',choices=('peak','at-depth'),required=True)
    parser.add_argument('--normalization-depth-mm',type=float)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    run=json.loads((args.run/'run.json').read_text())
    if (run.get('status')!='complete' or run.get('kind') not in ('water_box','slab')
            or run.get('target_material', {}).get('id', 'water') != 'water'):
        raise ValueError('Select a completed water dose run')
    image=sitk.ReadImage(str(args.dose));g=run['geometry']
    size=np.asarray(image.GetSize());spacing=np.asarray(image.GetSpacing())
    center=np.asarray(image.TransformContinuousIndexToPhysicalPoint(((size-1)/2).tolist()))
    expected=[0.,0.,g['phantom_z_mm']]
    if (image.GetDimension()!=3 or not np.allclose(image.GetDirection(),np.eye(3).ravel())
            or not np.allclose(size*spacing,g['phantom_size_mm']) or not np.allclose(center,expected,atol=1e-5)):
        raise ValueError('Dose physical coordinates do not match the selected on-axis water run')
    dose=sitk.GetArrayViewFromImage(image)
    if not np.isfinite(dose).all() or np.any(dose<0):raise ValueError('Dose must be finite and nonnegative')
    x=(np.arange(size[0])-(size[0]-1)/2)*spacing[0]
    y=(np.arange(size[1])-(size[1]-1)/2)*spacing[1]
    z=(np.arange(size[2])+.5)*spacing[2]
    wx=roi_weights(args.axis_x_roi_mm,x,spacing[0],'PDD x')
    wy=roi_weights(args.axis_y_roi_mm,y,spacing[1],'PDD y')
    roi_weights(args.depth_roi_mm,z,spacing[2],'PDD depth')
    selected=(z>=args.depth_roi_mm[0])&(z<=args.depth_roi_mm[1])
    raw=np.einsum('zyx,y,x->z',dose,wy,wx,optimize=True)[selected];z=z[selected]
    if z.size<2:raise ValueError('Depth ROI must contain at least two depth samples')
    reference=np.genfromtxt(args.reference,delimiter=',',names=True)
    if reference.dtype.names!=('depth_mm','relative_dose'):raise ValueError('Reference columns must be depth_mm,relative_dose')
    rz=np.atleast_1d(reference['depth_mm']);rd=np.atleast_1d(reference['relative_dose'])
    if (len(rz)<2 or not np.isfinite([rz,rd]).all() or np.any(np.diff(rz)<=0) or np.any(rd<0)):
        raise ValueError('Reference needs increasing finite depths and finite nonnegative dose')
    reference_roi=(rz>=args.depth_roi_mm[0])&(rz<=args.depth_roi_mm[1]);rz=rz[reference_roi];rd=rd[reference_roi]
    if len(rz)<2:raise ValueError('Depth ROI must contain at least two reference samples')
    def normalize(depth,values):
        if args.normalization=='peak':factor=float(values.max())
        else:
            d=args.normalization_depth_mm
            if d is None or not np.isfinite(d) or not depth[0]<=d<=depth[-1]:
                raise ValueError('Normalization depth must lie within both sampled depth ranges')
            factor=float(np.interp(d,depth,values))
        if factor<=0:raise ValueError('Cannot normalize zero dose')
        return values/factor*100.,factor
    pdd,scale=normalize(z,raw);rpdd,rscale=normalize(rz,rd)
    common=(rz>=z[0])&(rz<=z[-1]);cz=rz[common]
    if len(cz)<2:raise ValueError('Reference and simulation do not have enough common depth support')
    interpolated=np.interp(cz,z,pdd);residual=interpolated-rpdd[common]
    provenance=args.reference.with_suffix('.json')
    reference_provenance=json.loads(provenance.read_text()) if provenance.is_file() else None
    calibration=(reference_provenance or {}).get('depth_calibration',{})
    offset=float(calibration.get('offset_mm',0.)) if calibration.get('applied_to_csv') else 0.
    report=dict(status='shape comparison; no absolute-dose or cross-code agreement claim',
        run=fingerprint(args.run/'run.json'),dose=fingerprint(args.dose),reference=fingerprint(args.reference),
        reference_provenance=reference_provenance,
        reference_depth_calibration=calibration or None,
        common_reference_depth_range_mm=[float(cz[0]),float(cz[-1])],
        model_revision=run.get('components',{}).get('model_revision'),source=run.get('source'),physics=run.get('physics'),
        roi=dict(x_mm=args.axis_x_roi_mm,y_mm=args.axis_y_roi_mm,depth_mm=args.depth_roi_mm,
            coordinates='x/y from water centre; depth from water entrance; fractional voxel overlap for transverse means'),
        normalization=dict(mode=args.normalization,depth_mm=args.normalization_depth_mm,simulated_scale_Gy=scale,reference_scale=rscale),
        transported_events=run.get('actual_events'),event_units=run.get('run',{}).get('event_units'),
        sampled_Dmax_mm=float(z[np.argmax(raw)]),reference_sampled_Dmax_mm=float(rz[np.argmax(rd)]),
        range_interpretation='First distal crossings of the unsmoothed curves; sampled-maximum normalization and range crossings may be noise-sensitive',
        rmse_percentage_points=float(np.sqrt(np.mean(residual**2))),
        simulated_R90_mm=distal_range(z,raw,.9),simulated_R80_mm=distal_range(z,raw,.8),
        reference_R90_mm=distal_range(rz,rd,.9),reference_R80_mm=distal_range(rz,rd,.8),
        excluded_reference_depths_mm=rz[~common].tolist(),
        uncertainty='Voxel uncertainty/covariance is not propagated into PDD or range uncertainty')
    args.output.mkdir(parents=True,exist_ok=True)
    if (args.output/'report.json').exists():raise FileExistsError('Choose a fresh comparison output directory')
    roi_values=[*args.axis_x_roi_mm,*args.axis_y_roi_mm,*args.depth_roi_mm]
    roi_columns='roi_x_min_mm,roi_x_max_mm,roi_y_min_mm,roi_y_max_mm,roi_depth_min_mm,roi_depth_max_mm'
    def export_csv(name,columns,header):
        rows=np.column_stack(columns)
        np.savetxt(args.output/name,np.column_stack((rows,np.tile(roi_values,(len(rows),1)))),delimiter=',',header=header+','+roi_columns,comments='')
    export_csv('simulation-pdd.csv',(z,raw,pdd),'depth_mm,mean_dose_Gy,pdd_percent')
    export_csv('reference-pdd.csv',(rz,rz-offset,rd,rpdd),'physical_depth_mm,stored_scan_depth_mm,relative_reading,pdd_percent')
    export_csv('comparison.csv',(cz,interpolated,rpdd[common],residual),'depth_mm,simulation_percent,reference_percent,residual_percentage_points')
    (args.output/'report.json').write_text(json.dumps(report,indent=2)+'\n')
    figure=Figure(figsize=(9,7),layout='constrained');axes=figure.subplots(2,1,sharex=True)
    reference_label='Selected legacy reference'+(f' (scan depth {offset:+g} mm)' if offset else '')
    axes[0].plot(z,pdd,label='Gate water dose');axes[0].plot(rz,rpdd,'o',ms=3,label=reference_label)
    axes[0].set(ylabel='PDD (%)');axes[0].legend();axes[0].grid(alpha=.2)
    axes[1].plot(cz,residual);axes[1].axhline(0,color='gray',lw=.7)
    axes[1].set(xlabel='Depth from water entrance (mm)',ylabel='Difference (percentage points)');axes[1].grid(alpha=.2)
    figure.suptitle(f"PDD · x {args.axis_x_roi_mm} mm · y {args.axis_y_roi_mm} mm\nDepth ROI {args.depth_roi_mm} mm · normalization: {args.normalization}")
    figure.savefig(args.output/'pdd.png',dpi=180)
    print(args.output)


if __name__=='__main__':main()
