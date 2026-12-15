"""Export native-structure DVHs from existing dose without running transport."""
import argparse
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('dose',type=Path,help='Existing run directory or dose image')
    parser.add_argument('--structures',nargs='+',help='Exact structure names; omitted selects all')
    parser.add_argument('--interpolation',choices=('linear','nearest'),default='linear')
    parser.add_argument('--output',type=Path,required=True,help='New analysis folder, separate from simulation outputs')
    parser.add_argument('--slices',action='store_true',help='Also load native CT and plot its slices')
    parser.add_argument('--reference', default='auto', help='auto: Body Dmax; with a Body mask, global and other structure references are disabled')
    parser.add_argument('--show-air', action='store_true', help='Show dose outside Body on slice plots')
    args=parser.parse_args()
    from minibeam.analysis.dose_view import DoseResult,plot_dvhs,plot_slices
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    import numpy as np
    output=args.output.expanduser().resolve();output.mkdir(parents=True,exist_ok=False)
    result=DoseResult(args.dose,ROOT,load_anatomy=args.slices,structure_names=args.structures)
    records=result.dvhs(args.structures,interpolation=args.interpolation)
    if args.structures and set(args.structures)-{r['name'] for r in records}:
        parser.error('Some requested structure names were not found')
    references = result.normalization_references()
    reference_name = result.default_reference if args.reference == 'auto' else (
        'Global scored Dmax (includes air)' if args.reference == 'global' else args.reference+' Dmax (native linear)')
    if reference_name not in references:
        parser.error('With a Body mask, use --reference auto or its exact structure name; normalization must be inside Body')
    reference = references[reference_name] or 1.
    report=dict(dose=str(result.path),dose_units=result.units,reference_dose_saved_units=reference,
                normalization_reference=reference_name,
                slice_display_clipped_to_body=args.slices and not args.show_air and result.body is not None,
                prescription_applied=False,scored_spacing_mm=list(result.image.GetSpacing()),
                interpolation=args.interpolation,notes=result.notes,
                regions=[{k:v for k,v in record.items() if k!='curve'} for record in records])
    (output/'dvh.json').write_text(json.dumps(report,indent=2)+'\n')
    for index,record in enumerate(records):
        if 'curve' in record:
            np.savetxt(output/f'dvh-{index:02}.csv',record['curve'],delimiter=',',
                       header='dose_saved_units,volume_percent,volume_cc',comments='')
    figure=plot_dvhs(records,reference,relative=True)
    FigureCanvasAgg(figure);figure.savefig(output/'dvh.png',dpi=160)
    if args.slices:
        display=result.display_image
        entry=next((e for e in result.structures if e['native_mask'] is not None
                    and (not args.structures or e['name'] in args.structures)),None)
        if entry is not None:
            mask=entry['native_mask'];point=mask.TransformContinuousIndexToPhysicalPoint([(n-1)/2 for n in mask.GetSize()])
            indices=np.rint(display.TransformPhysicalPointToContinuousIndex(point)).astype(int)
        else:indices=(np.asarray(display.GetSize())-1)//2
        figure=plot_slices(result,indices,reference=reference,interpolation=args.interpolation,
                           clip_to_body=not args.show_air)
        FigureCanvasAgg(figure);figure.savefig(output/'native-ct-dose.png',dpi=160)
    for record in report['regions']:print(json.dumps(record))
    print('Saved:',output)


if __name__=='__main__':main()
