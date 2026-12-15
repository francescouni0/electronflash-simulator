"""Full electronFLASH beamline from the lab archive, with the approved H/C/O material.

The original Gate-example source remains archived under vendor/electron_flash;
its historical outputs are not reinterpreted as this model.
"""
from pathlib import Path
from minibeam.io.runs import fingerprint
from .egs_machine import APPLICATORS_MM, SOURCE_SIGMA_MM, build_machine

FULL_APPLICATORS = {f'disc{diameter}':f'app{diameter}' for diameter in APPLICATORS_MM}


def validate_applicator(name, radius_override=None, particle='e-', spectrum=None):
    if name not in FULL_APPLICATORS:
        raise ValueError('Full beamline applicators are 10, 30, 40, 70 and 100 mm')
    if radius_override is not None:
        raise ValueError('The full beamline uses its physical applicator geometry; source radius is not an aperture override')
    if particle!='e-':
        raise ValueError('The full beamline launches electrons')
    if spectrum is not None:
        raise ValueError('Select the full-beamline energy spectrum; a disc-exit spectrum cannot replace its upstream source')


def add_full_machine(sim, applicator_name, exit_z_mm, events_per_thread, energy_mev=9,
                     geometry_profile='estimated-energy', applicator_length_mm=None,
                     applicator_bore_mm=None, applicator_material='reference'):
    validate_applicator(applicator_name)
    diameter=int(applicator_name.removeprefix('disc'))
    report=build_machine(sim,energy_mev=energy_mev,applicator_mm=diameter,
        exit_z_mm=exit_z_mm,events_per_thread=events_per_thread,teca_profile='hco',name='electronflash',
        geometry_profile=geometry_profile,applicator_length_mm=applicator_length_mm,
        applicator_bore_mm=applicator_bore_mm,applicator_material=applicator_material)
    report.update(model='electronFLASH full beamline',particle='e-',radius_mm=None,
        source_sigma_mm=SOURCE_SIGMA_MM,direction=[0.,0.,1.],applicator=FULL_APPLICATORS[applicator_name],
        applicator_geometry=dict(report['applicator_geometry'],status=report['energy_geometry']['validation_status']),
        source_event_count_api='total upstream histories in run metadata; source API adapted to installed Gate')
    files=[fingerprint(__file__),fingerprint(Path(__file__).with_name('egs_machine.py')),
        fingerprint(Path(__file__).with_name('energy_geometry.py')),
        report['source'],report['materials_file'],report['spectrum']['source']]
    return report,files
