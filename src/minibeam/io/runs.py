"""One output convention for transport simulations."""
import json
from pathlib import Path

from .datasets import fingerprint as fingerprint
from .phase_space_cache import write_json


def prepare_output(path):
    """Create the run folder, keeping placement files and other existing contents."""
    path = Path(path).expanduser().resolve()
    path.mkdir(parents=True, exist_ok=True)
    return path


def ct_run_folder(path):
    """Accept a combined beam/CT workflow folder or a standalone CT run."""
    path = Path(path).expanduser().resolve()
    if (path / "ct" / "run.json").is_file():
        return path / "ct"
    if (path / "run.json").is_file():
        return path
    raise FileNotFoundError(f"No CT run.json found in {path} or {path / 'ct'}. Select a completed CT run.")


def run_simulation(simulation, metadata, output, start_new_process=True, transport=None):
    path = Path(output) / "run.json"
    metadata["status"] = "running"
    write_json(path, metadata)
    try:
        if transport is None:
            simulation.run(start_new_process=start_new_process)
        else:
            transport()
        actual = json.loads((Path(output) / "stats.json").read_text())["events"]["value"]
        if type(actual) not in (int, float) or actual != metadata["run"]["events"]:
            raise RuntimeError(f"Expected {metadata['run']['events']} events, received {actual}")
        metadata["actual_events"] = int(actual)
        from minibeam.simulation.ct_output import restore_native_coordinates
        restore_native_coordinates(metadata,output)
        if metadata.get('prescription_request'):
            import SimpleITK as sitk
            from minibeam.analysis.prescription import prescription_for_image
            name = 'ct' if metadata.get('kind') in ('ct_replay','ct_direct') else 'phantom'
            image = sitk.ReadImage(str(Path(output)/f'{name}_dose.mhd'))
            metadata.pop('prescription', None)
            metadata.update(prescription_for_image(image, metadata['prescription_request'], metadata, output))
            if 'prescription' in metadata:
                metadata['prescription']['dose_filename'] = f'{name}_dose.mhd'
        if metadata.get('kind') in ('water_box', 'ct_direct', 'ct_replay'):
            from minibeam.analysis.output_calibration import run_record
            name = 'phantom' if metadata['kind'] == 'water_box' else 'ct'
            metadata['absolute_dose'] = run_record(Path(output)/f'{name}_dose.mhd', metadata)
    except Exception as error:
        metadata.update(status="failed", error=str(error))
        write_json(path, metadata)
        raise
    metadata["status"] = "complete"
    write_json(path, metadata)
