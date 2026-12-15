"""Bundle only the files needed to prototype geometry in a working OpenGATE environment."""

import argparse
import hashlib
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile


ROOT = Path(__file__).resolve().parents[1]
# Keep this list explicit. The EGS tree also contains unrelated local data.
FILES = (
    'src/minibeam/__init__.py',
    'src/minibeam/geometry/__init__.py',
    'src/minibeam/geometry/applicators.py',
    'src/minibeam/geometry/frames.py',
    'src/minibeam/geometry/reference.py',
    'src/minibeam/io/__init__.py',
    'src/minibeam/io/datasets.py',
    'src/minibeam/io/source.py',
    'src/minibeam/simulation/__init__.py',
    'src/minibeam/simulation/egs_machine.py',
    'src/minibeam/simulation/energy_geometry.py',
    'src/minibeam/simulation/materials.py',
    'src/minibeam/simulation/source_counts.py',
    'EGS/521icru_Tecapeek_RW3.pegs4dat',
    'EGS/ElectronFlash/EF_7MeV_app30.egsinp',
    *(f'EGS/ElectronFlash/EF_9MeV_app{d}.egsinp' for d in (10, 30, 40, 70, 100)),
    *(f'EGS/SPETTRI/EF{energy}MeV.spectrum' for energy in (12, 15, 20, 25, 30)),
    *(f'EGS/SPETTRI/EF{energy}MeV_Ott24.spectrum' for energy in (7, 9)),
    *(f'EGS/SPETTRI/EFRoma{energy}MeV_{d}.spectrum' for energy in (7, 9) for d in (40, 100)),
    'EGS/SPETTRI/EF9MeV_old.spectrum',
)

README = """# electronFLASH geometry prototype

Extract this directory and keep its EGS and src folders together. Use Python
3.11 or newer with NumPy, SciPy, OpenGATE and its Geant4 datasets available.
The example was tested with OpenGATE 10.1.2. Run from this directory.

```bash
python src/geometry_example.py --design angled --output angled-run
python src/geometry_example.py --design custom --output custom-run
python src/geometry_example.py --design reference --output reference-run
```

Copy geometry_example.py under src with a new name and edit my_applicator
and my_insert. The script imports the enclosed library directly. You can
supply any native OpenGATE volume. Keep overlap checking enabled. Use a
fresh directory for every run. simulation.json records the native setup
and stats.json records transported events. Older Gate versions can produce
partial JSON. Keep the script and the original SHA256SUMS with your results.

The head ends at the applicator entrance. Tube tilt and exit bevel are
independent. Insert offsets in mm follow the tube axis from the exit centre,
with negative values inside. The optional 7 MeV roma100 spectrum is archived
but unusable because it declares 80 bins and has 83 rows. The default
spectra pass the input checks. A successful transport run does not establish
dose accuracy. Send your script, changes, command, environment versions
and results to the project maintainer for review.
"""


def export_kit(path):
    files = {name: (ROOT / name).read_bytes() for name in FILES}
    files['src/geometry_example.py'] = (ROOT / 'simulations/geometry_example.py').read_bytes()
    files['README.md'] = README.encode()
    checksums = ''.join(f'{hashlib.sha256(data).hexdigest()}  {name}\n' for name, data in files.items())
    path.parent.mkdir(parents=True, exist_ok=True)
    with ZipFile(path, 'x', ZIP_DEFLATED) as archive:
        for name, data in files.items():
            archive.writestr('electronflash-geometry/' + name, data)
        archive.writestr('electronflash-geometry/SHA256SUMS', checksums)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path, help='New ZIP file')
    export_kit(parser.parse_args().output)
