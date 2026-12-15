# Extending the repository

For an experimental applicator or internal collimator, start with the
[geometry library](geometry-prototypes.md). Keep your prototype in your own
script until the maintainer decides to integrate it.

For a standalone OpenGATE script, import a source from `minibeam.sources` and
build your target and scoring with native OpenGATE calls. Start with the
[source workflow and water-box example](source-workflow.md).

The effective exit disc uses the supplied spectrum at the applicator exit.
The full-beamline builder reconstructs the accelerator head and applicator
from the lab's EGS inputs. Saved beams can be replayed at their original
coordinates. Keep crossing stage, original history counts, and replay-record
counts explicit when comparing runs.

Add applicator disc presets, minibeam patterns and experiment targets separately
in `src/minibeam/simulation/setups.py`. Applicator presets specify disc radius and
exit z. Pattern presets specify the slit arrangement, block material, dimensions
and center z. Experiment presets select default components and define target and
scoring dimensions. All values are millimetres. Select independent overrides with
`--applicator`, `--pattern` and `--source-radius-mm` in the beam script or runners.
The film target now uses the nominal 0.5 mm water-equivalent thickness; the
mouse diagnostic slab retains its original geometry. Review field coverage and analysis
ROI for each combination; selecting a combination does not establish validation.

Use OpenGATE directly for geometry in `simulations/slab.py` and target replay in
`simulations/ct.py`. Add a native construction function for a new pattern type
(e.g. holes) rather than forcing it into the slit preset. No custom geometry
language is needed. Shared code belongs in `src/minibeam/simulation/`; experiment
scripts compose it. Record any new model file's fingerprint in run metadata.

Organize notebooks by experiment: `slab_analysis.ipynb` contains the complete
water-slab analysis; `ct_analysis.ipynb` contains CT analysis. Add related analysis
steps to those notebooks. `full_phase_space.ipynb` is the full beamline's
standalone diagnostic notebook, including both recording planes. Add related analysis
steps as readable sections of the appropriate notebook. Keep parameters editable,
plots inline and saved outputs under `runs/notebooks/`. The
desktop GUI is for simulations only.

Keep reusable numerical methods in `src/minibeam/analysis/`, format conversion
and provenance helpers in `src/minibeam/io/`, and short command sequences in
`scripts/`. Add experimental calibration files under `configs/` and document
new inputs in `data/README.md` and the checksum manifest. Avoid introducing a
separate geometry language or class hierarchy around OpenGATE.

Use millimetres for geometry, MeV for energy and Gy for dose. Preserve image
spacing, origin and direction. Record seeds, physics, inputs and script
fingerprints in simulation metadata; document units in analysis outputs.
Distinguish accumulated MC dose from exposure-normalized measurements.

For a new numerical method, test against a known analytical or numerical result.
For a simulation change, run a short transport check with Gate overlap checking,
verify event counts and inspect scoring coordinates. Production dosimetry also
needs convergence and experimental validation. Keep results under ignored
`runs/`; curated source datasets are tracked under `data/raw/`.

Run `python -m unittest discover -s tests -v` and verify the data manifest before
sharing a change. Update documentation when commands or output formats change.
