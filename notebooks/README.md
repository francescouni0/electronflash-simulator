# Analysis by experiment

Slab and CT analysis each stay in one notebook. A separate beam-diagnostics
notebook analyzes the full electronFLASH phase spaces before choosing a target
replay. Each has explanations, plots and readable result tables.

| Notebook | Use it for | Contents |
| --- | --- | --- |
| [water_box_analysis.ipynb](water_box_analysis.ipynb) | A configurable 3D water box | Geometry, XY/XZ/YZ dose views, one/multiple depth slices, depth dose, film/MC PVDR and mean-dose comparisons, optional CSV exports |
| [slab_analysis.ipynb](slab_analysis.ipynb) | A GAF / thin water-slab simulation | Run settings, dose map, profile, PVDR/FWHM, spatial phase space by particle type, uncertainty, optional film comparison |
| [mouse_validation.ipynb](mouse_validation.ipynb) | The 10 mm open-field mouse prototype | Geometry preview, saved GUI placement, dose overlays, physical profiles, uncertainty and convergence comparisons; no transport |
| [ct_analysis.ipynb](ct_analysis.ipynb) | CT/egg replay or weighted CT plan | Physical ROI selection, cropped CT/dose alignment, overlays, dose units and uncertainty bounds |
| [full_phase_space.ipynb](full_phase_space.ipynb) | A full electronFLASH beamline run | Both scoring planes, species populations, spatial maps and profiles, energy/angular spectra, position–angle correlations, optional forward export and slab replay commands |
| [dose_comparison.ipynb](dose_comparison.ipynb) | Two water-slab dose simulations | Matching depth/band extraction, accumulated and normalized profile overlays, log-scale valleys, residuals and comparison metrics |
| [pvdr_roi_sensitivity.ipynb](pvdr_roi_sensitivity.ipynb) | Independent averaging and sampling studies of an exported slab profile | Top-hat convolution on the native grid; separate coarser sampling of the unfiltered original; pattern, PVDR, FWHM and peak count for each study |

## Open a notebook

From the repository root:

```bash
source .venv/efsim/bin/activate
jupyter lab notebooks/
```

Select the **electronFLASH (TPS)** kernel. Open the notebook for the experiment,
set `RUN_DIR` in section 1, then choose **Run → Run All Cells**. Read from top to
bottom; settings are explained before the code that uses them.

For a water slab, choose a folder such as `runs/test1` or `runs/gui-slab`.
For a full GUI CT workflow, choose `runs/gui-ct` or `runs/gui-ct/ct`; the CT
notebooks find the `ct/` stage automatically and mouse validation also reads
beam settings from `beam/`. For existing-beam replay,
choose `runs/gui-replay`. If you saved the simulation elsewhere, use that folder.

## Slab analysis stays in one notebook

The notebook reads the applicator, pattern and slit pitch from the selected run.
Choose the beam-depth interval and averaging-band width, inspect the projected dose map and profile,
then review the detected peaks/valleys, PVDR, individual FWHM values and uncertainty.
You do not need to export a profile and open another notebook to continue.

Section 4 reads the run's `phase_space.root` and plots world x–y crossing-density
maps separately for electrons, photons and any other recorded species. All panels
use the same logarithmic colour scale. Set `PHSP_BIN_MM` for the spatial bin width
and `PHSP_FORWARD_ONLY` to select particles travelling toward the film or include
both directions. These are weighted particle crossings, not absorbed dose; the
ROOT file is scanned in chunks without subsampling. The figure, maps and particle
counts are saved as `phase_space_spatial.png`, `.npz` and `.json` in the same
analysis folder. Runs without a ROOT file skip this section.

The next cell plots transverse phase-space profiles, with a separate coloured
curve for each particle type. It averages the spatial maps along y using
`BAND_MM` and shows linear and logarithmic views without independently normalizing
the species. The figure, CSV profiles and extraction settings are saved as
`phase_space_profiles.png`, `.csv` and `.json`. Partial y bins are weighted by
their physical overlap with the averaging band.

The updated film target is a 0.5 mm water-equivalent slab with five 0.1 mm depth
bins. `DEPTH_RANGE_MM=None` projects the full scored target: the depth integral
divided by thickness is saved as `profile.csv` in Gy. The raw Gy·mm integral is
saved separately as `profile_depth_integral.csv`. This is a homogeneous-water
approximation, not an explicit active-layer film model.

Section 5 also exports `profile_with_uncertainty.csv`, `.json` and `.png` when
the voxel uncertainty image is available. It uses the same depth and band
weights as the dose profile. The CSV includes an independent-voxel standard-error
estimate and a conservative standard-error upper bound; the plot shades the
upper bound. Covariance is not saved, so neither is an exact confidence interval.
For replay, upstream phase-space uncertainty remains excluded. The existing
two-column `profile.csv` remains available for comparison tools.

Old runs such as `runs/test1` retain the former 2 mm target and need a new
simulation for film comparison. Selecting only 0.5 mm from an old image cannot
remove scattering from the extra water already simulated. The notebook reads
the run's geometry and flags this mismatch before comparison.

Prepare GAF data separately before comparing:

```bash
python scripts/prepare_film.py --film gaf7 --registration center-crop --output runs/film-prepared
```

The script converts scans to dose, straightens the stripes, and extracts a
profile perpendicular to them. Inspect `straightening.png`, then turn on
`COMPARE_WITH_FILM` and set `FILM_PROFILE_CSV` in section 6 of the slab notebook.
The notebook reads only that prepared CSV; it does not convert TIFFs.

Water-box analysis accepts the same film CSV in section 9. Enable
`COMPARE_WITH_FILM`, set `FILM_PROFILE_CSV`, and select the measured depths in
`DEPTHS_MM`. It compares the exact transverse profiles already shown, including
their physical y averaging band and depth-sampling provenance, without a slab-target
thickness restriction. Comparisons display inline; `SAVE_RESULTS=True` exports
their figures, profiles and settings with the other water-box results. Film
preparation averages repeated red intensities before netOD and calibration;
its report lists the scan counts and input files.

Set `SLICE_INDEX` to one zero-based scored-layer index to compare only that
slice; `None` retains the requested depths. The comparison includes native-grid
point/window PVDR, peak/valley markers, and mean normalized dose over the same
aligned region. Each profile is divided by its own maximum, then native bins
are physically weighted; means are dimensionless and differences are in
percentage points.

The provided scans have different dimensions, so the example explicitly uses
exploratory centre cropping. This is separate from correcting beam tilt.
See the [film-preparation guide](../docs/film-preparation.md) for multiple films,
manual rotation and extraction settings.

## Results

For a configurable water target, select **Water box · 3D dose**
in the GUI, enter box dimensions and dose voxel dimensions as `X Y Z` in mm,
then open `water_box_analysis.ipynb`. Set the run folder, requested depths,
profile x/y ROIs, depth interval and axis x/y ROI in section 1. Every map,
profile, metric and depth-dose curve uses these selections; each export records
the ROIs, analyzed depths and source slice centres/weights. Physical depths use
linear interpolation of raw dose maps before profile extraction or normalization;
exact centres and explicit slice indices use one scored slice. There is no
extrapolation outside the scored centres inside the depth ROI. Maps show the
whole box, with ROI outlines.
Use `SAVE_RESULTS=True` for exports. See [the water-box guide](../docs/water-box.md)
for CLI and saved-phase-space examples.

To study how a moving averaging ROI changes the pattern and PVDR, open
`pvdr_roi_sensitivity.ipynb` and set `EXPORT_DIR` to a slab-analysis export.
The default selects `export/20261008T135252-698a238f`. Set the **total** moving
top-hat filter widths in section 1, then run all cells. A width of 0.4 mm
averages ±0.2 mm around every x position; zero leaves the profile unchanged.
Peaks and valleys are detected again after each convolution, and point PVDR,
FWHM and peak count are measured on the filtered curves at the original sample
spacing. The independent sampling section starts from the original unfiltered
profile and varies only sample spacing, with its own PVDR curve and overlays.
The depth projection, y band and measurement field stay unchanged. Figures,
profiles and measurement CSVs are saved in separate `top-hat/` and `sampling/`
folders under `runs/notebooks/pvdr-resolution/`, with shared input records.
No original simulation files or workstation
paths are needed.

To compare an exit-disc simulation with a saved-beam slab replay, open
`dose_comparison.ipynb` and set `DISC_RUN` and `REPLAY_RUN`. The defaults select
`runs/0810discsim1e8` and `runs/0810simslabwphsp`. Run all cells to extract both
profiles from their dose images and save the comparison under
`runs/notebooks/dose-comparison/`. Shape comparison uses separate maxima in the
same region by default. Accumulated Gy is also shown; source histories and replay
records are different counting bases and do not automatically imply equal
exposure. Review the target and physics tables, including production cuts.

Each execution creates one new folder under `runs/notebooks/slab/`,
`runs/notebooks/ct/` or `runs/notebooks/full-phase-space/`. All plots, profiles, summaries and input records for that
analysis are saved together. Original simulation outputs remain in their run
folder. Save an executed notebook with the experiment's results if you want to
preserve its visible tables and plots. Keep shared templates without outputs.

The GUI runs simulations and provides read-only saved-dose isodoses and DVHs. Command-line simulation and analysis tools remain
available; the notebooks use the same numerical methods in `minibeam.analysis`.

For another environment:

```bash
python -m pip install -e '.[notebooks]'
python -m ipykernel install --sys-prefix --name electronflash --display-name 'electronFLASH (TPS)'
python -m jupyterlab notebooks/
```
