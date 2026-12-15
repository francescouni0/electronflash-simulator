"""Read-only dose viewing with native anatomy and explicitly sampled DVHs."""
from pathlib import Path
import json

import numpy as np
import SimpleITK as sitk
from scipy.ndimage import map_coordinates

from .article_metrics import dvh, dose_at_volume
from .ct_validation import VIEWS, slice_panels, square_view
from minibeam.io.ct import read_ct
from minibeam.io.structures import structure_definitions


DOSE_NAMES = ('combined_dose.mhd', 'ct_dose.mhd', 'phantom_dose.mhd', 'native_dose.mhd', 'analytical_dose.mha')
IMAGE_TYPES = ('.mhd', '.mha', '.nii', '.nii.gz', '.nrrd', '.nhdr')


def resample(image, reference, nearest=False, background=0., pixel_type=None):
    """Use physical coordinates and one worker; never modify either source image."""
    operation = sitk.ResampleImageFilter()
    operation.SetReferenceImage(reference)
    operation.SetInterpolator(sitk.sitkNearestNeighbor if nearest else sitk.sitkLinear)
    operation.SetDefaultPixelValue(background)
    operation.SetOutputPixelType(pixel_type if pixel_type is not None else sitk.sitkUInt8 if nearest else sitk.sitkFloat32)
    operation.SetNumberOfThreads(1)
    operation.SetNumberOfWorkUnits(1)
    return operation.Execute(image)


def resolve_path(value, folder, repo):
    if isinstance(value, dict):
        value = value.get('path')
    if not value:
        return None
    path = Path(value).expanduser()
    choices = [path] if path.is_absolute() else [folder/path, repo/path]
    return next((p.resolve() for p in choices if p.exists()), None)


def sample_structure(dose_image, mask_image, interpolation='linear'):
    """Sample only native mask voxel centres, one plane at a time.

    Coverage is the scored voxel-cell support (half a voxel outside the first
    and last centres). Interpolation is clamped at that edge; outside points
    are excluded, never replaced with zero dose. No dense fine-dose volume is
    created. Equal native voxel volumes give the volume weighting for the DVH.
    """
    samples, count = [], 0
    for inside, values in structure_planes(dose_image, mask_image, interpolation):
        count += inside.size
        if values.size:
            samples.append(values)
    return (np.concatenate(samples) if samples else np.empty(0,dtype=np.float32)),count


def structure_planes(dose_image, mask_image, interpolation='linear'):
    """Yield coverage and dose samples for each nonempty native mask plane."""
    if interpolation not in ('linear','nearest'):
        raise ValueError('Dose sampling must be linear or nearest')
    dose=sitk.GetArrayViewFromImage(dose_image)
    mask=sitk.GetArrayViewFromImage(mask_image)
    inverse=np.linalg.inv(np.asarray(dose_image.GetDirection()).reshape(3,3))
    transform=(inverse@np.asarray(mask_image.GetDirection()).reshape(3,3))*np.asarray(mask_image.GetSpacing())[None,:]
    transform/=np.asarray(dose_image.GetSpacing())[:,None]
    offset=inverse@(np.asarray(mask_image.GetOrigin())-dose_image.GetOrigin())/dose_image.GetSpacing()
    high=np.asarray(dose_image.GetSize())[:,None]-.5
    for z,plane in enumerate(mask):
        y,x=np.nonzero(plane)
        if not x.size:continue
        coordinates=transform@np.vstack((x,y,np.full(x.size,z)))+offset[:,None]
        inside=np.all((coordinates>=-.5)&(coordinates<high),axis=0)
        values = map_coordinates(dose,coordinates[::-1,inside],order=1 if interpolation=='linear' else 0,
                                 mode='nearest',prefilter=False,output=np.float32)
        yield inside, values


def slice_reference(image, axis, index):
    """A thin physical reference image, without copying a full CT volume."""
    size=list(image.GetSize());size[axis]=1
    start=[0,0,0];start[axis]=int(index)
    reference=sitk.Image(size,sitk.sitkUInt8)
    reference.SetSpacing(image.GetSpacing());reference.SetDirection(image.GetDirection())
    reference.SetOrigin(image.TransformIndexToPhysicalPoint(start))
    return reference


class DoseResult:
    def __init__(self, path, repo, *, load_anatomy=True, structure_names=None, load_structure_masks=True):
        path, self.repo = Path(path).expanduser().resolve(), Path(repo).resolve()
        if path.is_dir():
            path = next((path/name for name in DOSE_NAMES if (path/name).is_file()), path)
        if not path.is_file() or not str(path).lower().endswith(IMAGE_TYPES):
            raise FileNotFoundError(f'Choose a saved 3D dose image or a run folder containing dose: {path}')
        self.path = path
        report = path.parent/'run.json'
        self.metadata = json.loads(report.read_text()) if report.is_file() else {}
        if self.metadata.get('status') == 'running':
            raise ValueError('This run is still marked running; choose a completed result to avoid reading files being written')
        self.image = sitk.ReadImage(str(path))
        if self.image.GetDimension() != 3 or self.image.GetNumberOfComponentsPerPixel() != 1:
            raise ValueError('Choose a scalar 3D dose image')
        self.dose = sitk.GetArrayViewFromImage(self.image)
        if not np.isfinite(self.dose).all() or np.any(self.dose < 0):
            raise ValueError('Dose values must be finite and nonnegative')
        self.maximum = float(self.dose.max())
        self.units = self.metadata.get('dose_units', 'Saved dose values (units not recorded)')
        if path.name == 'native_dose.mhd' and path.with_suffix('.json').is_file():
            self.units = json.loads(path.with_suffix('.json').read_text()).get('units', self.units)
        self._aligned_ct = None
        self.native_ct = None
        self.structures = []
        self.notes = list(self.metadata.get('analytical_notes', ()))
        self.structure_names=set(structure_names) if structure_names is not None else None
        transport=self.metadata.get('ct_transport',{})
        if transport.get('resampled'):
            spacing=' × '.join(f'{value:.3g}' for value in transport['spacing_mm'])
            self.notes.append(f'Transport used a {spacing} mm CT; native display does not change that calculation')
        settings = self.metadata.get('plan', {}).get('settings', {})
        ct_info = self.metadata.get('ct', {})
        ct_path = resolve_path(settings.get('ct') or ct_info, path.parent, self.repo)
        if (settings.get('ct') or ct_info) and ct_path is None:
            self.notes.append('Recorded CT path is unavailable; use Load CT to select its current location')
        if ct_path and load_anatomy:
            try:
                self.load_ct(ct_path, ct_info.get('series_id') if isinstance(ct_info, dict) else None)
            except (ValueError, RuntimeError, OSError) as error:
                self.notes.append(f'CT overlay unavailable: {error}')
        if not load_structure_masks:
            return
        manifest = resolve_path(settings.get('structures'), path.parent, self.repo)
        entries = self.metadata.get('structures')
        if not entries and self.metadata.get('kind') == 'multi_field':
            fields = self.metadata.get('fields', [])
            field_report = resolve_path(fields[0].get('run'), path.parent, self.repo) if fields else None
            if field_report:
                entries = json.loads(field_report.read_text()).get('structures')
        if manifest or entries:
            try:
                self.load_structures(manifest, entries)
            except (ValueError, RuntimeError, OSError) as error:
                self.notes.append(f'Structure overlay unavailable: {error}')

    def load_ct(self, path, series_id=None):
        image = read_ct(path, series_id)
        if image.GetNumberOfComponentsPerPixel() != 1:
            raise ValueError('Choose a scalar CT volume')
        # One constant voxel has the same oriented physical support as the CT,
        # without allocating another full native-size array just for coverage.
        coverage = sitk.Image([1,1,1],sitk.sitkUInt8)+1
        coverage.SetSpacing((np.asarray(image.GetSize())*image.GetSpacing()).tolist())
        coverage.SetDirection(image.GetDirection())
        coverage.SetOrigin(image.TransformContinuousIndexToPhysicalPoint([(n-1)/2 for n in image.GetSize()]))
        aligned_coverage = resample(coverage, self.image, nearest=True)
        if not np.any(sitk.GetArrayViewFromImage(aligned_coverage)):
            raise ValueError('CT and dose do not overlap in physical coordinates')
        self.native_ct = image
        self._aligned_ct = None

    @property
    def ct(self):
        """Preserve dose-grid anatomy for callers that explicitly need it."""
        if self.native_ct is not None and self._aligned_ct is None:
            self._aligned_ct = resample(self.native_ct, self.image, background=-1000.)
        return self._aligned_ct

    @property
    def display_image(self):
        return self.native_ct if self.native_ct is not None else self.image

    @property
    def body(self):
        """Use an explicit Body segmentation, never an inferred CT threshold."""
        return next((entry for entry in self.structures
                     if entry['name'].strip().casefold() == 'body' and entry['native_mask'] is not None), None)

    def normalization_references(self):
        """Body is mandatory when loaded; air never sets its normalization."""
        if self.body is not None:
            values = self.body['samples']['linear']
            if not values.size:
                raise ValueError('Body has no samples inside the scored dose; check mask alignment')
            return {self.body['name']+' Dmax (native linear)': self.body['linear_maximum']}
        references = {}
        for entry in self.structures:
            values = entry['samples']['linear']
            if entry['status'] == 'Covered' and values.size and entry['linear_maximum'] > 0:
                references[entry['name']+' Dmax (native linear)'] = entry['linear_maximum']
        references['Global scored Dmax (includes air)'] = self.maximum
        return references

    @property
    def default_reference(self):
        references = self.normalization_references()
        body_name = self.body['name']+' Dmax (native linear)' if self.body else None
        return body_name if body_name in references else 'Global scored Dmax (includes air)'

    @property
    def normalization_maximum(self):
        return self.normalization_references()[self.default_reference]

    def load_structures(self, path=None, entries=None):
        definitions = structure_definitions(path) if path else entries
        loaded = []
        for index, entry in enumerate(definitions):
            if (self.structure_names is not None and entry['name'] not in self.structure_names
                    and entry['name'].strip().casefold() != 'body'):continue
            mask_path = resolve_path(entry.get('mask') or entry.get('path'), self.path.parent, self.repo)
            if mask_path is None:
                raise FileNotFoundError(f'Structure mask not found: {entry["name"]}')
            mask = sitk.ReadImage(str(mask_path))
            if mask.GetDimension() != 3:
                raise ValueError(f'{entry["name"]}: structure mask must be 3D')
            binary = sitk.Cast(mask > 0, sitk.sitkUInt8)
            shape=sitk.LabelShapeStatisticsImageFilter();shape.SetNumberOfWorkUnits(1);shape.Execute(binary)
            count=int(shape.GetNumberOfPixels(1)) if shape.HasLabel(1) else 0
            native_mask=None
            if count:
                box=shape.GetBoundingBox(1)
                native_mask=sitk.RegionOfInterest(binary,list(box[3:]),list(box[:3]))
                sampled,_=sample_structure(self.image,native_mask)
            else:sampled=np.empty(0,dtype=np.float32)
            fraction=float(sampled.size/count) if count else 0.
            aligned = resample(native_mask if native_mask is not None else binary, self.image, nearest=True)
            values = sitk.GetArrayViewFromImage(aligned).astype(bool)
            status = ('Empty structure' if not count else 'Structure extends outside scored dose' if fraction < 1.-1e-8
                      else 'Covered')
            voxel_cc=float(np.prod(mask.GetSpacing())/1000)
            volume=count*voxel_cc
            dose_voxel_cc=float(np.prod(self.image.GetSpacing())/1000)
            note='Interpolated dose retains the original scoring resolution.'
            if volume and volume<dose_voxel_cc:
                note='Structure is smaller than one scored dose voxel; DVH is spatially under-resolved.'
            loaded.append(dict(name=entry['name'], color=entry.get('color', f'C{index%10}'),
                               mask=values,native_mask=native_mask,native_voxel_count=count,
                               native_voxel_cc=voxel_cc,volume_cc=volume,dose_grid_voxels=int(values.sum()),
                               samples={'linear':sampled},quality_note=note,
                               linear_maximum=float(sampled.max()) if sampled.size else 0.,
                               coverage_fraction=fraction, status=status))
        self.structures = loaded

    def dvhs(self, selected=None, sampling='structure', interpolation='linear'):
        if sampling not in ('structure','dose') or interpolation not in ('linear','nearest'):
            raise ValueError('Choose structure or dose-grid sampling, with linear or nearest interpolation')
        selected = set(selected) if selected is not None else None
        regions = [dict(name='Scored volume', color='black', mask=None, status='Covered', coverage_fraction=1.), *self.structures]
        voxel_cc = float(np.prod(self.image.GetSpacing())/1000)
        results = []
        for entry in regions:
            if selected is not None and entry['name'] not in selected:
                continue
            record = {key: entry[key] for key in ('name', 'color', 'status', 'coverage_fraction')}
            native=sampling=='structure' and entry['mask'] is not None
            record.update(sampling='Native structure voxel centres' if native else 'Dose-grid voxel centres',
                          interpolation=interpolation if native else 'none',
                          source_dose_spacing_mm=list(self.image.GetSpacing()))
            if entry['mask'] is not None:record['quality_note']=entry['quality_note']
            if entry['status'] == 'Covered':
                if native:
                    if interpolation not in entry['samples']:
                        entry['samples'][interpolation]=sample_structure(self.image,entry['native_mask'],interpolation)[0]
                    values=entry['samples'][interpolation]
                    sample_cc=entry['native_voxel_cc']
                else:
                    values = self.dose.ravel() if entry['mask'] is None else self.dose[entry['mask']]
                    sample_cc=voxel_cc
                if not values.size:
                    record['status']='No structure voxels on dose grid'
                    results.append(record);continue
                curve = dvh(values, sample_cc, bins=256)
                end = np.nextafter(float(values.max()), np.inf) if values.max() > 0 else 1.
                record.update(curve=np.vstack([curve, [end, 0., 0.]]), volume_cc=values.size*sample_cc,
                              mean=float(values.mean()), maximum=float(values.max()), D95=dose_at_volume(values, 95))
            results.append(record)
        return results


def plot_slices(result, indices, levels=(10., 20., 50., 80., 95.), reference=None,
                relative=True, visible=None, figure=None, dose_scale=1., units=None, interpolation='linear',
                clip_to_body=True, preserve_view=False):
    from matplotlib.figure import Figure
    from matplotlib import patheffects
    from .dose_colors import dose_colormap, isodose_colors, DOSE_PERCENT_MAX
    reference = float(reference if reference is not None else result.normalization_maximum or 1.)
    levels = np.asarray(levels, dtype=float)
    if not np.isfinite(reference) or reference <= 0 or levels.ndim != 1 or not np.isfinite(levels).all() or np.any(levels <= 0):
        raise ValueError('Reference dose and isodose percentages must be finite and positive')
    levels = np.unique(levels)
    scale = 100/reference if relative else dose_scale
    contour_levels = levels if relative else levels*reference*scale/100
    colors = isodose_colors(levels)
    display=result.display_image
    indices = np.clip(np.asarray(indices, dtype=int), 0, np.asarray(display.GetSize())-1)
    size, spacing = np.asarray(display.GetSize()), np.asarray(display.GetSpacing())
    ct = sitk.GetArrayViewFromImage(result.native_ct) if result.native_ct is not None else None
    figure = Figure(figsize=(13, 5), layout='constrained') if figure is None else figure
    key = ('dose', id(result.image), id(display), id(result.structures), tuple(levels),
           reference, relative, None if visible is None else frozenset(visible), dose_scale, units,
           interpolation, clip_to_body)
    axes, changed, limits = slice_panels(figure, indices, key, preserve_view=preserve_view)
    maximum = (result.normalization_maximum if clip_to_body and result.body is not None else result.maximum)*scale
    color_maximum = DOSE_PERCENT_MAX*reference*scale/100
    cursor = (indices - (size-1)/2)*spacing
    for ax, (s, h, v) in zip(axes, VIEWS):
        if changed is not None and s not in changed:
            vertical, horizontal = ax._dose_cursor
            vertical.set_xdata([cursor[h]] * 2)
            horizontal.set_ydata([cursor[v]] * 2)
            continue
        reference_slice=slice_reference(display,s,indices[s])
        dose_slice=resample(result.image,reference_slice,nearest=interpolation=='nearest',
                            background=float('nan'),pixel_type=sitk.sitkFloat32)
        plane=np.take(sitk.GetArrayViewFromImage(dose_slice),0,axis=2-s)*scale
        if clip_to_body and result.body is not None:
            body_slice = resample(result.body['native_mask'], reference_slice, nearest=True)
            inside = np.take(sitk.GetArrayViewFromImage(body_slice), 0, axis=2-s) > 0
            plane = np.where(inside, plane, np.nan)
        extent = [-size[h]*spacing[h]/2, size[h]*spacing[h]/2, -size[v]*spacing[v]/2, size[v]*spacing[v]/2]
        x = (np.arange(size[h])-(size[h]-1)/2)*spacing[h]
        y = (np.arange(size[v])-(size[v]-1)/2)*spacing[v]
        if ct is not None:
            ax.imshow(np.moveaxis(ct, 2-s, 0)[indices[s]], origin='lower', extent=extent, cmap='gray', vmin=-1000, vmax=1500)
        artist = ax.imshow(np.ma.masked_invalid(np.ma.masked_less_equal(plane, 0.)) if ct is not None else np.ma.masked_invalid(plane),
                           origin='lower', extent=extent, cmap=dose_colormap(), vmin=0., vmax=color_maximum,
                           alpha=.45 if ct is not None else 1., interpolation='nearest')
        valid = []
        if contour_levels.size and min(plane.shape) > 1:
            finite = plane[np.isfinite(plane)]
            if finite.size:
                valid = contour_levels[(contour_levels > finite.min()) & (contour_levels < finite.max())]
        if len(valid):
            valid_colors = colors[np.isin(contour_levels, valid)]
            contours = ax.contour(x, y, plane, levels=valid, colors=valid_colors, linewidths=1.4)
            contours.set_path_effects([patheffects.withStroke(linewidth=2.6, foreground='#111827')])
            labels = ax.clabel(contours, fmt=(lambda value: f'{value:g}%') if relative else '%g', fontsize=8,
                               colors='white')
            for label in labels:
                label.set_bbox(dict(facecolor='#111827', edgecolor='none', alpha=.8, pad=1.5))
        for entry in result.structures:
            if visible is not None and entry['name'] not in visible:
                continue
            if entry['native_mask'] is None:continue
            aligned=resample(entry['native_mask'],reference_slice,nearest=True)
            region=np.take(sitk.GetArrayViewFromImage(aligned),0,axis=2-s)
            if region.any() and not region.all() and min(region.shape) > 1:
                ax.contour(x, y, region.astype(float), levels=[.5], colors=[entry['color']], linewidths=1.)
        ax._dose_cursor = (
            ax.axvline(cursor[h], color='white', alpha=.6, linewidth=.5, linestyle=':'),
            ax.axhline(cursor[v], color='white', alpha=.6, linewidth=.5, linestyle=':'),
        )
        ax.set(title=f'{"XYZ"[s]} slice {indices[s]+1}', xlabel=f'Image {"XYZ"[h]} (mm)',
               ylabel=f'Image {"XYZ"[v]} (mm)', aspect='equal')
        ax.tick_params(labelsize=8)
        if h == 1: ax.invert_xaxis()
        if v == 1: ax.invert_yaxis()
        ax.set_gid(f'ct-{s}')
        if ct is not None:
            square_view(ax)
        if ax.get_gid() in limits:
            ax.set(xlim=limits[ax.get_gid()][0], ylim=limits[ax.get_gid()][1])
    if changed is not None:
        figure._slice_state = (key, indices.copy(), tuple(map(id, axes)))
        return figure
    colorbar = figure.colorbar(artist, ax=axes, label='% of reference dose' if relative else (units or result.units),
                              shrink=.75, extend='max' if maximum > color_maximum else 'neither')
    colorbar.set_alpha(1.)
    colorbar.solids.set_alpha(1.)
    title = result.path.name+f' · native CT anatomy / {interpolation} dose' if ct is not None else result.path.name+' · dose'
    if clip_to_body and result.body is not None:
        title += ' · Body display only'
    figure.suptitle(title, fontsize=10)
    figure._slice_state = (key, indices.copy(), tuple(map(id, axes)))
    return figure


def plot_dvhs(records, reference, relative=True, units='Saved dose values', figure=None, dose_scale=1.):
    from matplotlib.figure import Figure
    if not np.isfinite(reference) or reference <= 0:
        raise ValueError('Reference dose must be finite and positive')
    figure = Figure(figsize=(9, 5), layout='constrained') if figure is None else figure
    figure.clear()
    ax = figure.subplots()
    for record in records:
        if 'curve' in record:
            curve = record['curve']
            ax.step(curve[:, 0]*(100/reference if relative else dose_scale), curve[:, 1], where='post', label=record['name'], color=record['color'])
    native=any(record.get('sampling')=='Native structure voxel centres' for record in records)
    title='Cumulative DVHs · native structures / sampled coarse dose' if native else 'Cumulative DVHs · dose-grid voxels'
    ax.set(xlabel='% of reference dose' if relative else units, ylabel='Volume receiving at least dose (%)', ylim=(0, 101), xlim=(0, None), title=title)
    if ax.lines: ax.legend()
    ax.grid(alpha=.2)
    return figure
