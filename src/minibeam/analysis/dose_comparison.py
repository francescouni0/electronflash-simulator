"""Compare saved dose on a common physical grid and shared structures."""
import numpy as np
import SimpleITK as sitk

from minibeam.simulation.water_placement import native_dose
from .article_metrics import dose_at_volume, dvh
from .dose_view import resample, sample_structure, slice_reference, structure_planes


def comparison_image(result, image=None):
    """Water transport and analytical dose use the same native water frame."""
    image = result.image if image is None else image
    run = result.metadata
    if (result.path.name != 'native_dose.mhd' and run.get('kind') in ('water_box', 'slab')
            and 'phantom_z_mm' in run.get('geometry', {})):
        return native_dose(image, run)
    return image


class DosePair:
    def __init__(self, reference, candidate):
        self.results = reference, candidate
        kind = [r.metadata.get('target_kind') or
                ('ct' if r.metadata.get('ct') else
                 'water' if r.metadata.get('kind') in ('water_box', 'slab') else None)
                for r in self.results]
        if all(kind) and kind[0] != kind[1]:
            raise ValueError('Water and CT dose use different physical frames')
        uid = [(r.metadata.get('ct') or {}).get('frame_uid') for r in self.results]
        if all(uid) and uid[0] != uid[1]:
            raise ValueError('The two dose volumes identify different DICOM frames')
        self.images = tuple(map(comparison_image, self.results))
        self._mask_cache = self._plane_cache = self._anchor_cache = self._body_cache = None
        self.set_display(reference.native_ct)

    def set_display(self, anatomy):
        self.display = self.images[0] if anatomy is None else comparison_image(self.results[0], anatomy)
        self._plane_cache = None

    def reference_mask(self, mask):
        reference, candidate = self.results
        candidate_body = candidate.body
        owner = candidate if reference.body is None and candidate_body is not None and mask is candidate_body['native_mask'] else reference
        if self._mask_cache is None or self._mask_cache[0] is not mask or self._mask_cache[1] is not owner:
            self._mask_cache = (mask, owner, comparison_image(owner, mask))
        return self._mask_cache[2]

    @property
    def body(self):
        return self.results[0].body or self.results[1].body

    def body_dmax(self):
        body = self.body
        if body is None:
            raise ValueError('Load a Body mask for Body Dmax normalization.')
        native_mask = body['native_mask']
        if self._body_cache is None or self._body_cache[0] is not native_mask:
            mask = self.reference_mask(native_mask)
            maximum = np.zeros(2)
            total = shared = 0
            for (left, reference), (right, candidate) in zip(*(structure_planes(image, mask) for image in self.images)):
                common = left & right
                total += common.size
                shared += int(common.sum())
                if common.any():
                    maximum = np.maximum(maximum, [reference[common[left]].max(), candidate[common[right]].max()])
            if not shared:
                raise ValueError('The Body mask has no samples scored by both doses. Check physical alignment.')
            self._body_cache = (native_mask, maximum, shared / total)
        return self._body_cache[1:]

    def scales(self, mode, anchor=None):
        if mode == 'saved':
            left, right = (r.units for r in self.results)
            if left != right:
                raise ValueError('Saved units differ. Choose Dmax or shared-point normalization.')
            return np.ones(2), left
        if mode in ('body-dmax', 'scored-dmax'):
            maximum = self.body_dmax()[0] if mode == 'body-dmax' else np.asarray([result.maximum for result in self.results])
            if not np.isfinite(maximum).all() or np.any(maximum <= 0):
                raise ValueError('Dmax normalization requires positive dose in both volumes.')
            region = 'Body' if mode == 'body-dmax' else 'scored'
            return 100. / maximum, f'% of {region} Dmax'
        if mode != 'relative' or anchor is None:
            raise ValueError('Set a physical anchor with positive dose in both volumes')
        anchor = tuple(anchor)
        if self._anchor_cache is None or self._anchor_cache[0] != anchor:
            voxel = sitk.Image([1, 1, 1], sitk.sitkFloat64)
            voxel.SetOrigin(anchor)
            values = tuple(float(resample(image, voxel, background=float('nan'), pixel_type=sitk.sitkFloat64)[0, 0, 0])
                           for image in self.images)
            if not np.isfinite(values).all() or min(values) <= 0:
                raise ValueError('The anchor needs positive dose in both volumes. Move the cursor and set the anchor again.')
            self._anchor_cache = (anchor, values)
        values = self._anchor_cache[1]
        return 100. / np.asarray(values), '% of dose at shared anchor'

    def plane(self, axis, index, scales, body=None):
        key = (axis, index, *scales)
        if self._plane_cache is not None:
            cached_body, cached_key, result = self._plane_cache
            if body is cached_body and key == cached_key:
                return result
        grid = slice_reference(self.display, axis, index)
        arrays = [sitk.GetArrayFromImage(resample(image, grid, background=float('nan'))).squeeze(axis=2-axis)
                  * scale for image, scale in zip(self.images, scales)]
        if body is not None:
            mask = sitk.GetArrayFromImage(resample(self.reference_mask(body), grid, nearest=True)).squeeze(axis=2-axis) > 0
            arrays = [np.where(mask, values, np.nan) for values in arrays]
        valid = np.isfinite(arrays[0]) & np.isfinite(arrays[1])
        difference = np.where(valid, arrays[1] - arrays[0], np.nan)
        count = int(valid.sum())
        stats = dict(common_samples=count, reference_samples=int(np.isfinite(arrays[0]).sum()),
                     rmse=float(np.sqrt(np.mean(difference[valid].astype(np.float64)**2))) if count else None)
        for values in (*arrays, difference):
            values.setflags(write=False)
        result = (*arrays, difference, stats)
        self._plane_cache = (body, key, result)
        return result

    def structure_dvhs(self, mask):
        """Use the same native mask and suppress curves for incomplete coverage."""
        mask = self.reference_mask(mask)
        voxel_cc = np.prod(mask.GetSpacing()) / 1000.
        curves, coverages = [], []
        for image in self.images:
            values, count = sample_structure(image, mask)
            coverage = len(values) / count if count else 0.
            coverages.append(coverage)
            if min(coverages) == 1.:
                curves.append((dvh(values, voxel_cc, bins=256), dose_at_volume(values, 95)))
            del values
        return (curves if len(curves) == 2 else ()), coverages
