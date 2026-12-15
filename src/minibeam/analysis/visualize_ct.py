"""CT/dose overlays at a common slice intersection in native image coordinates."""
import argparse
from pathlib import Path
import json
import numpy as np
import SimpleITK as sitk
from .ct_validation import aligned_dose
from .dose_colors import dose_colormap, DOSE_PERCENT_MAX
from minibeam.io.ct import read_ct


def add_arguments(parser):
    parser.add_argument("--ct", type=Path, required=True)
    parser.add_argument("--ct-series-id")
    parser.add_argument("--dose", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)


def main(args=None):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    if args is None:
        parser = argparse.ArgumentParser(description=__doc__)
        add_arguments(parser)
        args = parser.parse_args()
    ct_image = read_ct(args.ct,getattr(args,"ct_series_id",None))
    dose_image = sitk.ReadImage(str(args.dose))
    aligned = aligned_dose(ct_image, dose_image)
    ct, dose = sitk.GetArrayViewFromImage(ct_image), sitk.GetArrayViewFromImage(aligned)
    if not np.isfinite(dose).all() or dose.max() <= 0:
        raise ValueError("Dose must be finite and nonempty")
    k, j, i = np.unravel_index(dose.argmax(), dose.shape)
    spacing = np.asarray(ct_image.GetSpacing())
    sizes = np.asarray(ct_image.GetSize())
    extent = sizes * spacing
    planes = [("Axial", ct[k], dose[k], 0, 1),
              ("Coronal", ct[:, j, :], dose[:, j, :], 0, 2),
              ("Sagittal", ct[:, :, i], dose[:, :, i], 1, 2)]
    fig, axs = plt.subplots(1, 3, figsize=(13, 5), layout="constrained")
    for ax, (name, c, d, horizontal, vertical) in zip(axs, planes):
        bounds2d = [-extent[horizontal]/2, extent[horizontal]/2, -extent[vertical]/2, extent[vertical]/2]
        ax.imshow(c, origin="lower", extent=bounds2d, cmap="gray", vmin=-1000, vmax=1500)
        artist = ax.imshow(np.ma.masked_less(d, .02*dose.max()), origin="lower", extent=bounds2d,
                           cmap=dose_colormap(), alpha=.45, vmin=0, vmax=DOSE_PERCENT_MAX/100*dose.max())
        ax.set(title=name, xlabel=f"Local {'xyz'[horizontal]} (mm)", ylabel=f"Local {'xyz'[vertical]} (mm)")
        if horizontal==1:ax.invert_xaxis()
        if vertical==1:ax.invert_yaxis()
    fig.colorbar(artist, ax=axs, label="Accumulated simulated dose (Gy)", shrink=.7)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output, dpi=160)
    plt.close(fig)
    args.output.with_suffix(".json").write_text(json.dumps(dict(slice_index_zyx=[int(k), int(j), int(i)],
        axes="distances along CT index axes from image center; displayed CT Y reversed", resampling="linear", threshold_fraction=.02), indent=2)+"\n")


if __name__ == "__main__":
    main()
