"""VHR workflow adapter for spatial latent-change radiometric normalization."""
from .hm_mog import HMMoG
from vhrharmonize.io.progress import call_with_progress, reports_progress


def _upstream():
    from spectralmatch import spatial_latent_change

    return spatial_latent_change


@reports_progress
def spatial_latent_change(*args, **kwargs):
    """Call SpectralMatch with its native grid, mask, threading and output parameters."""
    for name in ("number_of_blocks", "dask_scheduler", "vector_mask", "window_scales"):
        if isinstance(kwargs.get(name), list):
            kwargs[name] = tuple(kwargs[name])
    return call_with_progress(_upstream(), *args, **kwargs)


spatial_latent_change.__parameter_sources__ = (_upstream,)


class SpatialLatentChange(HMMoG):
    target = "vhrharmonize.plugins.spatial_latent_change:spatial_latent_change"
