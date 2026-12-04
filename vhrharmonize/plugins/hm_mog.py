"""Legacy VHR adapter for the SpectralMatch hm_mog function name."""

from typing import Literal

from .spectralmatch_base import SpectralMatchPlugin
from vhrharmonize.io.progress import call_with_progress, reports_progress


def _upstream():
    from spectralmatch import hm_mog

    return hm_mog


@reports_progress
def hm_mog(*args, lookup_mode: Literal["integer"] = "integer", **kwargs):
    """Call SpectralMatch's integer HM-MoG."""

    for name in (
        "dask_scheduler",
        "vector_mask",
        "window_scales",
    ):
        if isinstance(kwargs.get(name), list):
            kwargs[name] = tuple(kwargs[name])
    return call_with_progress(_upstream(), *args, lookup_mode=lookup_mode, **kwargs)


hm_mog.__parameter_sources__ = (_upstream,)


class HMMoG(SpectralMatchPlugin):
    executor_parameter = "executor"
    tile_threads_parameter = "tile_threads"
    target = "vhrharmonize.plugins.hm_mog:hm_mog"
    scope = "aggregate"
    input_dependency_paths = frozenset(["input_images", "input_footprints"])
    input_existence_check_paths = input_dependency_paths
    input_protection_paths = input_dependency_paths
    input_hpc_staging_paths = input_dependency_paths
    output_path_resolution_paths = frozenset(["output_images"])
    output_dependency_paths = output_path_resolution_paths
    output_parent_creation_paths = output_path_resolution_paths
    output_collision_check_paths = output_path_resolution_paths
    output_validation_paths = output_path_resolution_paths
    output_invalid_removal_paths = output_path_resolution_paths
    output_temporary_cleanup_paths = output_path_resolution_paths
    output_hpc_staging_paths = output_path_resolution_paths
    output_hpc_download_paths = output_path_resolution_paths
    output_reuse_paths = output_path_resolution_paths
    output_overview_calculation_paths = frozenset(["output_images"])
