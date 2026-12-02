"""create_footprints: thin adapter for the installed SpectralMatch function."""

from .spectralmatch_base import SpectralMatchPlugin
from .base import PluginResult
from vhrharmonize.io.progress import call_with_progress, reports_progress


def _upstream():
    from spectralmatch import create_footprints

    return create_footprints


@reports_progress
def create_footprints(*args, **kwargs):
    """Call SpectralMatch's create_footprints with its native parameters."""

    for name in ("dask_scheduler",):
        if isinstance(kwargs.get(name), list):
            kwargs[name] = tuple(kwargs[name])
    return call_with_progress(_upstream(), *args, **kwargs)


create_footprints.__parameter_sources__ = (_upstream,)


class CreateFootprints(SpectralMatchPlugin):
    executor_parameter = "executor"
    removes_scenes = True
    restores_scenes_from_outputs = True

    def updates_scenes(self, *, settings):
        return settings.get("param:seperate_multipolygons", False) is not False

    def run(self, *, params, shared):
        output = super().run(params=params, shared=shared)
        options = {**shared, **params}
        if options.get("seperate_multipolygons", False):
            return self.restore_scene_updates(params=options)
        return PluginResult(output) if "seperate_multipolygons" in params else output

    def restore_scene_updates(self, *, params):
        """Restore each saved component as a scene, without opening its raster."""
        import os
        import geopandas as gpd

        output = params["output_polygons"]
        if not params.get("seperate_multipolygons", False):
            return PluginResult(output)
        inputs = params["input_images"]
        if not isinstance(inputs, list):
            raise ValueError("Scene splitting requires an explicit input list")
        identity = lambda value: os.path.normcase(os.path.realpath(value))
        parents = {identity(filename): i for i, filename in enumerate(inputs)}
        if len(parents) != len(inputs):
            raise ValueError("Scene splitting requires distinct parent inputs")
        frame = gpd.read_file(output, layer=params.get("output_layer", "footprints"))
        field = params.get("image_field_name", "image")
        required = {field, "scene_id", "source_input", "source_image", "image_path",
                    "parent_scene_id", "component_index"}
        if not required.issubset(frame.columns):
            raise ValueError("Coverage GeoPackage lacks saved child scenes; regenerate or migrate it")
        if (frame.empty or frame.crs is None or frame[list(required)].isna().any().any()
                or frame.scene_id.duplicated().any()):
            raise ValueError("Saved coverage scenes must be nonempty, complete and unique")
        updates = []
        for row in frame.to_dict("records"):
            parent = parents.get(identity(row["source_input"]))
            scene_id = row["scene_id"]
            if parent is None:
                raise ValueError(f"Saved coverage parent is outside the current workflow: {row['source_input']}")
            if not isinstance(scene_id, str) or not scene_id.strip() or row[field] != scene_id:
                raise ValueError("Saved coverage image and scene IDs must agree")
            index = row["component_index"]
            if (isinstance(index, bool) or not isinstance(index, int) or index < 1
                    or scene_id != f"{row['source_image']}_coverage_{index}"):
                raise ValueError(f"Invalid saved component identity: {scene_id}")
            geometry = row[frame.geometry.name]
            if geometry is None or geometry.is_empty or not geometry.is_valid or geometry.geom_type != "Polygon":
                raise ValueError(f"Saved coverage must contain one valid polygon per child: {scene_id}")
            updates.append({"source_indices": [parent], "scene_id": scene_id,
                            "values": {"file_path": row["image_path"],
                                       "current_image_paths": row["image_path"],
                                       "basename": scene_id, "suffix": ""}})
        return PluginResult(output, scene_updates=updates)

    def can_reuse_outputs(self, *, params):
        """Allow normal core reuse of completed footprint and coverage files."""
        import os

        output = params.get("output_polygons")
        return isinstance(output, str) and not os.path.exists(output + ".incomplete")

    def scene_ids_to_remove(self, *, params, returned, scene_ids):
        """Remove images absent from the written footprints after this step runs."""
        import os
        import geopandas as gpd

        if params.get("seperate_multipolygons", False):
            return []  # Replacement scenes already omit parents with no coverage.

        def identity(filename):
            return os.path.normcase(os.path.realpath(filename))

        frame = gpd.read_file(params["output_polygons"], layer=params.get("output_layer", "footprints"))
        paths = params["input_images"]
        if not isinstance(paths, list) or len(paths) != len(scene_ids):
            raise ValueError("Scene removal requires one explicit input file per scene")
        if params.get("footprint_source") == "vector_bounds":
            field = params.get("image_field_name", "image")
            retained = set(frame[field].astype(str))
            removed = []
            for scene_id, filename in zip(scene_ids, paths):
                source = gpd.read_file(filename, layer=params.get("vector_layer"))
                identifiers = source[field].astype(str).unique()
                if len(identifiers) != 1:
                    raise ValueError("Each footprint vector must identify exactly one image")
                if identifiers[0] not in retained:
                    removed.append(scene_id)
            return removed
        retained = {identity(filename) for filename in frame["image_path"]}
        return [scene_id for scene_id, filename in zip(scene_ids, paths)
                if identity(filename) not in retained]

    target = "vhrharmonize.plugins.create_footprints:create_footprints"
    scope = "aggregate"
    input_dependency_paths = frozenset(["input_images", "metadata_csv", "outline_path"])
    input_existence_check_paths = input_dependency_paths
    input_protection_paths = input_dependency_paths
    input_hpc_staging_paths = input_dependency_paths
    output_path_resolution_paths = frozenset(["output_polygons"])
    output_dependency_paths = output_path_resolution_paths
    output_parent_creation_paths = output_path_resolution_paths
    output_collision_check_paths = output_path_resolution_paths
    output_validation_paths = output_path_resolution_paths
    output_invalid_removal_paths = output_path_resolution_paths
    output_temporary_cleanup_paths = output_path_resolution_paths
    output_hpc_staging_paths = output_path_resolution_paths
    output_hpc_download_paths = output_path_resolution_paths
    # can_reuse_outputs rejects unfinished streaming outputs.
    output_reuse_paths = output_path_resolution_paths
