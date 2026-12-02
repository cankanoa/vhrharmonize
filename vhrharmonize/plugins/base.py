"""Small plugin contract: receive explicit paths, parameters and shared settings."""

from __future__ import annotations
from dataclasses import asdict, dataclass, is_dataclass
from importlib import import_module
import inspect
import json


INPUT_PATH_FEATURES = (
    "input_dependency_paths",
    "input_existence_check_paths",
    "input_protection_paths",
    "input_hpc_staging_paths",
)
OUTPUT_PATH_FEATURES = (
    "output_path_resolution_paths",
    "output_dependency_paths",
    "output_target_paths",
    "output_parent_creation_paths",
    "output_collision_check_paths",
    "output_reuse_paths",
    "output_validation_paths",
    "output_invalid_removal_paths",
    "output_overview_calculation_paths",
    "output_temporary_cleanup_paths",
    "output_hpc_staging_paths",
    "output_hpc_download_paths",
)


def file_parameter_names(features, direction):
    """Collect argument names for routing, without enabling any other feature."""
    return set().union(
        *(names for key, names in features.items() if key.startswith(direction + "_"))
    )


def json_value(value):
    if is_dataclass(value):
        value = asdict(value)
    elif hasattr(value, "to_dict"):
        value = value.to_dict()
    return json.loads(json.dumps(value, default=str, allow_nan=False))


@dataclass
class PluginResult:
    """A normal return value plus optional replacement scenes after processing.

    Each scene update has source_indices (invocation-order parent records), a
    unique scene_id, and values to override inherited scene variables. One parent
    can produce many updates; several parents can produce one. None leaves the
    scene collection unchanged, while [] removes every scene. Plugins declaring
    updates_scenes must return this object even when reusing native outputs.
    """

    value: object
    scene_updates: list[dict] | None = None


class FunctionPlugin:
    executor_parameter = None
    writing_postfix_parameter = None
    tile_threads_parameter = None

    scope = "var"
    var_records_return = None  # Returned field (or "$" for the whole result) containing scenes.
    var_records_mode = "replace"  # replace | merge (preserve existing fields, keyed by scene ID).
    constant_values_return = None
    temporary_directory_context_paths = ()
    output_directory_context_paths = ()
    var_id_return = None
    var_path_return = None  # Primary path within each returned scene; used by core:satisfies and HPC mappings.
    source_file_protection_paths_return = None
    removes_scenes = False  # Runtime-only hook; never changes scene discovery/planning.
    restores_scenes_from_outputs = False
    directory_parameters = {}  # Declared directory context location -> function parameter accepting that directory.
    discovery_input_parameter = None  # Optional parameter name for discovery upload labels.
    # Each set contains function argument names, not filenames. Opt in separately.
    input_dependency_paths = frozenset()
    input_existence_check_paths = frozenset()
    input_protection_paths = frozenset()
    input_hpc_staging_paths = frozenset()

    output_path_resolution_paths = frozenset()
    output_dependency_paths = frozenset()
    output_target_paths = frozenset()  # Core fills this from core:require_outputs; adapters do not choose targets.
    output_parent_creation_paths = frozenset()
    output_collision_check_paths = frozenset()
    output_reuse_paths = frozenset()
    output_validation_paths = frozenset()
    output_invalid_removal_paths = frozenset()
    output_overview_calculation_paths = frozenset()
    output_temporary_cleanup_paths = frozenset()
    output_hpc_staging_paths = frozenset()
    output_hpc_download_paths = frozenset()

    def can_reuse_outputs(self, *, params):
        """Allow core reuse after file checks, or require this invocation to run.

        This read-only planning hook can reject unfinished products or parameters
        that require recomputation. It must not process inputs or remove scenes.
        Core still controls reuse and validates the requested output paths.
        """
        return True

    def updates_scenes(self, *, settings):
        """Whether this call can return PluginResult.scene_updates.

        settings contains raw param:/var:/const: YAML settings. Return True if
        uncertain: core waits for execution before planning downstream records.
        Processing is runtime-only. A plugin may separately opt into read-only
        scene restoration from its completed outputs during planning.
        """
        return False

    def restore_scene_updates(self, *, params):
        """Read PluginResult from completed outputs without processing inputs.

        Opt in with restores_scenes_from_outputs. Core checks reuse policy and
        declared outputs first. This hook must not write files or open source
        rasters; unavailable or inconsistent scene metadata must raise an error.
        """
        raise NotImplementedError

    def output_files(self, *, params):
        """Override actual file lists for outputs whose arguments are naming bases.

        Keys are declared output parameter names. This read-only hook runs during
        planning and execution; leave unresolved inputs out of the result. Function
        arguments retain their original values. Core uses these files for validation,
        reuse, collisions, cleanup, overviews and transfer.
        """
        return {}

    def worker_image_paths(self, function, args, kwargs):
        """Identify a submitted aggregate job's source images, or return ().

        Paths must identify the job itself, rather than shared reference files.
        Core restarts only failures mapping unambiguously to one scene.
        """
        return ()

    def scene_ids_to_remove(self, *, params, returned, scene_ids):
        """Return scene IDs to remove after this step succeeds (opt in with removes_scenes).

        Called in the parent during execution, including reused outputs where returned
        is None. scene_ids follows invocation order; a scene-scoped call sees one ID.
        Implementations must inspect their result or declared output files and leave
        inputs unchanged. Core compacts records before the next step executes.
        """
        return ()

    def worker_output_parameters(self, params):
        """Output parameters published by individual executor jobs, rather than the coordinator."""
        return frozenset()

    def worker_output_paths(self, function, args, kwargs):
        """Declared destinations completed by this worker job; empty for analysis-only jobs."""
        return ()

    def runtime_parameters(self, *, tile_threads):
        """Map workflow controls to explicitly declared function arguments.

        Override in an adapter to configure library-specific internal pools.
        The workflow injects the borrowed executor separately at execution time.
        """
        from os import cpu_count
        from vhrharmonize.parameters import function_parameters

        declared = {key: getattr(self, key) for key in
                    ("executor_parameter", "tile_threads_parameter", "writing_postfix_parameter")}
        accepted = None
        for key, name in declared.items():
            if name is None:
                continue
            if not isinstance(name, str) or not name.isidentifier():
                raise ValueError(f"{key} must be a parameter name or None")
            if accepted is None:
                accepted = set(function_parameters(self.function())) | self.options
            if name not in accepted:
                raise ValueError(f"{key} selects unsupported function parameter {name!r}")
        if self.executor_parameter is not None and self.executor_parameter == self.tile_threads_parameter:
            raise ValueError("Executor and tile-thread parameters must be different")
        values = {}
        if self.executor_parameter is not None:
            values[self.executor_parameter] = None
        if self.writing_postfix_parameter is not None:
            values[self.writing_postfix_parameter] = None
        if self.tile_threads_parameter is not None:
            values[self.tile_threads_parameter] = (cpu_count() or 1) if tile_threads in ("cpu", "num_cpu") else tile_threads
        return values

    def file_features(self):
        """Validate independent file-feature declarations without loading the function."""
        if self.scope not in {"var", "aggregate"}:
            raise ValueError("Plugin scope must be var or aggregate")
        if not isinstance(self.removes_scenes, bool):
            raise ValueError("removes_scenes must be a boolean")
        if self.removes_scenes and self.var_records_return is not None:
            raise ValueError("Scene removal cannot also replace or merge scene records")
        for name in (
            "var_records_return",
            "var_id_return",
            "var_path_return",
            "constant_values_return",
            "source_file_protection_paths_return",
        ):
            selector = getattr(self, name)
            if selector is not None and (not isinstance(selector, str) or not selector):
                raise ValueError(f"{name} must be a returned-field selector or None")
        if self.var_records_mode not in {"replace", "merge"}:
            raise ValueError("var_records_mode must be replace or merge")
        if self.var_records_mode == "merge" and not self.var_id_return:
            raise ValueError("Merging scenes requires var_id_return for stable scene identities")
        for name in ("temporary_directory_context_paths", "output_directory_context_paths"):
            selectors = getattr(self, name)
            if not isinstance(selectors, (tuple, list, set, frozenset)) or any(
                not isinstance(selector, str)
                or selector.split(".", 1)[0] not in {"const", "var"}
                or "." not in selector
                or not all(p.isidentifier() for p in selector.split(".")[1:])
                for selector in selectors
            ):
                raise ValueError(f"{name} must contain const.field or var.field JSON locations")
        locations = {*self.temporary_directory_context_paths, *self.output_directory_context_paths}
        if not isinstance(self.directory_parameters, dict) or any(
            location not in locations or not isinstance(parameter, str) or not parameter.isidentifier()
            for location, parameter in self.directory_parameters.items()
        ):
            raise ValueError("directory_parameters must map declared directory context locations to parameter names")
        if self.discovery_input_parameter is not None and (
            not isinstance(self.discovery_input_parameter, str) or not self.discovery_input_parameter.isidentifier()
        ):
            raise ValueError("discovery_input_parameter must be a parameter name or None")
        obsolete = {
            "scene_records_return",
            "scene_records_mode",
            "scene_id_return",
            "scene_path_return",
            "path_parameters",
            "output_parameters",
            "manages_reuse",
            "manages_overviews",
            "input_path_resolution_paths",
            "scene_records_during_planning",
            "scene_base_dir_return",
            "scene_input_paths_return",
            "scene_metadata_output_return",
            "output_context_checkpoint_paths",
        }
        removed = sorted(name for name in obsolete if hasattr(self, name))
        if removed:
            raise ValueError(
                "Removed plugin declarations: "
                + ", ".join(removed)
                + ". Use the explicit file features and context directory locations."
            )
        features = {}
        for name in (*INPUT_PATH_FEATURES, *OUTPUT_PATH_FEATURES):
            value = getattr(self, name)
            if not isinstance(value, (set, frozenset, tuple, list)) or any(
                not isinstance(item, str) or not item.isidentifier() for item in value
            ):
                raise ValueError(f"{name} must select function parameter names")
            features[name] = frozenset(value)
        overlap = file_parameter_names(features, "input") & file_parameter_names(features, "output")
        if overlap:
            raise ValueError(
                f"File parameters cannot be both inputs and outputs: {sorted(overlap)}"
            )
        return features

    target = ""
    aliases = {}
    options = set()  # Additional supported kwargs for functions with **kwargs.
    passthrough = False

    def stage_settings(self, *, settings, params, returned, path_mappings, file_paths,
                       discovery_paths, config_dir):
        """Return param: overrides for discovery reruns after HPC path relocation.

        Called only for discovery invocations that actually ran during planning.
        Inputs are detached copies: rewritten YAML settings, resolved local params,
        the function result, local-to-remote path mappings, individually mapped file
        paths, all discovered source paths, and the local YAML directory. The default
        needs no overrides; context-loaded steps do not rerun discovery or this hook.
        """
        return {}

    def function(self):
        module, name = self.target.split(":")
        return getattr(import_module(module), name)

    def arguments(self, function, params, shared):
        signature = inspect.signature(function)
        from vhrharmonize.parameters import function_parameters

        accepted = set(function_parameters(function)) | self.options

        def rename(values):
            return {self.aliases.get(key, key): value for key, value in values.items()}

        # Every plugin sees all shared settings; only supported function arguments
        # are forwarded. Explicit per-step settings override shared values.
        inherited = rename(shared)
        kwargs = {key: value for key, value in inherited.items() if key in accepted}
        explicit = rename(params)
        unknown = set(explicit) - accepted
        if unknown and not self.passthrough:
            raise ValueError(
                f"Unsupported {type(self).__name__} options: {', '.join(sorted(unknown))}"
            )
        kwargs.update(explicit)
        signature.bind(**kwargs)
        return kwargs

    def run(self, *, params, shared):
        from vhrharmonize.io.progress import reports_progress

        function = self.function()
        function = reports_progress(function)
        result = function(**self.arguments(function, params, shared))
        if isinstance(result, PluginResult):
            return PluginResult(json_value(result.value), json_value(result.scene_updates))
        return json_value(result)
