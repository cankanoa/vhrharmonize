# Individual SpectralMatch functions

These adapters import the installed SpectralMatch functions directly. Processing algorithms remain in that package. YAML uses the native parameter names, with explicit connections in `shared` and the processing steps in [the WorldView recipe](https://github.com/cankanoa/vhrharmonize/blob/main/configs/example.worldview.yml). Statistics functions and the old pipeline adapter are excluded.

All functions are available from `vhrharmonize` in Python and as `plugin: function_name` in YAML. Each has a generated `vhr function_name --config recipe.yml` command. Use explicit file lists in recipes for core dependency tracking, reuse, validation and HPC transfers. The full native parameter catalog, defaults and concise option comments are in the example recipe.

```python
from vhrharmonize import global_regression, merge_rasters

matched = global_regression(input_images=["a.tif", "b.tif"],
                            output_images=["a_global.tif", "b_global.tif"],
                            custom_nodata_value=-9999, output_dtype="float32")
merge_rasters(input_images=matched, output_image_path="mosaic.tif")
```

## joint_coregistration

::: vhrharmonize.plugins.joint_coregistration

## global_regression

::: vhrharmonize.plugins.global_regression

## hm_mog

This aggregate plugin fits Liu et al.’s HM-RRN-MoG on co-registered overlap pixels.
It writes one raster per scene. The first input anchors the radiometry by default.
Set `reference_index` to select a different input (one-based), `max_samples`
to bound the paired pixels read per overlap (default 65,536), and
`max_iterations` to limit EM updates (default 10). For a mosaic, the function
connects scenes through their largest overlaps. Each disconnected component
has its own anchor. Brightness beyond the sampled range maps to the nearest
fitted endpoint. [Paper, Algorithm 3](https://arxiv.org/abs/2111.12406)

To run this step on the current images in a WorldView recipe, place it after
aligned footprints and select the matching stages you want to evaluate.

```yaml
hm_mog:
  plugin: hm_mog
  core:run: true
  param:input_images: collect:current_image_paths
  param:input_footprints: const:footprints
  var:suffix: expr:var.suffix & '_hm_mog'
  var:current_image_paths: expr:const.temp_dir & '/hm_mog/' & var.basename & var.suffix & '.tif'
  param:output_images: collect:current_image_paths
  param:max_samples: 65536
```

::: vhrharmonize.plugins.hm_mog

## spatial_latent_change

This aggregate stage fits two-component histogram curves on registered overlaps and smoothly
interpolates them over each scene. It accepts the shared SpectralMatch I/O and execution settings.
Use the following stage after aligned footprints in a WorldView workflow.

```yaml
spatial_latent_change:
  plugin: spatial_latent_change
  core:run: true
  param:input_images: collect:current_image_paths
  param:input_footprints: const:footprints
  var:suffix: expr:var.suffix & '_slc'
  var:current_image_paths: expr:const.temp_dir & '/spatial_latent_change/' & var.basename & var.suffix & '.tif'
  param:output_images: collect:current_image_paths
  param:number_of_blocks: 500crs
  param:reference_index: 1
  param:max_samples: 8192
```

`image_threads` schedules overlap-block batches and output images. `tile_threads` shares
in-memory windows across band workers when applying the curves. Directory and executor
settings follow the other aggregate radiometric stages.

::: vhrharmonize.plugins.spatial_latent_change

## local_block_adjustment

::: vhrharmonize.plugins.local_block_adjustment

## align_rasters

::: vhrharmonize.plugins.align_rasters

## create_footprints

SpectralMatch owns both raw footprint creation and optional initial mosaic coverage.
The VHR adapter passes its native arguments through. `footprint_source: metadata`
uses the GeoJSON `geometry` in each ordered `metadata_records` entry without
reading raster pixels; the default `calculate_bounds` polygonizes validity masks.
Scalar metadata attributes are copied into the output. `metadata_crs` defaults to
EPSG:4326, and `epsg` optionally selects the output CRS.

Set `outline_path` (and optionally `outline_layer`) to define the goal area.
`image_rank_function` and `image_rank_descending` assign overlapping area to the
preferred image. `extrude_distance` buffers each owned area in projected CRS units,
clipped to its source footprint, preserving overlap for matching and movement.
Only connected components containing original owned area are retained: growth
cannot pick up detached source islands, but may join existing owned components.
Buffering also extends beyond the outline. Empty owners are omitted, and VHR
retains only the corresponding workflow scenes in their original order.

The WorldView recipe invokes `plugin: create_footprints` three times:

- `polygonize_images` runs per scene after cloud masking. It writes an individual
  `_footprint.gpkg` into the processed folder and validates cached vectors on reruns.
- `standardize_mosaic_coverage` uses `footprint_source: vector_bounds` with
  `input_images: collect:polygonized_footprint_path`. It reads those saved geometries,
  applies ranking and a margin, then `mask_mosaic_coverage` crops the rasters.
- `create_seamline_footprints` recalculates valid-data polygons after alignment and
  radiometric matching, directly before `postprocess_footprints` consumes them.

In vector mode `input_images` selects saved vectors, one original image per file.
`image_field_name` selects the ID column, while `image_path` contains the original
raster path. These identifiers and saved scalar attributes are retained; raster
files are not required or opened. `vector_layer` selects a layer, or defaults to
the first. Multiple features with the same image ID are combined before ranking.
Explicit `metadata_records` or CSV values override saved attributes with matching
names. VHR tracks and stages the vector files as dependencies and removes scenes
using their preserved image IDs.

The initial coverage recipe ranks each connected polygon component using:

```yaml
param:image_rank_function: >-
  5 * log(max({stat:polygon_area}, 1) / 1000000) / log(2)
  + 200 * {stat:gap_coverage_fraction}
  - ({var:view_zenith} + {var:solar_zenith})
```

`stat:polygon_area` is calculated from each component's geometry after outline clipping
and before ownership subtraction/buffering. Holes are subtracted. It uses squared
CRS units; the example uses metres, making `/1000000` an area in km². Doubling a
component's area offsets five degrees of worse combined view/solar zenith.
MultiPolygons are ranked as separate components with the same image ID and metadata,
so a small island cannot borrow a larger component's area bonus. The statistic is
not a table field; `var:area_crs` remains an ordinary arbitrary column reference.
Ranking without an area-statistic reference continues to operate per image.

`stat:gap_coverage_fraction` enables iterative gap filling in `create_footprints`.
It is zero for the first selection, which therefore uses the existing area/angle
preference. After each owner is chosen, the algorithm finds the largest connected
gap in the remaining available coverage and recomputes candidate scores. The
fraction is the candidate's intersection area with that gap divided by the gap's
area, from 0 to 1. Candidates that cover none of the gap are excluded from that
selection. A selected candidate owns all of its still-uncovered geometry, which
can also fill other gaps. The goal excludes outline areas with no source coverage.

At weight 200, covering 20 percentage points more of a gap adds 40 score points,
offsetting 40 degrees of worse combined zenith when the other terms are equal.
The area term remains each original clipped component's area, and image summaries
remain fixed across selections. Buffering happens after ownership and cannot
change gap scores. `weighted_score` records the score at selection and
`weighted_rank` records selection order; scores need not decrease across ranks.
This is a weighted tradeoff, not a guarantee of the fewest images. Expressions
without the gap statistic retain the existing one-time ranking. The gap statistic
requires a SpectralMatch version supporting it and is unavailable to weighted
seamlines and Markov image-quality ranking, which lack this coverage context.

Raw defaults preserve overlaps; outline/ranking/buffering recomputes coverage as
a group and replaces the polygon file only after success.

Set `param:do_postprocess_footprints: true` to call `postprocess_footprints` on
each owned piece before claiming its area. Optional
`param:postprocess_footprints_params: {}` forwards keyword arguments to that
function; omitted options inherit its current defaults. Input/output paths are
managed internally. Removed areas remain available to later candidates, and gap
ranking uses the cleaned ownership. With `stat:polygon_area`, each ranked component
is processed separately. A candidate removed entirely is skipped. The overlap
buffer and source clipping still happen afterward, retaining only components
containing owned area. This prevents new detached islands, but does not guarantee
that every retained component contains a raster pixel.

::: vhrharmonize.plugins.create_footprints

## postprocess_footprints

::: vhrharmonize.plugins.postprocess_footprints

## voronoi_center_seamline

::: vhrharmonize.plugins.voronoi_center_seamline

## weighted_seamline

::: vhrharmonize.plugins.weighted_seamline

## markov_triangles

`param:triangle_cost` and `param:edge_cost` are explicit expressions whose values
are summed, with no additional weighting or normalization. Defaults are `"0"`
for triangle assignments and edge length times (native Laplacian difference plus
0.25 times 100-unit Laplacian magnitude) for cut edges. For example:

```yaml
param:triangle_cost: "0.001 * {stat:triangle_area} * {stat:seed_distance}"
param:edge_cost: >-
  {stat:edge_length} * (laplacian_difference(gsds=["native"], bands=[1])
  + 0.25 * laplacian_magnitude(gsds=[100], bands=[1]))
param:mesh_max_edge_length_by_seam_distance: {0: 200}
param:seam_exploration_fraction: 0.10
param:sampling_batch_memory_mb: 256
```

The former distance-to-footprint curve, scalar mesh size, and old Markov rank/weight
parameters have been removed, including `input_polygons`. Use `input_footprints`.
Initialization follows distances
from low-coverage regions, resolving ties by footprint clearance and then the
first comparison candidate, never identifier sorting. Initially unused images
remain eligible. Each quadtree node solves once on a uniform mesh. The largest
edge length in the mapping sets its size in projected CRS units. The WorldView
example uses 200 metres. The exploration fraction sets the budget for measuring
additional edges. The solver accepts a proposed seam when measurements on every
cut edge confirm a lower cost.
The sampling budget is per worker and excludes the mesh, graph and cached costs.

The adapter uses bounded raster sampling inside SpectralMatch's node workers.
Each requested window is average-resampled with GDAL's chunked warper using a
32 MiB warp budget and a separate 32 MiB sample cache. This avoids coarse warped
VRT reads expanding to nearly an entire full-resolution, multiband source in RAM.
The native grid, band selection, NoData handling, fallback sampling and both
default cost terms are retained. The budgets exclude GDAL's separate block cache
and the mesh/solver arrays. The override runs in serial, process-pool and supplied
executor workers without changing the installed SpectralMatch files.

::: vhrharmonize.plugins.markov_triangles

## mask_rasters

Scene splitting belongs to `create_footprints`, normally the
`standardize_mosaic_coverage` step. Set `param:seperate_multipolygons: true`
there. After ranking, cleanup and buffering, final coverage is dissolved per
source and written as one polygon per child, with stable `_coverage_#` IDs.
The GeoPackage retains `scene_id`, `parent_scene_id`, `source_input`,
`source_image`, `image_path`, and `component_index`.

Core restores these child scenes from a completed GeoPackage during planning
when reuse is enabled. No raster calculations or original source reads are
needed to reconstruct the mapping. Existing downstream adjustments can then
satisfy the plan even when intermediate cropped rasters have been cleaned up.
Incomplete files are rejected. Old GeoPackages must be migrated or regenerated;
there is no legacy raster-splitting fallback.

```yaml
standardize_mosaic_coverage:
  plugin: create_footprints
  core:run: true
  core:require_outputs: param:output_polygons
  param:input_images: collect:polygonized_footprint_path
  param:footprint_source: vector_bounds
  const:coverage_mask: expr:const.temp_dir & '/coverage.gpkg'
  param:output_polygons: const:coverage_mask
  param:seperate_multipolygons: true

mask_mosaic_coverage:
  plugin: mask_rasters
  core:run: true
  param:input_images: collect:current_image_paths
  param:image_ids: collect:scene_id
  var:suffix: ""
  var:current_image_paths: expr:const.temp_dir & '/coverage/' & var.basename & '.tif'
  param:output_images: collect:current_image_paths
  core:requires: const:coverage_mask
  param:vector_mask: [include, const:coverage_mask, scene_id]
```

Masking has ordinary explicit output paths and never changes the scene list.
Each ID selects exactly one saved component, even when multiple children read
the same source raster. Missing or duplicate IDs fail instead of silently
masking the full parent. Native per-file reuse is also available through
`param:resume_from_outputs`.

Parent variables and protected source paths are inherited by children. Before
passing metadata to a later footprint calculation, refresh the ID:

```yaml
  var:footprint_metadata.scene_id: var:scene_id
  param:metadata_records: collect:footprint_metadata
```

To retain adjustment rasters, mark that step's outputs with
`core:require_outputs: param:output_images`. Disable automatic cleanup with
`core:delete_temp_steps_proactively: false` and `core:delete_temp_dir: false`
when retaining all intermediates is desired.

::: vhrharmonize.plugins.mask_rasters

## merge_rasters

::: vhrharmonize.plugins.merge_rasters

## merge_vectors

::: vhrharmonize.plugins.merge_vectors

## band_math

::: vhrharmonize.plugins.band_math

## create_cloud_mask_with_omnicloudmask

::: vhrharmonize.plugins.create_cloud_mask_with_omnicloudmask

## process_raster_values_to_vector_polygons

::: vhrharmonize.plugins.process_raster_values_to_vector_polygons

## compute_overviews

::: vhrharmonize.plugins.compute_overviews

## search_paths

::: vhrharmonize.plugins.search_paths

## create_paths

::: vhrharmonize.plugins.create_paths

## match_paths

::: vhrharmonize.plugins.match_paths
