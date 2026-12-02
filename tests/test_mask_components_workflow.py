"""Coverage files restore split scenes independently of raster calculations."""
from pathlib import Path

import geopandas as gpd
import pytest
from osgeo import gdal
from shapely.geometry import MultiPolygon, box, mapping

from vhrharmonize.workflow.engine import Workflow
from workflow_helpers import import_settings, stage


def recipe(tmp_path, make_test_raster):
    source = make_test_raster(tmp_path / 'source.tif', width=32, height=32, crs='EPSG:32605')
    geometry = MultiPolygon([box(2, -6, 10, 2), box(20, -20, 28, -12)])
    return {
        'shared': {'plugin': 'shared', 'core:run': True, 'core:log_to_console': False,
                   'core:show_progress': False, 'core:save_statistics_path': None,
                   'core:load_statistics_path': None, 'core:output_metadata_path': None,
                   'core:swap_temp_dir': 'const:temp_dir', 'core:cleanup_dirs': ['const:temp_dir'],
                   'core:concurrent_processing': 2, 'core:tile_threads': 1,
                   'core:delete_temp_steps_proactively': False, 'core:delete_temp_dir': False},
        'files': {**import_settings(source, tmp_path),
                  'var:footprint_metadata': {'scene_id': 'original-parent', 'quality': 12}},
        'coverage': {'plugin': 'create_footprints', 'core:run': True,
                     'core:require_outputs': 'param:output_polygons',
                     'param:input_images': 'collect:mul',
                     'param:output_polygons': str(tmp_path / 'output/coverage.gpkg'),
                     'param:footprint_source': 'metadata', 'param:metadata_crs': 'EPSG:32605',
                     'param:metadata_records': [{'scene_id': 'original-parent', 'geometry': mapping(geometry)}],
                     'param:seperate_multipolygons': True},
        'mask': {'plugin': 'mask_rasters', 'core:run': True,
                 'param:input_images': 'collect:current_image_paths',
                 'param:image_ids': 'collect:scene_id',
                 'param:vector_mask': ['include', str(tmp_path / 'output/coverage.gpkg'), 'scene_id'],
                 'core:requires': str(tmp_path / 'output/coverage.gpkg'),
                 'var:current_image_paths': "expr:const.temp_dir & '/' & var.basename & '.tif'",
                 'param:output_images': 'collect:current_image_paths'},
        'adjust': {'plugin': 'band_math', 'core:run': True,
                   'core:require_outputs': 'param:output_images',
                   'param:input_images': 'collect:current_image_paths', 'param:threshold_math': 'B1 + 2',
                   'var:current_image_paths': "expr:const.output_dir & '/' & var.basename & '_adjusted.tif'",
                   'param:output_images': 'collect:current_image_paths'},
        'footprints': {'plugin': 'create_footprints', 'core:run': True,
                       'core:require_outputs': 'param:output_polygons',
                       'param:input_images': 'collect:current_image_paths',
                       'var:footprint_metadata.scene_id': 'var:scene_id',
                       'param:metadata_records': 'collect:footprint_metadata',
                       'param:output_polygons': str(tmp_path / 'output/aligned.gpkg')},
    }


@pytest.mark.parametrize('cleanup', [False, True])
def test_saved_scenes_reuse_adjustments_without_recreating_missing_crops(tmp_path, make_test_raster, monkeypatch, cleanup):
    config = recipe(tmp_path, make_test_raster)
    config['shared']['core:delete_temp_steps_proactively'] = cleanup
    first = Workflow(config)
    assert first.barrier_index is not None
    assert not (tmp_path / 'output/coverage.gpkg').exists()
    first.run()
    expected = ['source_coverage_1', 'source_coverage_2']
    assert [r['id'] for r in first.records] == expected
    frame = gpd.read_file(tmp_path / 'output/aligned.gpkg')
    assert set(frame.scene_id) == set(expected)
    assert frame.quality.tolist() == [12, 12]
    crops = [tmp_path / 'temp' / f'{name}.tif' for name in expected]
    outputs = [tmp_path / 'output' / f'{name}_adjusted.tif' for name in expected]
    for filename in outputs:
        with gdal.Open(str(filename)) as ds:
            assert ds.RasterXSize == ds.RasterYSize == 8
            assert (ds.ReadAsArray() == 3).all()
    for path in crops:
        if cleanup:
            assert not path.exists()
        else:
            path.unlink()
    before = {path: (path.stat().st_size, path.stat().st_mtime_ns) for path in outputs}
    import spectralmatch
    def forbidden(*args, **kwargs):
        pytest.fail('Cached coverage/adjustments must not perform raster or footprint calculations')
    monkeypatch.setattr(spectralmatch, 'mask_rasters', forbidden)
    monkeypatch.setattr(spectralmatch, 'create_footprints', forbidden)
    second = Workflow(config).plan()
    assert second.barrier_index is None
    assert [r['id'] for r in second.records] == expected
    assert second.counts()['coverage']['loaded'] == 1
    assert second.counts()['adjust']['loaded'] == 1
    assert second.counts()['mask']['processing'] == 0
    second.run()
    assert {path: (path.stat().st_size, path.stat().st_mtime_ns) for path in outputs} == before
    assert not any(path.exists() for path in crops)
    assert (tmp_path / 'source.tif').exists()
    assert all(r['context']['var']['parent_scene_id'] for r in second.records)


def test_missing_one_adjustment_does_not_change_child_mapping(tmp_path, make_test_raster):
    config = recipe(tmp_path, make_test_raster)
    Workflow(config).run()
    expected = tmp_path / 'output/source_coverage_2_adjusted.tif'
    expected.unlink()
    workflow = Workflow(config).plan()
    assert workflow.barrier_index is None
    assert workflow.counts()['adjust']['processing'] == 1
    assert [r['id'] for r in workflow.records] == ['source_coverage_1', 'source_coverage_2']


def test_uncached_split_requires_preparation_before_staging(tmp_path, make_test_raster):
    config = recipe(tmp_path, make_test_raster)
    with pytest.raises(ValueError, match='run_to_step_before_prepare'):
        stage(config, tmp_path)
    assert not (tmp_path / 'output/coverage.gpkg').exists()


def test_old_coverage_schema_is_rejected_without_raster_work(tmp_path, make_test_raster):
    config = recipe(tmp_path, make_test_raster)
    output = tmp_path / 'output/coverage.gpkg'
    output.parent.mkdir()
    gpd.GeoDataFrame({'image': ['source'], 'image_path': [str(tmp_path / 'source.tif')]},
                     geometry=[box(2, -6, 10, 2)], crs=32605).to_file(output, layer='footprints')
    with pytest.raises(ValueError, match='lacks saved child scenes'):
        Workflow(config).plan()
    assert not (tmp_path / 'temp').exists()


def test_changed_parent_input_cannot_reuse_other_scenes(tmp_path, make_test_raster):
    config = recipe(tmp_path, make_test_raster)
    Workflow(config).run()
    config['coverage']['param:input_images'] = [str(tmp_path / 'unrelated.tif')]
    with pytest.raises(ValueError, match='outside the current workflow'):
        Workflow(config).plan()


def test_shared_split_option_restores_cached_scene_ids(tmp_path, make_test_raster):
    config = recipe(tmp_path, make_test_raster)
    config['shared']['param:seperate_multipolygons'] = True
    config['coverage'].pop('param:seperate_multipolygons')
    config['footprints']['param:seperate_multipolygons'] = False
    Workflow(config).run()
    restored = Workflow(config).plan()
    assert restored.barrier_index is None
    assert [r['id'] for r in restored.records] == ['source_coverage_1', 'source_coverage_2']


def test_cached_scenes_restore_after_an_earlier_required_step_runs(tmp_path, make_test_raster):
    config = recipe(tmp_path, make_test_raster)
    Workflow(config).run()
    before = {'side_output': {'plugin': 'file_source', 'core:run': True,
                              'core:require_outputs': 'param:output_path',
                              'param:input_path': 'var:mul',
                              'param:output_path': str(tmp_path / 'side.tif')}}
    config = {name: value for original_name, original_value in config.items()
              for name, value in ([*before.items(), (original_name, original_value)]
                                  if original_name == 'coverage' else [(original_name, original_value)])}
    workflow = Workflow(config).plan()
    assert workflow.barrier_index is not None
    workflow.run()
    assert [r['id'] for r in workflow.records] == ['source_coverage_1', 'source_coverage_2']
    assert (tmp_path / 'side.tif').exists()
