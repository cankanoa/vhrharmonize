"""Native footprint meshing controls are exposed and forwarded by VHR."""
import importlib
from pathlib import Path
from unittest.mock import Mock

import yaml

from vhrharmonize.parameters import function_parameters
from vhrharmonize.workflow.registry import load_plugin


def test_native_mesh_controls_and_optional_footprints(monkeypatch):
    module = importlib.import_module('vhrharmonize.plugins.markov_triangles')
    parameters = function_parameters(module.markov_triangles)
    assert 'mesh_spacing' not in parameters
    assert {key for key in parameters if key.startswith('mesh_')} == {'mesh_max_edge_length_by_seam_distance'}
    assert parameters['mesh_max_edge_length_by_seam_distance'].default == {0: 200}
    assert parameters['input_footprints'].default is None
    native = Mock(return_value='out.gpkg')
    monkeypatch.setattr(module, '_upstream', lambda: native)
    params = dict(input_images=['a.tif', 'b.tif'], input_footprints='footprints.gpkg',
                  output_mask='out.gpkg', mesh_max_edge_length_by_seam_distance={0: 20}, triangle_cost='0', edge_cost='{stat:edge_length}')
    assert load_plugin('markov_triangles').run(params=params, shared={}) == 'out.gpkg'
    native.assert_called_once_with(**params)


def test_worldview_mesh_defaults():
    root = Path(__file__).parents[1]
    paths = [root/'configs/example.worldview.yml',
             *sorted((root/'configs/drylands_groups').glob('*/*.worldview.yml'))]
    for path in paths:
        params = yaml.safe_load(path.read_text())['markov_triangles']
        assert 'param:mesh_spacing' not in params, path
        assert {key for key in params if key.startswith('param:mesh_')} == {'param:mesh_max_edge_length_by_seam_distance'}, path
        assert params['param:mesh_max_edge_length_by_seam_distance'] == {0: 200}, path
        assert params.get('param:input_footprints', params.get('param:input_footprints')) == 'const:footprints', path


def test_fixed_size_and_expressions_are_forwarded(monkeypatch):
    module = importlib.import_module('vhrharmonize.plugins.markov_triangles')
    parameters = function_parameters(module.markov_triangles)
    assert parameters['mesh_max_edge_length_by_seam_distance'].default == {0: 200}
    native = Mock(return_value='out.gpkg')
    monkeypatch.setattr(module, '_upstream', lambda: native)
    params = dict(input_images=['a.tif', 'b.tif'], input_footprints='footprints.gpkg',
                  output_mask='out.gpkg', mesh_max_edge_length_by_seam_distance={0: 20}, triangle_cost='0', edge_cost='{stat:edge_length}')
    assert load_plugin('markov_triangles').run(params=params, shared={}) == 'out.gpkg'
    native.assert_called_once_with(**params)
