from __future__ import annotations

import copy
from pathlib import Path

import pytest

from beach.config import default_config, to_grouped_layout
from beach.config._toml import load_toml_file
from beach.config.schema import load_schema, schema_errors

ROOT = Path(__file__).resolve().parents[3]


def test_export_schema_is_a_copy_of_the_one_in_cotocoa():
    source = ROOT / 'build/dependencies/ctca/schema/export.schema.json'
    if not source.exists():
        pytest.skip('fpm has not fetched CoToCoA')
    assert (ROOT / 'schemas/cotocoa-export.schema.json').read_bytes() == source.read_bytes()


def _example(name):
    return load_toml_file(ROOT / 'examples' / name)


def test_public_schema_accepts_only_grouped_layout():
    schema, _ = load_schema()
    assert schema['$ref'] == '#/$defs/groupedConfig'
    assert 'legacyConfig' not in schema['$defs']
    assert schema_errors(default_config(), schema)
    assert schema_errors(to_grouped_layout(default_config()), schema) == []


@pytest.mark.parametrize('path', sorted(ROOT.joinpath('examples').glob('*.toml')), ids=lambda p: p.name)
def test_schema_accepts_bundled_grouped_examples(path):
    schema, _ = load_schema()
    assert schema_errors(load_toml_file(path), schema) == []


def test_schema_distinguishes_fortran_integer_storage_from_real_values():
    schema, _ = load_schema()
    config = to_grouped_layout(default_config())
    for value in (-(2**31), 2**31 - 1):
        config['run']['rng_seed'] = value
        assert schema_errors(config, schema) == []
    for value in (-(2**31) - 1, 2**31, 1.0, True):
        config['run']['rng_seed'] = value
        assert schema_errors(config, schema)
    config = to_grouped_layout(default_config())
    config['particles']['species'][0]['distribution']['number_density_m3'] = 10**12
    del config['particles']['species'][0]['distribution']['number_density_cm3']
    assert schema_errors(config, schema) == []


def test_tree_parameter_schema_uses_runtime_omission_semantics():
    # Omitted theta/leaf_max are resolved by the runtime element-count table
    # (tests/fortran/test_dynamics_field_solver.f90), so the schema must not fill them.
    schema, _ = load_schema()
    solver = schema['$defs']['groupedConfig']['properties']['fields']['properties']['solver']['properties']
    for key in ('theta', 'leaf_max'):
        assert 'default' not in solver['tree']['properties'][key]


@pytest.mark.parametrize('key', ['field', 'outer_plasma', 'coupling', 'external_boundary', 'schema_version'])
def test_schema_rejects_unknown_top_level_keys(key):
    schema, _ = load_schema()
    config = to_grouped_layout(default_config())
    config[key] = {}
    assert schema_errors(config, schema)


@pytest.mark.parametrize('legacy_mesh', [
    {'mode': 'template'}, {'obj': {'path': 'unused.obj'}}, {'templates': [{'kind': 'plane'}]},
])
def test_schema_rejects_removed_mesh_keys(legacy_mesh):
    # The Fortran loader's rejection is test_app_config_parser mesh_parts_public_contract.
    schema, _ = load_schema()
    config = to_grouped_layout(default_config())
    config['mesh'] = legacy_mesh
    assert schema_errors(config, schema)


def test_schema_enforces_soft_discard_bounds_only_when_active():
    schema, _ = load_schema()
    config = to_grouped_layout(default_config())
    events = config['particles']['tracking'].setdefault('events', {})
    events.update(discard_count_grace=-1, discard_fraction_limit=-1.0, discard_charge_warning_c=-1.0)
    assert schema_errors(config, schema) == []
    events['policy'] = 'abort'
    assert schema_errors(config, schema) == []
    events.update(policy='soft_discard', discard_count_grace=0, discard_fraction_limit=1.0, discard_charge_warning_c=1e-30)
    assert schema_errors(config, schema) == []
    for key, value in [('discard_count_grace', -1), ('discard_count_grace', 0.5),
                       ('discard_fraction_limit', 0.0), ('discard_fraction_limit', 1.000001),
                       ('discard_fraction_limit', '1e-6'), ('discard_charge_warning_c', 0.0)]:
        invalid = copy.deepcopy(config)
        invalid['particles']['tracking']['events'][key] = value
        assert schema_errors(invalid, schema)


@pytest.mark.parametrize('action,valid', [('reflect', True), ('redistributed_reflect', True), ('unknown', False)])
def test_schema_species_boundary_actions(action, valid):
    schema, _ = load_schema()
    config = _example('beach.toml')
    config['particles']['species'][0]['boundary'] = {'z_high': action}
    assert (schema_errors(config, schema) == []) is valid


def test_schema_checks_source_and_current_channels():
    schema, _ = load_schema()
    config = _example('closed_photoelectron.toml')
    for path, value in [('charging.closure', 'unknown'), ('source.mode', 'volume_seed'),
                        ('source.deposit_opposite_charge_on_emit', False), ('charge_c', 1e-19)]:
        invalid = copy.deepcopy(config)
        node = invalid['particles']['species'][-1]
        parts = path.split('.')
        for part in parts[:-1]:
            node = node[part]
        node[parts[-1]] = value
        assert schema_errors(invalid, schema)
    species = config['particles']['species'][-1]
    species['charging'].update(closure='fixed_current', target_absorbed_current_a=-2e-6, target_emission_current_a=3e-6)
    assert schema_errors(config, schema) == []
    del species['charging']['closure']
    assert schema_errors(config, schema)


@pytest.mark.parametrize('key,values', [
    ('upstream_band_tolerance', [(0.2, True), (-0.1, False), (1.0, False)]),
    ('upstream_field_floor_v_m', [(2e-3, True), (0.0, True), (-1e-3, False)]),
    ('ion_pressure_factor', [(3.0, True), (0.0, False), (-1.0, False)]),
])
def test_schema_zhao_ranges(key, values):
    schema, _ = load_schema()
    for value, valid in values:
        config = _example('zero_current_refresh.toml')
        config['sheath']['zhao'][key] = value
        assert (schema_errors(config, schema) == []) is valid


def test_schema_checks_reflected_electron_switch():
    schema, _ = load_schema()
    config = _example('zero_current_refresh.toml')
    config['sheath']['coupling']['include_reflected_electrons'] = True
    assert schema_errors(config, schema) == []
    assert load_schema()[0]['$defs']['surfaceCurrentModel']['properties']['include_reflected_electrons']['default'] is True
    config['sheath']['coupling']['include_reflected_electrons'] = 'yes'
    assert schema_errors(config, schema)
    disabled = _example('zero_current.toml')
    disabled['sheath'] = {'closure': 'none', 'coupling': {'include_reflected_electrons': True}}
    assert schema_errors(disabled, schema)


def test_schema_checks_zhao_closure_and_refresh_keys():
    schema, _ = load_schema()
    config = _example('zero_current_refresh.toml')
    config['sheath']['coupling']['outflow_refresh_batches'] = -1
    assert schema_errors(config, schema)
    for key in ('response_backend', 'response_table_path', 'implicit_zero_mode', 'coupling_rtol'):
        invalid = _example('zero_current.toml')
        invalid['sheath'][key] = 'removed'
        assert schema_errors(invalid, schema)
    disabled = _example('zero_current.toml')
    disabled['sheath'] = {'closure': 'none'}
    assert schema_errors(disabled, schema) == []
    disabled['sheath']['zhao'] = {'branch': 'a'}
    assert schema_errors(disabled, schema)
    no_photo = _example('zero_current_no_photo.toml')
    no_photo['sheath']['zhao']['branch'] = 'c'
    assert schema_errors(no_photo, schema) == []
    no_photo['sheath']['zhao']['branch'] = 'a'
    assert schema_errors(no_photo, schema)


def test_schema_checks_fixed_reservoir_closure_keys():
    schema, _ = load_schema()
    column = _example('fixed_reservoir_finite_column.toml')
    presheath = _example('fixed_reservoir_presheath.toml')
    assert schema_errors(column, schema) == []
    assert schema_errors(presheath, schema) == []
    invalid = copy.deepcopy(column)
    del invalid['sheath']['fixed_reservoir']['height_m']
    assert schema_errors(invalid, schema)
    invalid = copy.deepcopy(presheath)
    invalid['sheath']['fixed_reservoir']['height_m'] = 50.0
    assert schema_errors(invalid, schema)
    for branch, valid_column, valid_presheath in (('b', True, False), ('b_nw', False, True), ('a', True, True)):
        for config, valid in ((column, valid_column), (presheath, valid_presheath)):
            variant = copy.deepcopy(config)
            variant['sheath']['fixed_reservoir']['branch'] = branch
            assert (schema_errors(variant, schema) == []) is valid, (branch, valid)
    with_zhao = copy.deepcopy(presheath)
    with_zhao['sheath']['zhao'] = {'upstream_field_floor_v_m': 0.002}
    assert schema_errors(with_zhao, schema)
    zhao = _example('zero_current.toml')
    zhao['sheath']['fixed_reservoir'] = {'closure': 'presheath'}
    assert schema_errors(zhao, schema)
    no_photo = copy.deepcopy(presheath)
    no_photo['sheath']['photoelectrons'] = {'source_scale': 0.0}
    del no_photo['sheath']['species']['photoelectron']
    assert schema_errors(no_photo, schema)


def test_schema_accepts_signed_wind_closures_with_or_without_sunlight():
    schema, _ = load_schema()
    for closure in ('diurnal', 'rarefaction'):
        config = _example('fixed_reservoir_diurnal.toml')
        fixed = config['sheath']['fixed_reservoir']
        fixed['closure'] = closure
        assert schema_errors(config, schema) == []
        for branch in ('a', 'b', 'b_out', 'b_nw'):
            fixed['branch'] = branch
            assert schema_errors(config, schema)
        fixed['branch'] = 'c'
        config['sheath']['photoelectrons'] = {'source_scale': 0.0}
        del config['sheath']['species']['photoelectron']
        assert schema_errors(config, schema) == []
        fixed['height_m'] = 50.0
        assert schema_errors(config, schema)


def test_schema_checks_crossflow_closure_keys():
    schema, _ = load_schema()
    crossflow = _example('fixed_reservoir_crossflow.toml')
    assert crossflow['sheath']['fixed_reservoir']['closure'] == 'crossflow'
    assert schema_errors(crossflow, schema) == []
    linear = copy.deepcopy(crossflow)
    linear['sheath']['fixed_reservoir']['closure'] = 'crossflow_linear'
    assert schema_errors(linear, schema) == []
    # The crossflow closures take no column height; crossflow has the branches a/b/c, crossflow_linear a/c.
    for config in (crossflow, linear):
        invalid = copy.deepcopy(config)
        invalid['sheath']['fixed_reservoir']['height_m'] = 50.0
        assert schema_errors(invalid, schema)
    for branch, valid_crossflow, valid_linear in (
        ('auto', True, True),
        ('a', True, True),
        ('b', True, False),
        ('c', True, True),
        ('b_out', False, False),
        ('b_nw', False, False),
    ):
        for config, valid in ((crossflow, valid_crossflow), (linear, valid_linear)):
            variant = copy.deepcopy(config)
            variant['sheath']['fixed_reservoir']['branch'] = branch
            assert (schema_errors(variant, schema) == []) is valid, (branch, valid)
    # steady and steady_linear are the names of sheath-model up to v0.6.0; BEACH does not accept them.
    for name in ('matched', 'steady', 'steady_linear'):
        unknown = copy.deepcopy(crossflow)
        unknown['sheath']['fixed_reservoir']['closure'] = name
        assert schema_errors(unknown, schema), name
    no_photo = copy.deepcopy(crossflow)
    no_photo['sheath']['photoelectrons'] = {'source_scale': 0.0}
    del no_photo['sheath']['species']['photoelectron']
    assert schema_errors(no_photo, schema)


def test_schema_checks_field_line_closure_keys():
    schema, _ = load_schema()
    base = _example('fixed_reservoir_crossflow.toml')
    fl = copy.deepcopy(base)
    fl['sheath']['fixed_reservoir'] = {
        'closure': 'field_line',
        'branch': 'auto',
        'imf_cone_angle_deg': 45.0,
        'field_line_x_r': -0.5,
        'field_line_side': -1,
        'field_line_radius_m': 1737.4e3,
        'field_line_transition': 'poisson',
        'field_line_gyro_escape': True,
    }
    assert schema_errors(fl, schema) == []

    # Night-side field_line without photoelectrons is valid.
    night = copy.deepcopy(fl)
    night['sheath']['fixed_reservoir']['field_line_x_r'] = 0.0
    night['sheath']['fixed_reservoir']['field_line_side'] = 1
    night['sheath']['photoelectrons'] = {'source_scale': 0.0}
    del night['sheath']['species']['photoelectron']
    assert schema_errors(night, schema) == []

    # Branch enum: auto, a, c allowed; b and b_out rejected.
    for branch, valid in (('auto', True), ('a', True), ('c', True), ('b', False), ('b_out', False)):
        variant = copy.deepcopy(fl)
        variant['sheath']['fixed_reservoir']['branch'] = branch
        assert (schema_errors(variant, schema) == []) is valid, (branch, valid)

    # height_m is forbidden for field_line.
    with_height = copy.deepcopy(fl)
    with_height['sheath']['fixed_reservoir']['height_m'] = 50.0
    assert schema_errors(with_height, schema)

    # Invalid parameter ranges are rejected.
    for key, bad_value in (
        ('imf_cone_angle_deg', 4.0),
        ('imf_cone_angle_deg', 95.0),
        ('field_line_x_r', 1.0),
        ('field_line_x_r', -1.0),
        ('field_line_side', 0),
        ('field_line_radius_m', 0.0),
        ('field_line_transition', 'frozen'),
    ):
        bad = copy.deepcopy(fl)
        bad['sheath']['fixed_reservoir'][key] = bad_value
        assert schema_errors(bad, schema), (key, bad_value)

    # Field-line-only keys are rejected on other closures.
    wrong_closure = copy.deepcopy(base)
    wrong_closure['sheath']['fixed_reservoir']['imf_cone_angle_deg'] = 45.0
    assert schema_errors(wrong_closure, schema)


def test_schema_requires_kind_and_describes_all_part_key_types():
    schema, _ = load_schema()
    config = _example('beach.toml')
    config['mesh']['parts'].append({'enabled': False})
    assert schema_errors(config, schema)
    config['mesh']['parts'][-1]['kind'] = 'obj'
    assert schema_errors(config, schema) == []
    config['mesh']['parts'][-1]['rotation'] = [0, 1]
    assert schema_errors(config, schema)


def test_upper_fourier_schema_rejects_invalid_switch_height():
    schema, _ = load_schema()
    config = _example('zero_current_refresh.toml')
    for invalid in ('on', True, [], {}):
        config['fields']['periodic']['upper_fourier'] = {'switch_height': invalid, 'mode_layers': 7}
        assert schema_errors(config, schema), invalid


@pytest.mark.parametrize('height', ['off', 'auto', 5e-4])
def test_upper_fourier_schema_types(height):
    schema, _ = load_schema()
    config = _example('zero_current_refresh.toml')
    config['fields']['periodic']['upper_fourier'] = {'switch_height': height, 'mode_layers': 7}
    assert schema_errors(config, schema) == []
    for invalid in (-1, 33, 2.5, True):
        config['fields']['periodic']['upper_fourier']['mode_layers'] = invalid
        assert schema_errors(config, schema)
