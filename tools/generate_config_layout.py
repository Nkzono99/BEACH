"""Generate grouped schema and Fortran paths from the Python layout declaration.

Run after editing beach/config/_layout.py. The scalar reader and its preflight
checks remain the owners of units, defaults, and physical constraints.
"""
from __future__ import annotations

import argparse
import copy
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
# The [export] table that CoToCoA reads: its schema, unchanged, for the revision in fpm.toml.
EXPORT_SCHEMA = ROOT / 'schemas/cotocoa-export.schema.json'
# As in src/config/bem_data_export_config.f90.
EXPORT_QUANTITIES = ('surface', 'charge', 'charge_density', 'potential')
EXPORT_INPUTS = ('e0', 'b0')
sys.path.insert(0, str(ROOT))
from beach.config._layout import (  # noqa: E402 (repository import after adding ROOT)
    CHOICES, PATHS, PRESERVED, SECONDARY_EMISSION_RULES, SPECIES_PATHS, reader_schema,
)


def object_rule():
    return {"type": "object", "additionalProperties": False, "properties": {}}


def insert(rule, path, value, *, structural=True):
    parts = path.split('.')
    for part in parts[:-1]:
        rule = rule.setdefault('properties', {}).setdefault(part, object_rule() if structural
                                             else {'type': 'object', 'properties': {}})
    rule.setdefault('properties', {})[parts[-1]] = copy.deepcopy(value)


def dereference(rule, schema):
    while '$ref' in rule:
        node = schema
        for segment in rule['$ref'][2:].split('/'):
            node = node[segment]
        rule = node
    return rule


def lookup(rule, path, schema):
    for segment in path.split('.'):
        rule = dereference(rule, schema)['properties'][segment]
    return rule


def map_constraint(rule, paths, schema, choices=None):
    """Project reader constraints onto grouped paths without a public reader schema."""
    rule = dereference(rule, schema)
    choices = choices or {}
    result = {}
    for key, value in rule.items():
        if key == 'properties':
            result.setdefault('properties', {})
            for name, constraint in value.items():
                constraint = copy.deepcopy(constraint)
                if name in choices:
                    inverse = {old: new for new, old in choices[name].items()}
                    if 'const' in constraint:
                        constraint['const'] = inverse[constraint['const']]
                    if 'enum' in constraint:
                        constraint['enum'] = [inverse[value] for value in constraint['enum']]
                insert(result, paths[name], constraint, structural=False)
        elif key == 'required':
            for name in value:
                node = result
                parts = paths[name].split('.')
                for part in parts[:-1]:
                    required = node.setdefault('required', [])
                    if part not in required:
                        required.append(part)
                    node = node.setdefault('properties', {}).setdefault(part, {})
                node.setdefault('required', []).append(parts[-1])
        elif key in {'allOf', 'anyOf', 'oneOf'}:
            mapped = [map_constraint(item, paths, schema, choices) for item in value]
            if key == 'allOf':
                result.setdefault(key, []).extend(mapped)
            else:
                result[key] = mapped
        elif key in {'not', 'if', 'then', 'else'}:
            result[key] = map_constraint(value, paths, schema, choices)
        else:
            result[key] = copy.deepcopy(value)
    return result


def add_export_schema(definitions):
    """Take the definitions of CoToCoA, and name what BEACH sends and takes."""
    definitions.update(json.loads(EXPORT_SCHEMA.read_text())['$defs'])
    definitions['export_connection']['properties']['from'] = {
        'type': 'string',
        'enum': [prefix + name for prefix in ('', 'beach.') for name in EXPORT_QUANTITIES],
        'description': 'Quantity to send, also as beach.QUANTITY. surface: a row for each mesh element. '
                       'charge [C], charge_density [C/m^2], potential [V]: a grid with the axis element.'}
    definitions['export_input']['properties']['to'] = {
        'type': 'string',
        'enum': [prefix + name for prefix in ('', 'beach.') for name in EXPORT_INPUTS],
        'description': 'Uniform field [x, y, z] to take, also as beach.NAME; it adds to fields.external. '
                       'e0: electric field [V/m]. b0: magnetic field [T], not with an outer sheath closure.'}


def generate_schema(schema):
    # New scalar declarations live beside their public paths, not in generated JSON.
    schema['$defs']['particles']['properties']['secondary_emission_max_generations'] = {
        'type': 'integer', 'minimum': 0, 'maximum': 2147483647, 'default': 3}
    schema['$defs']['surfaceCurrentModel']['properties']['secondary_electron_species'] = {
        'type': 'string', 'maxLength': 64}
    surface = schema['$defs']['surfaceCurrentModel']['properties']
    surface['fixed_reservoir_closure'] = {
        'type': 'string',
        'enum': ['crossflow', 'crossflow_linear', 'rarefaction', 'diurnal', 'field_line', 'presheath', 'finite_column'],
        'description': 'sheath.closure="fixed_reservoir" only. rarefaction uses a sonic inlet. diurnal selects crossflow for illuminated supersonic normal wind and rarefaction otherwise. field_line evaluates sheath-model oblique IMF field-line advection boundary conditions (branches a, c; sunlit or dark, optional gyro escape). crossflow and crossflow_linear are the crossflow model '
                       'of sheath-model (closures steady and steady_linear of the steady connected model up to '
                       'sheath-model v0.6.0; BEACH does not accept those names): '
                       'the plane conditions come from the inner layer between the surface and the sheath edge, the '
                       'electrons enter from the edge distribution of the root, and the far wind must be neutral and '
                       'current free (equal electron and ion density and drift toward z-high). crossflow traces the edge '
                       'electrons to the undisturbed wind (nonlinear edge condition); crossflow_linear linearizes the '
                       'exterior response. presheath adds a quasi-neutral outer region with electron replacement; '
                       'finite_column puts a 0 V top at height_m above the matching plane.'}
    surface['fixed_reservoir_height_m'] = {
        'type': 'number', 'exclusiveMinimum': 0,
        'description': 'Height [m] of the 0 V top above the matching plane. Required by, and only allowed for, '
                       'closure finite_column.'}
    surface['fixed_reservoir_branch'] = {
        'type': 'string', 'enum': ['auto', 'a', 'b', 'c', 'b_out', 'b_nw'], 'default': 'auto',
        'description': 'auto or one branch of the closure (rarefaction and diurnal: c; field_line: a, c; crossflow: a, b, c; crossflow_linear: a, c; presheath: a, b_out, '
                       'b_nw, c; finite_column: a, b, c). An explicit branch is the only one accepted, also on outflow '
                       'refresh.'}
    surface['imf_cone_angle_deg'] = {
        'type': 'number', 'minimum': 5.0, 'maximum': 90.0, 'default': 90.0,
        'description': 'closure="field_line" only. IMF cone angle theta_B between B and the solar wind [deg] in [5, 90].'}
    surface['field_line_x_r'] = {
        'type': 'number', 'exclusiveMinimum': -1.0, 'exclusiveMaximum': 1.0,
        'description': 'closure="field_line" only. Normalized perpendicular advection coordinate X_perp in (-1, 1). '
                       'If omitted with fixed sun and active photoelectrons, derived from solar_elevation_deg, '
                       'imf_cone_angle_deg and field_line_side. Required when source_scale=0 with fixed sun.'}
    surface['field_line_side'] = {
        'type': 'integer', 'enum': [-1, 1], 'default': -1,
        'description': 'closure="field_line" only. Half-line side (-1 or +1) in the (U, B) plane. For Parker '
                       'theta_B=45 deg, side=-1 with X_perp=0 is 09:00 LT sunlit (B parallel to normal) and '
                       'side=+1 with X_perp=0 is 21:00 LT night (B parallel to normal).'}
    surface['field_line_radius_m'] = {
        'type': 'number', 'exclusiveMinimum': 0.0, 'default': 1737400.0,
        'description': 'closure="field_line" only. Body radius R [m] used for the field-line rarefaction fan '
                       '(default 1737.4e3 m, lunar radius).'}
    surface['field_line_transition'] = {
        'type': 'string', 'enum': ['poisson', 'curvature'], 'default': 'poisson',
        'description': 'closure="field_line" only. Outer-to-inner sheath transition model: "poisson" (stretched '
                       'finite-Debye Poisson background, supports deep night) or "curvature" (sonic curvature field).'}
    surface['field_line_gyro_escape'] = {
        'type': 'boolean', 'default': False,
        'description': 'closure="field_line" only. When true, attenuate the escaping photoelectron source by '
                       'sheath-model maxwellian_gyro_escape when magnetic tilt psi > 0 and re-solve the sheath '
                       'self-consistently, crediting gyro-returned photoelectrons to surface return.'}
    surface['outflow_refresh_batches']['description'] = (
        'Outer sheath closures only. Re-solve the outer zero-current root every N accepted batches from the '
        'electron outflow observed at the z-high matching plane. 0 keeps the initial root.')
    schema['$defs']['surfaceCurrentModel']['properties']['include_reflected_electrons'] = {
        'type': 'boolean', 'default': True,
        'description': 'Outer sheath closures only; takes effect with outflow_refresh_batches > 0. Add ambient electrons that reflect '
                       'inside the cell and leave through the z-high matching plane to the outer emitted source; '
                       'the closure credits their tracked escape to the electron absorbed target and subtracts it '
                       'from the emitted-electron targets. Without photoelectrons and secondary electrons the reflected '
                       'electrons are the whole outer source and the electron targets are pinned to the root.'}
    species_names = {'type': 'array', 'items': {'type': 'string', 'minLength': 1, 'maxLength': 64}}
    schema['$defs']['sun'] = {
        'type': 'object', 'additionalProperties': False,
        'description': 'Lunar diurnal sun. Local frame x=east, y=north, z=up (outward normal of the z-high cell plane). '
                       'With model="diurnal" the hour angle advances with simulated time; photo_species rays become '
                       '-s, wind_species drifts become -|v| s with the configured speed, and couple_sheath sets the '
                       'outer sheath solar elevation, all at each batch midpoint. Configured rays, drifts and '
                       'elevation remain references.',
        'properties': {
            'model': {'type': 'string', 'enum': ['fixed', 'diurnal'], 'default': 'fixed'},
            'period_s': {'type': 'number', 'exclusiveMinimum': 0, 'default': 2551442.9,
                         'description': 'Synodic period [s].'},
            'hour_angle_at_start_deg': {'type': 'number', 'default': 0.0,
                                        'description': 'Hour angle at simulated time 0; negative is morning, 0 is noon.'},
            'latitude_deg': {'type': 'number', 'minimum': -90, 'maximum': 90, 'default': 0.0},
            'declination_deg': {'type': 'number', 'minimum': -90, 'maximum': 90, 'default': 0.0},
            'min_elevation_deg': {'type': 'number', 'minimum': -90, 'exclusiveMaximum': 90, 'default': 1.0,
                                  'description': 'A nonpositive minimum requires the diurnal, rarefaction or field_line fixed reservoir.'},
            'photo_species': {**species_names, 'description': 'photo_raycast species (inject_face z_high) whose ray follows the sun.'},
            'wind_species': {**species_names, 'description': 'Species whose drift direction follows the sun at the configured speed.'},
            'couple_sheath': {'type': 'boolean', 'default': True,
                              'description': 'Also set sheath.photoelectrons.solar_elevation_deg each batch.'},
        },
        # Schedule settings are rejected unless the schedule is diurnal.
        'allOf': [{'if': {'required': ['model'], 'properties': {'model': {'const': 'diurnal'}}},
                   'else': {'propertyNames': {'const': 'model'}}}],
    }
    properties = schema['$defs']['species']['properties']
    properties['kappa'] = {
        'type': 'number',
        'exclusiveMinimum': 1.5,
        'description': 'Optional 3D kappa index (> 1.5). Omit for a Maxwellian distribution. '
                       'temperature_k / temperature_ev remains the kinetic temperature T_kin, '
                       'so the core temperature is T_kin * (1 - 3 / (2 kappa)).',
    }
    for key, rule in SECONDARY_EMISSION_RULES.items():
        properties[f'secondary_emission_{key}'] = copy.deepcopy(rule)
    if 'secondary_emission' not in properties['source_mode']['enum']:
        properties['source_mode']['enum'].append('secondary_emission')
    schema['$defs']['output']['properties']['checkpoint_resume'] = {
        'type': 'string', 'enum': ['off', 'auto'], 'default': 'off',
        'description': 'auto resumes from the newest complete checkpoint in output.dir when one exists (a rerun of an '
                       'interrupted run), ahead of run.restart; otherwise the run starts as configured. Requires '
                       'output.enabled. off reads output.dir only through run.restart.'}
    periodic = schema['$defs']['periodic2']['properties']
    periodic['upper_fourier_switch_height'] = {
        'oneOf': [{'type': 'string', 'enum': ['off', 'auto']}, {'type': 'number'}],
        'default': 'off'}
    periodic['upper_fourier_mode_layers'] = {
        'type': 'integer', 'minimum': 0, 'maximum': 32, 'default': 0}
    if 'e_top_from_sheath' not in periodic['lower_boundary_model']['enum']:
        periodic['lower_boundary_model']['enum'].append('e_top_from_sheath')
    add_export_schema(schema['$defs'])
    reader = reader_schema(schema)
    grouped = object_rule()
    grouped['required'] = ['particles']
    for old,new in PATHS.items():
        try:
            rule = lookup(reader, old, schema)
        except KeyError:  # Online-only APIs are not advertised in released main.
            continue
        if new in CHOICES:
            rule = {'type': 'string', 'enum': list(CHOICES[new])}
        if new == 'fields.periodic.backend':
            rule = {'type':'string','enum':['cached_kneq0','panel_spectral_reference','finite_images'],
                    'description':'One owner of periodic field backend selection; split backends derive exclude_k0.'}
        insert(grouped,new,rule)
    for new,old in PRESERVED.items():
        # CoToCoA reads [export]; the reader of BEACH never sees it.
        insert(grouped,new,{'$ref': '#/$defs/export'} if new == 'export' else lookup(reader,old,schema))
    insert(grouped,'run.restart', {'type':'object','additionalProperties':False,
        'properties':{'from':lookup(reader,'output.restart_from',schema)},
        'description':'Presence resumes from a checkpoint. Omit from to search output.dir.'})
    species = object_rule()
    for old,new in SPECIES_PATHS.items():
        insert(species,new,schema['$defs']['species']['properties'][old])
    species['properties']['source']['required'] = ['mode']
    species['allOf'] = [{'if': {'not': {'required': ['source']}},
        'then': {'properties': {'sampling': {'properties': {
            'volume_macro_particles_per_batch': {'const': 0}}}}}}]
    species['allOf'].extend(map_constraint(rule, SPECIES_PATHS, schema)
                            for rule in schema['$defs']['species'].get('allOf', []))
    insert(grouped,'particles.species', {**copy.deepcopy(schema['$defs']['particles']['properties']['species']),
        'items':{'$ref':'#/$defs/groupedSpecies'}})
    distribution=species['properties']['distribution']
    distribution['allOf']=[{'not':{'required':list(pair)}} for pair in
                          [('number_density_cm3','number_density_m3'),('temperature_ev','temperature_k')]]
    descriptions={
        'run':'Batch clock, stopping target, random seed, and restart.',
        'domain':'Finite box geometry and periodic topology.',
        'mesh':'Surface geometry, OBJ input, groups, and templates.',
        'particles':'Boundary actions, reservoir, tracking, species, sampling and the diurnal sun.',
        'fields':'Field boundary, imposed fields, solver and periodic backend.',
        'sheath':'External sheath zero-current closure (Zhao or fixed reservoir), roles, photoelectron source and outer-root refresh.',
        'output':'Files, history, checkpoints and diagnostics.',
        'export':'Send the state of the surface to other programs of the same MPI job, and take uniform fields from them (CoToCoA).'}
    for key,description in descriptions.items():
        grouped['properties'][key]['description']=description
    grouped['allOf'] = [map_constraint(rule, {
        key: PATHS['sim.' + key] for key in schema['$defs']['sim']['properties']
    }, schema) for rule in schema['$defs']['sim'].get('allOf', [])]
    # Restart table presence is the public representation of the reader resume flag.
    grouped['allOf'].append({
        'if': {'required': ['run'], 'properties': {'run': {'required': ['restart']}}},
        'then': {'properties': {'output': {'properties': {'enabled': {'const': True}}}}},
    })
    for definition, container, paths in [
        ('surfaceCurrentModel', 'sheath', {key: PATHS['surface_current_model.' + key].removeprefix('sheath.')
            for key in schema['$defs']['surfaceCurrentModel']['properties']}),
        ('mesh', 'mesh', {key: PATHS.get('mesh.' + key, 'mesh.' + key).removeprefix('mesh.')
            for key in schema['$defs']['mesh']['properties']}),
        ('sun', 'particles.sun', {key: key for key in schema['$defs']['sun']['properties']}),
    ]:
        target = lookup(grouped, container, schema)
        for composition in ('allOf', 'anyOf', 'oneOf'):
            if composition in schema['$defs'][definition]:
                target[composition] = [map_constraint(rule, paths, schema,
                    {"model": CHOICES["sheath.closure"]} if definition == "surfaceCurrentModel" else {})
                    for rule in schema['$defs'][definition][composition]]
    definitions={**schema['$defs'], 'groupedConfig':grouped, 'groupedSpecies':species}
    return {'$schema':schema['$schema'],'title':'BEACH Parameter File',
        'description':'Grouped BEACH input (run/domain/mesh/particles/fields/sheath/output/export). Runtime preflight additionally checks physical combinations.',
        '$ref':'#/$defs/groupedConfig', '$defs':definitions}


def fortran_paths():
    paths={new:old for old,new in PATHS.items()}
    # CoToCoA takes [export] out of the document before BEACH reads it.
    paths.update({new:old for new,old in PRESERVED.items() if new != 'export'})
    paths.update({f'particles.species.{new}':f'particles.species.{old}'
                  for old,new in SPECIES_PATHS.items()})
    preserved={'domain','mesh.groups','mesh.parts','particles.species.boundary','particles.species.inflow'}
    containers={'', 'run.restart','particles.species'}
    for path in paths:
        parts=path.split('.')
        containers.update('.'.join(parts[:i]) for i in range(1,len(parts)))
    lines=['! Generated by tools/generate_config_layout.py; edit beach/config/_layout.py.',
           'module bem_config_layout_paths','  implicit none','  private',
           '  public :: reader_layout_path, grouped_layout_table','contains',
           '  !> Return the existing reader path for one grouped setting.',
           '  function reader_layout_path(path) result(reader_path)',
           '    character(len=*), intent(in) :: path',
           '    character(len=:), allocatable :: reader_path',
           '    select case (path)']
    for new,old in paths.items():
        lines.extend([f"    case ('{new}')",f"      reader_path = '{old}'"])
    lines.extend(['    case default',"      reader_path = ''",'    end select',
                  '  end function reader_layout_path', '',
                  '  !> Recognize structural tables, rejecting unknown empty groups.',
                  '  logical function grouped_layout_table(path) result(known)',
                  '    character(len=*), intent(in) :: path','    select case (path)'])
    for path in sorted(containers-preserved):
        lines.extend([f"    case ('{path}')",'      known = .true.'])
    lines.extend(['    case default','      known = .false.','    end select',
                  '  end function grouped_layout_table','end module bem_config_layout_paths',''])
    return '\n'.join(lines)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true')
    args=parser.parse_args()
    schema=generate_schema(json.loads((ROOT/'schemas/beach.schema.json').read_text()))
    contents=json.dumps(schema,ensure_ascii=False,indent=2)+'\n'
    outputs={ROOT/path:contents for path in ['schemas/beach.schema.json',
        'beach/config/schemas/beach.schema.json','plugins/beach-context/references/schemas/beach.schema.json']}
    outputs[ROOT/'src/config/bem_config_layout_paths.f90']=fortran_paths()
    stale=[]
    for path,text in outputs.items():
        if args.check:
            if not path.exists() or path.read_text()!=text:
                stale.append(str(path.relative_to(ROOT)))
        else:
            path.write_text(text)
    if stale:
        raise SystemExit('Run tools/generate_config_layout.py: '+', '.join(stale))

if __name__=='__main__':
    main()
