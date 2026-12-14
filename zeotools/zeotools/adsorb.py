# -*- coding: utf-8 -*-
"""Adsorbate placement on zeolite structures.

Placement modes:

- ``acid``: the original Brønsted-site placement, using the first O-H pair.
- ``random``: collision-free rejection sampling in the periodic cell.
- ``heteroatom``: collision-free placement as close as practical to framework
  atoms that are not Si or O.  Falls back to random when none are present.
- ``auto``: try ``acid`` first, then fall back to random placement.

Templates ship in the single bundle ``data/templates.json``; call
:func:`list_templates` for the full catalogue.  Custom molecules can be
supplied by path or by a template directory.
"""
import json
import warnings
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd

from ._periodic import PT, T_ELEMENTS, abc2latt
from .geometry import (
    car2dir,
    dir2car,
    distance_matrix_pbc,
    find_neighbors,
    find_non_collision_rotation,
    rotate_axis,
)
from .io import read_structure
from .molecules import add_h, add_mol, normalize_molecule
from .parallel import pararun
from .structure import as_structure, concat, write_arc

_PKG_ROOT = Path(__file__).resolve().parent

_TEMPLATE_ALIASES = {
    # legacy names kept for compatibility
    'h2o': 'water',
    'co': 'carbon_monoxide',
    'nh3': 'ammonia',
    'c2h4': 'ethylene',
    'c2h4o': 'acetaldehyde',
    'c3h6': 'propylene',
    # common formula aliases
    'h2': 'hydrogen',
    'n2': 'nitrogen',
    'o2': 'oxygen',
    'co2': 'carbon_dioxide',
    'no': 'nitric_oxide',
    'no2': 'nitrogen_dioxide',
    'so2': 'sulfur_dioxide',
    'h2s': 'hydrogen_sulfide',
    'ch4': 'methane',
    'ch3oh': 'methanol',
    'c2h5oh': 'ethanol',
    'c5h5n': 'pyridine',
    'c6h6': 'benzene',
    'c7h8': 'toluene',
}

_GENERIC_ANGLES = tuple(float(a) for a in np.linspace(0, 360, 8,
                                                      endpoint=False))


def _find_arc_by_stem(directory, stem):
    stem = str(stem).lower()
    if not Path(directory).is_dir():
        return None
    for f in sorted(Path(directory).glob('*'), key=lambda x: x.name):
        if f.is_file() and f.suffix.lower() in {'.arc', ''} and \
                f.stem.lower() == stem:
            return f
    return None


def _template_key(molecule_name):
    key = str(molecule_name).strip().lower()
    if key.endswith('.arc'):
        key = key[:-4]
    return _TEMPLATE_ALIASES.get(key, key)


def list_templates():
    """Return the names of all built-in guest templates."""
    return sorted(_template_bundle()['templates'])


@lru_cache(maxsize=1)
def _template_bundle():
    path = _PKG_ROOT / 'data' / 'templates.json'
    try:
        with open(path, encoding='utf-8') as fh:
            bundle = json.load(fh)
    except FileNotFoundError as exc:
        raise FileNotFoundError(
            f'Built-in template bundle is missing: {path}. Reinstall zeotools, '
            'or pass template_path="/path/to/file.arc" to use your own '
            'template.') from exc
    except (json.JSONDecodeError, UnicodeDecodeError) as exc:
        raise ValueError(
            f'Built-in template bundle is corrupted: {path} ({exc}). '
            'Reinstall zeotools, or pass template_path="/path/to/file.arc" '
            'to use your own template.') from exc
    if not isinstance(bundle, dict) or 'templates' not in bundle:
        raise ValueError(
            f'Built-in template bundle has no "templates" section: {path}. '
            'Reinstall zeotools.')
    return bundle


def _default_anchor(source):
    """Binding-atom row for a loaded template (built-in metadata, else 0)."""
    if source.startswith('builtin:'):
        rec = _template_bundle()['templates'][source.split(':', 1)[1]]
        return int(rec.get('anchor', 0))
    return 0


def _load_template(molecule_name, template_path=None, template_dir=None):
    """Return ``(arc, source)`` for a built-in or user-supplied template.

    ``source`` is ``'builtin:<name>'`` for the bundled templates and the file
    path for anything read from disk.
    """
    if template_path is not None:
        p = Path(template_path)
        if not p.is_file():
            raise FileNotFoundError(f'Template file not found: {p}')
        return read_structure(p).arc.copy(), str(p)

    bundle = _template_bundle()
    key = _template_key(molecule_name)
    if key in bundle['templates']:
        rec = bundle['templates'][key]
        arc = pd.DataFrame(rec['atoms'], columns=bundle['columns'])
        return arc, f'builtin:{key}'

    direct = Path(molecule_name)
    if direct.is_file():
        return read_structure(direct).arc.copy(), str(direct)

    if template_dir is None:
        raise ValueError(
            f'{molecule_name} is not a built-in template. Call '
            'zt.list_templates() for the built-in names, or pass '
            'template_dir="/path/to/templates" or template_path="/path/to/file.arc".'
        )

    root = Path(template_dir)
    if not root.is_dir():
        raise NotADirectoryError(f'Template directory not found: {root}')

    candidates = []
    for base in (direct, root / direct.name, root / molecule_name):
        if not base.name:
            continue
        candidates.append(base)
        if base.suffix.lower() != '.arc':
            candidates.append(base.with_name(base.name + '.arc'))
            # fold the file name only: upper-case directory names are
            # significant on Linux
            for stem in (base.stem.upper(), base.stem.lower()):
                candidates.append(base.with_name(stem + '.arc'))

    stem = (direct.stem if direct.suffix else str(molecule_name)).lower()
    candidates.append(_find_arc_by_stem(root, stem))

    seen = set()
    for c in candidates:
        if c is None:
            continue
        cp = Path(c)
        if str(cp) in seen:
            continue
        seen.add(str(cp))
        if cp.is_file():
            return read_structure(cp).arc.copy(), str(cp)

    tried = ', '.join(str(Path(c)) for c in list(seen)[:8]) or str(root)
    raise FileNotFoundError(
        f'Template for {molecule_name!r} not found. Tried: {tried}'
    )


def _move_anchor_first(arc, anchor_index=0):
    arc = arc.reset_index(drop=True)
    if arc.empty:
        raise ValueError('template molecule is empty')
    idx = int(anchor_index)
    if idx == 0:
        return arc
    if idx < 0 or idx >= len(arc):
        raise IndexError(
            f'anchor_index={idx} is outside the template ({len(arc)} atoms)')
    return pd.concat([arc.iloc[[idx]], arc.drop(index=idx)],
                     ignore_index=True)


def _infer_anchor_neighbors(arc):
    types = arc['type'].to_numpy()
    coords = arc[['x', 'y', 'z']].to_numpy(dtype=float)
    if len(coords) < 2:
        return 0

    def _radius(symbol):
        try:
            return float(PT.loc[symbol, 'radius'])
        except KeyError:
            return 0.8

    r0 = _radius(types[0])
    d = np.linalg.norm(coords[1:] - coords[0], axis=1)
    cutoffs = np.array([(r0 + _radius(t)) * 1.35 + 0.15 for t in types[1:]],
                       dtype=float)
    return int(np.sum(d < cutoffs))


def _prepare_template(molecule_name='h2o', template_path=None,
                      template_dir=None, anchor_index=None,
                      anchor_neighbors=None):
    raw, source = _load_template(molecule_name, template_path, template_dir)
    if anchor_index is None:
        anchor_index = _default_anchor(source)
    anchor_index = int(anchor_index)
    arc = _move_anchor_first(raw, anchor_index)
    if anchor_neighbors is not None:
        cn = int(anchor_neighbors)
    else:
        cn = _infer_anchor_neighbors(arc)
    template = normalize_molecule(arc, cn)
    info = {
        'template_path': source,
        'template_name': str(molecule_name),
        'template_anchor': anchor_index,
        'template_neighbors': int(cn),
    }
    return template, info


def read_template_molecule(molecule_name='h2o', template_path=None,
                           template_dir=None, anchor_index=None,
                           anchor_neighbors=None):
    """Load a built-in or user-supplied molecule template.

    The binding atom is moved to row 0: the template's declared ``anchor``
    for built-ins (CO binds through C), row 0 otherwise, or ``anchor_index``
    when given.
    """
    template, _info = _prepare_template(
        molecule_name=molecule_name, template_path=template_path,
        template_dir=template_dir, anchor_index=anchor_index,
        anchor_neighbors=anchor_neighbors)
    return template


def _fractional_arc(st):
    latt = abc2latt(st.abc)
    frac = car2dir(latt, st.arc[['x', 'y', 'z']].to_numpy(dtype=float))
    out = st.arc.copy()
    out[['x', 'y', 'z']] = frac
    return out.reset_index(drop=True), latt


def _point_clearance(anchor, env_xyz, latt):
    if len(env_xyz) == 0:
        return float('inf')
    d = env_xyz - np.asarray(anchor, dtype=float)
    d -= np.round(d)
    return float(np.min(np.linalg.norm(d @ latt, axis=1)))


def _collision_free(guest_xyz, env_xyz, latt, collision_threshold):
    if len(env_xyz) == 0 or len(guest_xyz) == 0:
        return True
    delta = env_xyz[:, None, :] - guest_xyz[None, :, :]
    delta -= np.round(delta)
    return bool(np.all(np.linalg.norm(delta @ latt, axis=2) >=
                       float(collision_threshold)))


def _target_distance(guest_xyz, target_xyz, latt):
    if len(target_xyz) == 0 or len(guest_xyz) == 0:
        return float('inf')
    delta = target_xyz[:, None, :] - guest_xyz[None, :, :]
    delta -= np.round(delta)
    return float(np.min(np.linalg.norm(delta @ latt, axis=2)))


def _unit_vector(rng):
    v = rng.normal(size=3)
    n = float(np.linalg.norm(v))
    if n < 1e-12:
        return np.array([0.0, 0.0, 1.0])
    return v / n


def _guest_fraction(template, anchor_frac, direction, angle_deg, latt):
    direction = np.asarray(direction, dtype=float)
    n = float(np.linalg.norm(direction))
    if n < 1e-12:
        raise ValueError('guest placement direction is zero')
    direction = direction / n

    mol = add_mol(direction, template, distance=0.0)
    if float(angle_deg):
        mol = rotate_axis(mol, direction, angle_deg)
    frac = (car2dir(latt, mol[['x', 'y', 'z']].to_numpy(dtype=float)) +
            np.asarray(anchor_frac, dtype=float))
    return pd.DataFrame({
        'type': mol['type'].to_numpy(),
        'number': mol['number'].to_numpy(),
        'x': frac[:, 0],
        'y': frac[:, 1],
        'z': frac[:, 2],
        'charge': np.zeros(len(mol), dtype=float),
    })


def _finish_placement(st, env_frac, guest_frac, latt):
    out = concat(env_frac, guest_frac).copy()
    frac = np.mod(out[['x', 'y', 'z']].to_numpy(dtype=float), 1.0)
    out[['x', 'y', 'z']] = dir2car(latt, frac)
    n_host = int(len(env_frac))
    # F is a guest-template placeholder for H; never rewrite host atoms
    guest_rows = out.index[n_host:]
    out.loc[guest_rows[out.loc[guest_rows, 'type'] == 'F'], 'type'] = 'H'
    h_rows = out.index[out['type'] == 'H'].to_numpy()
    info = {
        'idH': int(h_rows[0]) if len(h_rows) else n_host,
        'n_host_atoms': n_host,
        'first_guest_index': n_host,
    }
    return type(st)(out, list(st.abc), en=st.en, fmt=st.source_format,
                    nframes=st.nframes, frame=st.frame), info


def _framework_hetero_rows(st):
    from .symmetry import framework_atoms

    mask = framework_atoms(st)
    types = st.arc['type'].to_numpy()
    return np.where(mask & (types != 'Si') & (types != 'O'))[0]


def _place_acid(st, template, env_frac, latt, collision_threshold=1.4,
                placement_length=2.7):
    info = {'mode': 'acid', 'success': False}
    t_mask = env_frac['type'].isin(T_ELEMENTS).to_numpy()
    o_mask = (env_frac['type'] == 'O').to_numpy()
    h_mask = (env_frac['type'] == 'H').to_numpy()
    T = env_frac[t_mask].reset_index(drop=True)
    O = env_frac[o_mask].reset_index(drop=True)
    H = env_frac[h_mask].reset_index(drop=True)
    T_rows = np.where(t_mask)[0]
    O_rows = np.where(o_mask)[0]
    if H.empty:
        info['reason'] = 'no H'
        return None, info

    d_oh = distance_matrix_pbc(O, H, latt, coords='frac')
    oi = np.where(d_oh[:, 0] < 1.05)[0]
    if len(oi) == 0:
        info['reason'] = 'no O-H site'
        return None, info
    oi = int(oi[0])

    d_to = distance_matrix_pbc(T, O, latt, coords='frac')
    ti = find_neighbors(d_to, oi, 2.5)
    if len(ti) == 0:
        info['reason'] = 'no T-O site'
        return None, info

    v1 = np.array(H.loc[0, ['x', 'y', 'z']] - O.loc[oi, ['x', 'y', 'z']],
                  dtype=float)
    v1 -= np.round(v1)
    n1 = float(np.linalg.norm(v1))
    if n1 < 1e-12:
        info['reason'] = 'zero O-H vector'
        return None, info
    v1 /= n1
    v2 = np.array(T.loc[ti[0], ['x', 'y', 'z']] - O.loc[oi, ['x', 'y', 'z']],
                  dtype=float)
    v2 -= np.round(v2)
    vn = np.cross(v1, v2)
    nvn = float(np.linalg.norm(vn))
    if nvn < 1e-12:
        # O-H and O-T collinear: pick any perpendicular direction
        tmp = np.array([1.0, 0.0, 0.0]) if abs(v1[0]) < 0.9 \
            else np.array([0.0, 1.0, 0.0])
        vn = np.cross(v1, tmp)
        nvn = float(np.linalg.norm(vn))
    vn /= nvn

    for m in (0, -0.1, 0.1, 0.2, -0.2, 0.3, -0.3, 0.4, -0.4):
        v3 = v1 + m * vn
        v3 = dir2car(latt, v3.reshape(1, 3)).flatten()
        v3 /= np.linalg.norm(v3)
        mol = add_mol(v3, template, distance=placement_length)
        result = find_non_collision_rotation(
            mol=mol,
            environment_arc=env_frac,
            lattice=latt,
            rotation_axis=v3,
            rotation_angles=range(0, 271, 30),
            anchor_position=O.loc[oi, ['x', 'y', 'z']].to_numpy(dtype=float),
            collision_threshold=collision_threshold,
        )
        if result is None:
            continue
        new_st, finish_info = _finish_placement(st, env_frac, result, latt)
        info.update({
            'success': True,
            **finish_info,
            'o_index': int(O_rows[oi]),
            't_index': int(T_rows[ti[0]]),
        })
        return new_st, info

    info['reason'] = 'no collision-free placement'
    return None, info


def _place_random(st, template, env_frac, latt, collision_threshold,
                  placement_length, rng, max_attempts):
    env_xyz = env_frac[['x', 'y', 'z']].to_numpy(dtype=float)
    if len(env_xyz) == 0:
        direction = _unit_vector(rng)
        anchor = rng.random(3)
        for angle in _GENERIC_ANGLES:
            guest = _guest_fraction(template, anchor, direction, angle, latt)
            return guest, {'anchor': anchor, 'mode': 'random', 'attempt': 0}

    cell_lengths = np.linalg.norm(np.asarray(latt, dtype=float), axis=1)
    min_cell = float(np.min(cell_lengths))
    placement_length = float(placement_length)
    low = max(float(collision_threshold) * 1.05, 1.6)
    high = max(min_cell * 0.45, placement_length)
    radii = sorted({round(x, 3) for x in (low, placement_length, high)
                    if low <= x <= max(high, low)})
    if not radii:
        radii = [low]

    for attempt in range(int(max_attempts)):
        if attempt % 3 == 0:
            anchor = rng.random(3)
        else:
            j = int(rng.integers(len(env_xyz)))
            radius = float(rng.choice(radii))
            offset = car2dir(latt, (_unit_vector(rng) * radius).reshape(1, 3))
            anchor = env_xyz[j] + offset[0]

        if _point_clearance(anchor, env_xyz, latt) < collision_threshold:
            continue

        for _ in range(2):
            direction = _unit_vector(rng)
            for angle in _GENERIC_ANGLES:
                guest = _guest_fraction(template, anchor, direction, angle,
                                        latt)
                if _collision_free(guest[['x', 'y', 'z']].to_numpy(float),
                                   env_xyz, latt, collision_threshold):
                    return guest, {
                        'anchor': np.asarray(anchor, dtype=float),
                        'direction': direction,
                        'rotation': float(angle),
                        'attempt': attempt,
                    }

    return None, {'reason': 'no collision-free random placement',
                  'attempts': int(max_attempts)}


def _place_near_hetero(st, template, env_frac, latt, target_rows,
                       collision_threshold, placement_length, rng,
                       max_attempts):
    env_xyz = env_frac[['x', 'y', 'z']].to_numpy(dtype=float)
    targets = env_xyz[np.asarray(target_rows, dtype=int)]
    info = {'mode': 'heteroatom', 'heteroatom_count': int(len(targets))}
    if len(targets) == 0:
        info['reason'] = 'no framework heteroatoms'
        return None, info

    cell_lengths = np.linalg.norm(np.asarray(latt, dtype=float), axis=1)
    min_cell = float(np.min(cell_lengths))
    placement_length = float(placement_length)
    radii = sorted({round(x, 3) for x in (
        collision_threshold * 1.15,
        collision_threshold * 1.45,
        placement_length * 0.80,
        placement_length,
        placement_length * 1.25,
        min(max(4.5, collision_threshold * 2.0), min_cell * 0.45),
        min(max(5.5, placement_length * 1.5), min_cell * 0.55),
    ) if x >= collision_threshold * 1.05})
    if not radii:
        radii = [collision_threshold * 1.2]

    per_target = max(8, int(np.ceil(max_attempts / max(len(targets), 1))))
    best = None
    attempts = 0
    stop = False

    for ti in rng.permutation(len(targets)):
        if stop:
            break
        target = targets[ti]
        for radius in radii:
            if stop:
                break
            for _ in range(per_target):
                if attempts >= int(max_attempts):
                    stop = True
                    break
                attempts += 1

                u = _unit_vector(rng)
                anchor = target + car2dir(latt, (u * radius).reshape(1, 3))[0]
                if _point_clearance(anchor, env_xyz, latt) < collision_threshold:
                    continue

                for d in (u, -u, _unit_vector(rng)):
                    for angle in _GENERIC_ANGLES:
                        guest = _guest_fraction(template, anchor, d, angle,
                                                latt)
                        gx = guest[['x', 'y', 'z']].to_numpy(float)
                        if not _collision_free(gx, env_xyz, latt,
                                               collision_threshold):
                            continue
                        score = _target_distance(gx, targets, latt)
                        if best is None or score < best[0]:
                            best = (score, guest, {
                                'anchor': np.asarray(anchor, dtype=float),
                                'direction': np.asarray(d, dtype=float),
                                'rotation': float(angle),
                                'target_index': int(target_rows[ti]),
                                'sample_radius': float(radius),
                                'attempt': int(attempts),
                                'guest_heteroatom_distance': float(score),
                            })
                            if score <= collision_threshold * 1.08:
                                stop = True
                                break
                    if stop:
                        break
                if stop:
                    break

    if best is None:
        info['reason'] = 'no collision-free heteroatom placement'
        info['attempts'] = int(attempts)
        return None, info

    score, guest, detail = best
    info.update({'success': True, **detail})
    return guest, info


def _place_adsorbed(st, molecule_name='h2o', collision_threshold=1.4,
                    placement_length=2.7, mode='acid', template_path=None,
                    template_dir=None, anchor_index=None, anchor_neighbors=None,
                    seed=None, max_attempts=3000, prefer_heteroatom=None):
    if prefer_heteroatom is not None:
        mode = 'heteroatom' if bool(prefer_heteroatom) else 'random'

    requested_mode = str(mode).lower()
    if requested_mode not in {'acid', 'auto', 'heteroatom', 'random'}:
        raise ValueError(
            "mode must be 'acid', 'auto', 'heteroatom' or 'random'")

    template, tpl_info = _prepare_template(
        molecule_name=molecule_name, template_path=template_path,
        template_dir=template_dir, anchor_index=anchor_index,
        anchor_neighbors=anchor_neighbors)

    info = {'host': None, 'guest': str(molecule_name), 'success': False,
            'requested_mode': requested_mode}
    info.update(tpl_info)

    env_frac, latt = _fractional_arc(st)
    current = requested_mode

    if current in ('acid', 'auto'):
        out, acid_info = _place_acid(
            st, template, env_frac, latt,
            collision_threshold=collision_threshold,
            placement_length=placement_length)
        info.update(acid_info)
        if out is not None:
            info['success'] = True
            info['mode'] = 'acid'
            return out, info
        if current == 'acid':
            return None, info
        current = 'random'

    rng = np.random.default_rng(seed)

    if current == 'heteroatom':
        rows = _framework_hetero_rows(st)
        if len(rows) == 0:
            current = 'random'
            info['fallback_reason'] = 'no framework heteroatoms'
        else:
            guest, place_info = _place_near_hetero(
                st, template, env_frac, latt, rows, collision_threshold,
                placement_length, rng, max_attempts)
            if guest is not None:
                new_st, finish_info = _finish_placement(st, env_frac, guest,
                                                        latt)
                info.update({'success': True, **place_info, **finish_info})
                return new_st, info
            info['fallback_reason'] = place_info.get('reason',
                                                     'no heteroatom placement')
            info.update({'attempts': place_info.get('attempts')})
            current = 'random'

    if current == 'random':
        guest, place_info = _place_random(
            st, template, env_frac, latt, collision_threshold,
            placement_length, rng, max_attempts)
        if guest is None:
            info.update({'mode': 'random', 'success': False, **place_info})
            return None, info
        new_st, finish_info = _finish_placement(st, env_frac, guest, latt)
        info.update({'mode': 'random', 'success': True, **place_info,
                     **finish_info})
        return new_st, info

    info['reason'] = f'unsupported placement mode: {mode}'
    return None, info


def place_adsorbed_molecule(st_or_path, molecule_name='h2o',
                            collision_threshold=1.4, placement_length=2.7,
                            mode='acid', template_path=None, template_dir=None,
                            anchor_index=None, anchor_neighbors=None, seed=None,
                            max_attempts=3000, prefer_heteroatom=None,
                            return_info=False):
    """Return a Structure with one guest placed, or None if no site fits."""
    out, info = _place_adsorbed(
        as_structure(st_or_path), molecule_name=molecule_name,
        collision_threshold=collision_threshold,
        placement_length=placement_length, mode=mode,
        template_path=template_path, template_dir=template_dir,
        anchor_index=anchor_index, anchor_neighbors=anchor_neighbors,
        seed=seed, max_attempts=max_attempts,
        prefer_heteroatom=prefer_heteroatom)
    if out is None and not return_info:
        _warn_placement_failure(info, molecule_name, mode)
    return (out, info) if return_info else out


def _warn_placement_failure(info, molecule_name, mode):
    reason = (info.get('reason') or info.get('fallback_reason')
              or 'no collision-free site found')
    rm = str(info.get('requested_mode', mode)).lower()
    alts = [m for m in ('random', 'heteroatom', 'acid') if m != rm]
    hint = 'try mode=' + '/'.join('"%s"' % m for m in alts)
    warnings.warn(
        'place_adsorbed_molecule: %s placement of %s failed (%s). %s, '
        'or pass return_info=True for details.'
        % (rm, molecule_name, reason, hint), stacklevel=3)


def add_adsorbed_molecule(name, input_dir, output_dir='output',
                          molecule_name='h2o', collision_threshold=1.4,
                          placement_length=2.7, mode='acid',
                          template_path=None, template_dir=None,
                          anchor_index=None, anchor_neighbors=None, seed=None,
                          max_attempts=3000, prefer_heteroatom=None):
    """Place one guest molecule into ``name.arc`` and write an output arc."""
    input_dir = Path(input_dir)
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    st = read_structure(input_dir / f'{name}.arc')
    out, info = _place_adsorbed(
        st, molecule_name=molecule_name,
        collision_threshold=collision_threshold,
        placement_length=placement_length, mode=mode,
        template_path=template_path, template_dir=template_dir,
        anchor_index=anchor_index, anchor_neighbors=anchor_neighbors,
        seed=seed, max_attempts=max_attempts,
        prefer_heteroatom=prefer_heteroatom)
    info['host'] = name
    if out is None:
        _warn_placement_failure(info, molecule_name, mode)
        return info

    guest_tag = Path(str(molecule_name)).stem.lower() or 'guest'
    output = (output_dir / f'{name}_add{guest_tag}_{info["idH"]}_'
              f'{info["n_host_atoms"]}.arc')
    write_arc(output, out, abc=st.abc, sort=False)
    info.update({'output': str(output), 'structure': out})
    return info


def batch_add_adsorbed_molecule(input_dir, output_dir='output',
                                molecule_name='h2o', collision_threshold=1.4,
                                placement_length=2.7, Ncore=2, mode='acid',
                                template_path=None, template_dir=None,
                                anchor_index=None, anchor_neighbors=None,
                                seed=None, max_attempts=3000,
                                prefer_heteroatom=None):
    """Place one guest per ``*.arc``; ``seed`` is offset per file (sorted by
    name) so placements are reproducible but independent across structures."""
    input_dir = Path(input_dir)
    output_dir = Path(output_dir)
    files = sorted(input_dir.glob('*.arc'))
    data = [(f.stem, input_dir, output_dir, molecule_name,
             collision_threshold, placement_length, mode, template_path,
             template_dir, anchor_index, anchor_neighbors,
             None if seed is None else seed + k, max_attempts,
             prefer_heteroatom)
            for k, f in enumerate(files)]
    return pararun(add_adsorbed_molecule, data, Ncore=Ncore)


def _place_co(st, molecule_name='co', centers=('Mn', 'Al', 'P')):
    template = read_template_molecule(molecule_name)
    latt = abc2latt(st.abc)
    arc = st.arc.copy()
    arc[['x', 'y', 'z']] = car2dir(latt, arc[['x', 'y', 'z']].to_numpy(
        dtype=float))
    t_mask = arc['type'].isin(list(centers)).to_numpy()
    T = arc[t_mask].reset_index(drop=True)
    T_rows = np.where(t_mask)[0]
    O = arc[arc['type'] == 'O'].reset_index(drop=True)
    d_oT = distance_matrix_pbc(O, T, latt, coords='frac')
    placements, logs = [], []
    for i in T.index:
        ti = find_neighbors(d_oT, i, 2.4)
        logs.append((int(T_rows[i]), len(ti)))
        if len(ti) == 0:
            continue
        # per-bond minimum image, then sum (not a single round of the sum)
        txyz = T.loc[i, ['x', 'y', 'z']].to_numpy(dtype=float)
        vecs = []
        for j in ti:
            d = O.loc[j, ['x', 'y', 'z']].to_numpy(dtype=float) - txyz
            d -= np.round(d)
            vecs.append(d)
        v1 = -np.sum(vecs, axis=0)
        if float(np.linalg.norm(v1)) < 1e-12:
            continue          # symmetric coordination: no unique direction
        v1 = dir2car(latt, v1.reshape(1, 3)).flatten()
        v1 /= np.linalg.norm(v1)
        mol = add_mol(v1, template, distance=1.8)
        result = find_non_collision_rotation(
            mol=mol,
            environment_arc=arc,
            lattice=latt,
            rotation_axis=v1,
            rotation_angles=[0],
            anchor_position=txyz,
            collision_threshold=1.6,
        )
        if result is None:
            continue
        out = concat(arc, result)
        out[['x', 'y', 'z']] = dir2car(
            latt, out[['x', 'y', 'z']].to_numpy(dtype=float))
        placements.append((int(T_rows[i]),
                           type(st)(out, list(st.abc), en=st.en,
                                    fmt=st.source_format,
                                    nframes=st.nframes, frame=st.frame)))
    return placements, logs


def place_co(st_or_path, molecule_name='co', centers=('Mn', 'Al', 'P')):
    """Return ``[(T_arc_row, Structure_with_CO), ...]`` for the given centers.

    ``T_arc_row`` is the full-structure row in ``st.arc``.  ``centers``
    defaults to Mn/Al/P — deliberately a subset of ``T_ELEMENTS`` because CO
    probes extra-framework metal / heteroatom centers, not every framework Si.
    """
    return _place_co(as_structure(st_or_path), molecule_name, centers)[0]


def add_co(input_dir, output_dir='output', molecule_name='co'):
    """Place CO on the Mn centres of MnO.arc (worked example)."""
    input_dir = Path(input_dir)
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    st = read_structure(input_dir / 'MnO.arc')
    placements, logs = _place_co(st, molecule_name=molecule_name)
    for i, cn in logs:
        print(f'Mn{i}: cn = {cn}')
    for i, out in placements:
        output = output_dir / f'MnO_add{molecule_name.lower()}_{i}.arc'
        write_arc(output, out, abc=st.abc, sort=False)


def add_proton(st_or_path, site_o_index, direction=None, distance=0.98):
    """Add a Brønsted acid proton to one framework O (BAS construction).

    ``site_o_index`` is the ``st.arc`` row of an O atom.  Without an explicit
    ``direction`` the H goes along the bisector of the O->T bonds, pointing
    away from the T neighbours (into the pore).  Returns a new Structure.
    """
    st = as_structure(st_or_path)
    df = st.arc.copy()
    if df.loc[site_o_index, 'type'] != 'O':
        raise ValueError(
            'add_proton: row %d is %s, not O (find O rows with '
            'structure.arc[structure.arc["type"]=="O"])'
            % (site_o_index, df.loc[site_o_index, 'type']))
    latt = abc2latt(st.abc)
    frac = df[['x', 'y', 'z']].to_numpy(dtype=float) @ np.linalg.inv(latt)
    o = frac[site_o_index]
    if direction is None:
        t_idx = [i for i, t in enumerate(df['type'])
                 if t in ('Si', 'Al', 'P', 'Ge', 'Ga', 'Ti')]
        nbrs = []
        for i in t_idx:
            d = frac[i] - o
            d -= np.round(d)
            n = float(np.linalg.norm(d @ latt))
            if 1.2 < n < 2.2:
                nbrs.append(d)
        if not nbrs:
            raise ValueError('add_proton: no T neighbour within 2.2 A of '
                             'the given O')
        s = sum((d / np.linalg.norm(d) for d in nbrs), start=np.zeros(3))
        direction = -s @ latt
    direction = np.asarray(direction, dtype=float)
    n = float(np.linalg.norm(direction))
    if n < 1e-12:
        raise ValueError('add_proton: direction is a zero vector')
    direction /= n
    cart_o = np.array(df.loc[site_o_index, ['x', 'y', 'z']], dtype=float)
    h = add_h(direction, distance=distance)
    h_xyz = cart_o + h[['x', 'y', 'z']].to_numpy(dtype=float)[0]
    row = {'type': 'H', 'number': 1,
           'x': h_xyz[0], 'y': h_xyz[1], 'z': h_xyz[2]}
    if 'charge' in df.columns:
        row['charge'] = 0.0
    extra = pd.DataFrame([row])[list(df.columns)]
    df2 = pd.concat([df, extra], ignore_index=True)
    return type(st)(df2, list(st.abc), en=st.en, fmt=st.source_format,
                    nframes=st.nframes, frame=st.frame)
