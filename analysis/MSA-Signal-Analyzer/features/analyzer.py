"""The feature cloud of one AF3 prediction (layer 1): what is where.

    python -m analysis.MSA-Signal-Analyzer.features.analyzer <model.cif | AF3 output dir | archive> [-o cloud.npz]

A cloud is a dictionary of tables: ``residue`` (one row per residue),
``element`` (per helix, strand and loop), ``pair`` (per pair of elements),
``whole`` (numbers of the whole prediction) and ``matrix`` (C-alpha
coordinates, PAE, contact frequency over the samples). No reference is
involved; ``categories.py`` compares two clouds.
"""
from __future__ import annotations

import argparse
import json
import tempfile
from pathlib import Path

import numpy as np

from ..a3m import CLASS_OF, CLASSES
from . import contacts, geometry, secondary
from .ensemble import sample_spread
from .structure import Prediction, load_prediction

LOW_PLDDT = 50.0
TABLES = ('residue', 'element', 'pair', 'matrix')


def analyze(prediction: Prediction) -> dict:
    model = prediction.top
    sequence, ca, length = model.sequence, model.ca, len(model.sequence)
    dssp = secondary.run_dssp(model.path, length)
    reduced = secondary.reduce_states(dssp['state'])
    element = secondary.elements(reduced)
    kinds, start, end = element['type'], element['start'], element['end']
    count = len(kinds)
    element_of = np.repeat(np.arange(count), end - start)
    burial = contacts.burial(model, dssp['accessibility'])
    classes = np.array([CLASS_OF[letter] for letter in sequence])

    residue = dict(
        residue_class=classes,
        state=dssp['state'],
        reduced=reduced,
        **secondary.backbone_angles(model),
        **burial,
        **contacts.residue_counts(ca),
        plddt=model.plddt,
        element=element_of,
        # 0 at the first and 1 at the last residue of the element.
        element_position=(np.arange(length) - start[element_of]) / np.maximum(end - start - 1, 1)[element_of],
        partner=dssp['partner'],
    )

    axes = np.array([geometry.axis(ca[a:b], kind) for kind, a, b in zip(kinds, start, end)])
    element.update(
        length=end - start,
        moment=np.array([geometry.hydrophobic_moment(sequence[a:b], kind) for kind, a, b in zip(kinds, start, end)]),
        accessibility=np.array([burial['accessibility'][a:b].mean() for a, b in zip(start, end)]),
        plddt=np.array([model.plddt[a:b].mean() for a, b in zip(start, end)]),
        bend=np.array([geometry.bend(ca[a:b], kind) for kind, a, b in zip(kinds, start, end)]),
        end_distance=np.linalg.norm(ca[end - 1] - ca[start], axis=1),
        axis=axes,
        **contacts.strand_pairs(element_of, kinds, dssp['partner'], dssp['parallel']),
    )
    for name in CLASSES:
        element[f'share_{name}'] = np.array([(classes[a:b] == name).mean() for a, b in zip(start, end)])

    contact = np.triu(contacts.contact_map(ca))
    apart = contacts.separation(length)
    core = burial['core']
    whole = dict(
        helices=int((kinds == 'H').sum()),
        strands=int((kinds == 'E').sum()),
        share_helix=float((reduced == 'H').mean()),
        share_strand=float((reduced == 'E').mean()),
        share_coil=float((reduced == 'C').mean()),
        radius_of_gyration=geometry.radius_of_gyration(ca),
        contact_order=geometry.contact_order(ca),
        contacts_core_core=int((contact & core[:, None] & core[None, :]).sum()),
        contacts_core_surface=int((contact & (core[:, None] ^ core[None, :])).sum()),
        contacts_surface_surface=int((contact & ~core[:, None] & ~core[None, :]).sum()),
        plddt=float(model.plddt.mean()),
        plddt_low=float((model.plddt < LOW_PLDDT).mean()),
    )
    for name, (low, high) in contacts.RANGES.items():
        whole[f'contacts_{name}'] = int((contact & (apart >= low) & (apart < (high or length + 1))).sum())
    # Where each residue class ends up; NaN for a class the sequence lacks.
    for name in CLASSES:
        chosen = classes == name
        for label, values in (('buried', core), ('helix', reduced == 'H'), ('strand', reduced == 'E')):
            whole[f'{label}_{name}'] = float(values[chosen].mean()) if chosen.any() else float('nan')

    matrix = dict(ca=ca.astype(np.float32))
    if prediction.pae is not None:
        matrix['pae'] = prediction.pae.astype(np.float16)
        whole['pae'] = float(prediction.pae.mean())
    whole.update({key: float(value) for key, value in prediction.summary.items()})
    if prediction.samples:
        spread = sample_spread(model, reduced, prediction.samples)
        residue.update(spread['residue'])
        whole.update(spread['whole'], flexibility=float(spread['residue']['flexibility'].mean()))
        matrix['contact_frequency'] = spread['contact_frequency'].astype(np.float16)

    pair = geometry.element_pairs(ca, kinds, start, end, axes)
    return dict(sequence=sequence, residue=residue, element=element, pair=pair, whole=whole, matrix=matrix)


def save(cloud: dict, path) -> None:
    arrays = {f'{table}/{name}': values for table in TABLES for name, values in cloud[table].items()}
    np.savez_compressed(path, sequence=cloud['sequence'], whole=json.dumps(cloud['whole']), **arrays)


def load(path) -> dict:
    cloud = {table: {} for table in TABLES}
    with np.load(path) as data:
        for key in data.files:
            if '/' in key:
                table, name = key.split('/', 1)
                cloud[table][name] = data[key]
        cloud['sequence'] = str(data['sequence'])
        cloud['whole'] = json.loads(str(data['whole']))
    return cloud


def main(argv=None):
    parser = argparse.ArgumentParser(description='Feature cloud of one AF3 prediction')
    parser.add_argument('source', type=Path, help='model.cif, AF3 output directory or archive')
    parser.add_argument('-o', '--output', type=Path, help='write the cloud to this .npz')
    args = parser.parse_args(argv)
    with tempfile.TemporaryDirectory() as scratch:
        cloud = analyze(load_prediction(args.source, scratch))
    if args.output:
        save(cloud, args.output)
    print(json.dumps(cloud['whole'], indent=2))
    kinds, start, end = (cloud['element'][name] for name in ('type', 'start', 'end'))
    print('elements:', ' '.join(f'{kind}{a + 1}-{b}' for kind, a, b in zip(kinds, start, end)))


if __name__ == '__main__':
    main()
