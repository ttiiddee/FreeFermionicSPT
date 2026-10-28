"""Reusable historical inputs, separate from the classification algorithm."""
from pathlib import Path
import numpy as np
from ..backend import Backend
from .models import chain, chern

CASE_NAMES = ('AIII1', 'D1', 'reflection1', 'A2', 'rotation2',
              'aii-inversion-clean', 'aii-inversion-disordered', 'aiii-clean',
              'aii-shear-nonperiodic', 'a-broken-tr-reference-phase',
              'diii-anisotropic-nonperiodic', 'bi-h1', 'bi-h3', 'bi-stack')
ALIASES = dict(chiral='AIII1', majorana='D1', reflection='reflection1',
               chern='A2', rotation='rotation2')


def load_example(name):
    """Return backend, input model, and identity metadata; never an expected label.

    Bismuth keeps the historical positive energy divisor 100. No automatic
    rescaling or bulk-gap search is performed by the example loader.
    """
    name = ALIASES.get(name, name)
    if name not in CASE_NAMES:
        raise ValueError('unknown example: ' + name)
    data = Path(__file__).resolve().parents[1] / 'tests/data'
    metadata = dict(case=name, source_energy_divisor=1, extra_symmetry_added=False)
    if name in ('AIII1', 'D1', 'reflection1'):
        model = chain({'AIII1': 'AIII', 'D1': 'D', 'reflection1': 'reflection'}[name])
        fixture = name + '.json'
    elif name in ('A2', 'rotation2'):
        model = chern()
        if name == 'rotation2':
            model.generators = [np.diag([1., 1j])]
        fixture = name + '.json'
    elif name in ('aii-inversion-clean', 'aii-inversion-disordered', 'aiii-clean'):
        from .cubic import build_model
        symmetry = 'AIII' if name == 'aiii-clean' else 'AII-inversion'
        model = build_model(symmetry=symmetry, mass=-1.,
                            disorder=.05 if name == 'aii-inversion-disordered' else 0.,
                            disorder_profile='thue-morse' if name == 'aiii-clean' else 'xz')
        fixture = symmetry + '3.json'
    elif name.startswith('bi-'):
        from .bismuth import build_model, build_stack
        model, _, _ = build_stack(scale=100.) if name == 'bi-stack' else build_model(
            1 if name == 'bi-h1' else 3, scale=100.)
        fixture = 'D3d-AII.json'
        metadata['source_energy_divisor'] = 100
    else:
        from .general import build_example, EXAMPLES
        model, _ = build_example(name)
        fixture = 'General-' + EXAMPLES[name].symmetry + '3.json'
    metadata.update(backend_file=str(data / fixture), model=model.name)
    return Backend.load(data / fixture), model, metadata
