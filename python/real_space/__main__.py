"""Run `python -m real_space --help` for the numerical hemisphere entry."""
import argparse
import importlib.util
import json
from pathlib import Path
import sys
from . import Backend, classify_real_space, __version__
from .core import json_safe
from .examples import CASE_NAMES, ALIASES, load_example


def main(argv=None):
    parser = argparse.ArgumentParser(description='Numerical upper-hemisphere real-space classification; no certification.')
    parser.add_argument('--version', action='version', version=__version__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument('--example', choices=[*CASE_NAMES, *ALIASES])
    source.add_argument('--model', type=Path, help='Python file defining build_model(backend); executes local code')
    symmetry = parser.add_mutually_exclusive_group()
    symmetry.add_argument('--symmetry-file', type=Path,
                          help='trusted GAP function body returning symmetry info or its algebra')
    symmetry.add_argument('--template', choices=['point', 'magnetic-point', 'spin-point'],
                          help='build the symmetry from a named GAP template')
    parser.add_argument('--group', help='point group name or complete spin catalog ID')
    parser.add_argument('--dimension', type=int, help='spatial dimension of the model')
    parser.add_argument('--catalog-dimension', type=int, choices=[1, 2, 3],
                        help='dimension of the named symmetry catalog')
    parser.add_argument('--lift', choices=['spin-half', 'spinless'])
    parser.add_argument('--az-class', help='tenfold-way class for the template')
    parser.add_argument('--gap', help='GAP executable to build symmetry data')
    parser.add_argument('--radius', '--R', dest='R', type=float, required=True,
                        help='single hemisphere radius R; active sites satisfy |x| < R')
    parser.add_argument('--max-dimension', type=int, default=4096, help='maximum real regular component order')
    parser.add_argument('--max-sites', type=int, default=20000)
    parser.add_argument('--max-orbit-dimension', type=int, default=2048)
    parser.add_argument('--rtol', type=float, default=1e-8)
    parser.add_argument('--atol', type=float, default=1e-10)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args(argv)
    template_fields = dict(group=args.group, dimension=args.dimension, lift=args.lift,
                           azClass=args.az_class, catalogDimension=args.catalog_dimension)
    template_fields = {k: v for k, v in template_fields.items() if v is not None}
    if template_fields and args.template is None:
        parser.error('symmetry template options require --template')
    if args.template is not None and args.group is None:
        parser.error('--template requires --group')
    has_symmetry = args.template is not None or args.symmetry_file is not None
    if args.model is not None and not has_symmetry:
        parser.error('--model requires --template or --symmetry-file')
    if args.example is not None and has_symmetry:
        parser.error('--example already supplies its full symmetry backend')
    try:
        if args.example:
            backend, model, metadata = load_example(args.example, gap=args.gap)
        else:
            metadata = dict(model_file=str(args.model.resolve()))
            if args.template is not None:
                metadata['symmetry_template'] = dict(template=args.template, **template_fields)
                backend = Backend.from_template(**metadata['symmetry_template'], gap=args.gap)
            else:
                metadata['symmetry_file'] = str(args.symmetry_file.resolve())
                backend = Backend.from_gap_file(args.symmetry_file, gap=args.gap)
            spec = importlib.util.spec_from_file_location('real_space_user_model', args.model.resolve())
            if spec is None or spec.loader is None:
                raise ValueError('cannot load the model file')
            module = importlib.util.module_from_spec(spec)
            sys.modules[spec.name] = module
            spec.loader.exec_module(module)
            model = module.build_model(backend)
        result = classify_real_space(backend, model, R=args.R, max_dimension=args.max_dimension,
            max_sites=args.max_sites, max_orbit_dimension=args.max_orbit_dimension,
            rtol=args.rtol, atol=args.atol)
        summary = result.summary()
        summary['diagnostics'].update(source=metadata, package_directory=str(Path(__file__).resolve().parent),
                                      real_space_version=__version__)
        exit_code = 0 if result.status == 'classified' else 2
    except (ValueError, OSError, ImportError) as error:
        summary = dict(status='invalid_input', label=None, diagnostics=dict(reason=str(error), certified=False))
        exit_code = 1
    payload = json.dumps(json_safe(summary), indent=2, allow_nan=False) + '\n'
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(payload, encoding='utf-8')
    print(payload, end='')
    return exit_code


if __name__ == '__main__':
    sys.exit(main())
