"""Run `python -m real_space --help` for the numerical hemisphere entry."""
import argparse
import importlib.util
import json
import math
from pathlib import Path
import sys
import numpy as np
from . import Backend, classify_real_space, __version__
from .examples import CASE_NAMES, ALIASES, load_example


def json_safe(value):
    if isinstance(value, dict):
        return {str(k): json_safe(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_safe(v) for v in value]
    if isinstance(value, np.generic):
        return json_safe(value.item())
    if isinstance(value, float) and not math.isfinite(value):
        return None
    return value


def main(argv=None):
    parser = argparse.ArgumentParser(description='Numerical upper-hemisphere real-space classification; no certification.')
    parser.add_argument('--version', action='version', version=__version__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument('--example', choices=[*CASE_NAMES, *ALIASES])
    source.add_argument('--model', type=Path, help='Python file defining build_model(backend); executes local code')
    parser.add_argument('--backend', type=Path, help='GAP JSON; required with --model')
    parser.add_argument('--radius', '--R', dest='R', type=float, required=True,
                        help='single hemisphere radius R; active sites satisfy |x| < R')
    parser.add_argument('--max-dimension', type=int, default=4096, help='maximum real regular component order')
    parser.add_argument('--max-sites', type=int, default=20000)
    parser.add_argument('--max-orbit-dimension', type=int, default=2048)
    parser.add_argument('--rtol', type=float, default=1e-8)
    parser.add_argument('--atol', type=float, default=1e-10)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args(argv)
    if args.model is not None and args.backend is None:
        parser.error('--model requires --backend')
    if args.example is not None and args.backend is not None:
        parser.error('--example already supplies its full symmetry backend')
    try:
        if args.example:
            backend, model, metadata = load_example(args.example)
        else:
            backend = Backend.load(args.backend)
            spec = importlib.util.spec_from_file_location('real_space_user_model', args.model.resolve())
            if spec is None or spec.loader is None:
                raise ValueError('cannot load the model file')
            module = importlib.util.module_from_spec(spec)
            sys.modules[spec.name] = module
            spec.loader.exec_module(module)
            model = module.build_model(backend)
            metadata = dict(model_file=str(args.model.resolve()), backend_file=str(args.backend.resolve()))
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
