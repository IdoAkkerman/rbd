#!/usr/bin/env python3
#-------------------------------------------------------------------------------
# This file is part of the RBD application
#
# Regenerate the "ref_condition" of the regression examples with test_rbd.
#
#   update_references.py <test_rbd> [file.json ...] [--write]
#
# Without files: all examples/*.json that have a "ref_condition".
# Without --write: only report the change per quantity (nothing is written).
#
# Regenerate references only for an understood, explained change in the
# results, never to make a failing test pass.
#-------------------------------------------------------------------------------
import json
import math
import os
import subprocess
import sys
import tempfile


def fmt(value, indent, column=None):
    """Json text in the layout of the example files: one matrix row per line.
    indent: indentation of the enclosing line, column: where value starts."""
    pad = ' '*indent
    if isinstance(value, dict):
        items = [f'{pad}   "{k}": {fmt(v, indent + 3, indent + 3 + len(k) + 4)}'
                 for k, v in value.items()]
        return '{\n' + ',\n'.join(items) + f'\n{pad}}}'
    if isinstance(value, list) and value and isinstance(value[0], list):
        rows = [json.dumps(r).replace(',', ', ').replace(',  ', ', ') for r in value]
        return '[' + (',\n' + ' '*(column + 1)).join(rows) + ']'
    return json.dumps(value).replace(',', ', ').replace(',  ', ', ')


def file_text(data):
    blocks = [f'   "{k}": {fmt(v, 3, 3 + len(k) + 4)}' for k, v in data.items()]
    return '{\n' + ',\n'.join(blocks) + '\n}\n'


def flatten(v):
    if isinstance(v, list):
        return [x for e in v for x in flatten(e)]
    return [v]


def difference(old, new):
    """Largest absolute difference per quantity"""
    out = {}
    for key in sorted(set(old) | set(new)):
        if key not in old or key not in new:
            out[key] = 'added' if key in new else 'removed'
            continue
        a, b = flatten(old[key]), flatten(new[key])
        out[key] = max(abs(x - y) for x, y in zip(a, b)) if len(a) == len(b) else 'size changed'
    return out


def new_reference(test_rbd, data):
    """Final state of test_rbd for the input without its reference"""
    case = {k: v for k, v in data.items() if k != 'ref_condition'}
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, 'case.json')
        with open(path, 'w') as f:
            f.write(file_text(case))
        run = subprocess.run([test_rbd, path], capture_output=True, text=True, cwd=tmp)
    marker = '"ref_condition" : \n'
    if marker not in run.stdout:
        sys.exit(f'test_rbd failed:\n{run.stdout}{run.stderr}')
    return json.loads(run.stdout.split(marker, 1)[1])


def main():
    args = sys.argv[1:]
    write = '--write' in args
    args = [a for a in args if a != '--write']
    if not args:
        sys.exit(__doc__ or 'Usage: update_references.py <test_rbd> [file.json ...] [--write]')
    test_rbd = os.path.abspath(args[0])
    files = args[1:]
    if not files:
        here = os.path.dirname(os.path.abspath(__file__))
        files = sorted(os.path.join(here, f) for f in os.listdir(here) if f.endswith('.json'))

    for name in files:
        with open(name) as f:
            data = json.load(f)
        if 'ref_condition' not in data:
            continue
        ref = new_reference(test_rbd, data)
        diff = difference(data['ref_condition'], ref)
        changed = any(not isinstance(d, float) or d > 0 for d in diff.values())
        report = ', '.join(f'{k} {d:.1e}' if isinstance(d, float) else f'{k} {d}'
                           for k, d in diff.items())
        print(f'{os.path.basename(name)}: {"CHANGED" if changed else "unchanged"} ({report})')
        if changed and write:
            data['ref_condition'] = ref
            with open(name, 'w') as f:
                f.write(file_text(data))
    if not write:
        print('Nothing written; use --write to update the files.')


if __name__ == '__main__':
    main()
