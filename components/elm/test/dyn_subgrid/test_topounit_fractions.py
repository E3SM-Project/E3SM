#!/usr/bin/env python3
"""Compile the production surface utilities and test active/inactive slot handling."""
import os
from pathlib import Path
import shlex
import subprocess
import tempfile


def main():
    here = Path(__file__).resolve().parent
    root = here.parents[3]
    adapters, program = (here / 'topounit_fractions_test.F90').read_text().split('! INSERT_PRODUCTION_UTILITIES')
    with tempfile.TemporaryDirectory(prefix='elm-topounit-fractions-') as tmp:
        path = Path(tmp)
        (path / 'adapters.F90').write_text(adapters)
        (path / 'test.F90').write_text(program)
        subprocess.run(shlex.split(os.environ.get('FC', 'gfortran')) + [
            '-cpp', '-ffree-line-length-none', '-fcheck=all', '-O0', '-g',
            '-ffpe-trap=invalid,zero,overflow', '-I' + str(root / 'share/include'),
            'adapters.F90', str(root / 'components/elm/src/main/surfrdUtilsMod.F90'),
            'test.F90', '-o', 'test'], cwd=path, check=True)
        subprocess.run([str(path / 'test'), 'valid'], cwd=path, check=True)
        expected = {
            'nan': 'Nonfinite active topounit fractions',
            'inf': 'Nonfinite active topounit fractions',
            'negative': 'Out-of-range active topounit fractions',
            'fill': 'Out-of-range active topounit fractions',
            'sum': 'Active topounit fractions do not sum to one',
            'count-negative': 'Invalid topoPerGrid count',
            'count-large': 'Invalid topoPerGrid count',
            'count-size': 'topoPerGrid size mismatch',
        }
        for mode, message in expected.items():
            result = subprocess.run([str(path / 'test'), mode], cwd=path, capture_output=True, text=True)
            if result.returncode == 0 or message not in result.stdout + result.stderr:
                raise RuntimeError(f'{mode} did not produce {message}:\n{result.stdout}\n{result.stderr}')
            print(f'PASS: {mode} rejected')


if __name__ == '__main__':
    main()
