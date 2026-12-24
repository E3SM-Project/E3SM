#!/usr/bin/env python3
"""Read active/inactive transient fractions with the actual generated dynVar modules."""
import os
from pathlib import Path
import re
import shlex
import subprocess
import tempfile


def main():
    here = Path(__file__).resolve().parent
    root = here.parents[3]
    source = (root / 'components/elm/src/main/surfrdUtilsMod.F90').read_text()
    methods = []
    for name in ('check_sums_equal_1_2d', 'check_sums_equal_1_3d', 'get_topounit_counts',
                 'zero_inactive_topounits_2d', 'zero_inactive_topounits_3d'):
        methods.append(re.search(rf'^  subroutine {name}\b.*?^  end subroutine {name}\s*$',
                                 source, re.M | re.S | re.I).group())
    utilities = '''module surfrdUtilsMod
      use shr_kind_mod, only : r8=>shr_kind_r8
      use elm_varctl, only : iulog
      use abortutils, only : endrun
      use shr_log_mod, only : errMsg=>shr_log_errMsg
      implicit none
      interface zero_inactive_topounits
        module procedure zero_inactive_topounits_2d,zero_inactive_topounits_3d
      end interface
      contains
      ''' + '\n'.join(methods) + '\nend module\n'
    dependencies = (here / 'harvest_input_test.F90').read_text().split('! INSERT_HARVEST_MODULE')[0]
    dependencies = re.sub(r'^module surfrdUtilsMod\b.*?^end module\s*', utilities,
                          dependencies, count=1, flags=re.M | re.S)
    config = shlex.split(os.environ.get('NF_CONFIG', 'nf-config'))
    flags = lambda arg: shlex.split(subprocess.check_output(config + [arg], text=True))
    with tempfile.TemporaryDirectory(prefix='elm-dynamic-topounit-fractions-') as tmp:
        path = Path(tmp)
        (path / 'dependencies.F90').write_text(dependencies)
        generated = []
        for name in ('dynVarMod', 'dynVarTimeUninterpMod'):
            text = subprocess.check_output(['perl', str(root / 'cime/CIME/non_py/externals/genf90/genf90.pl'),
                                           str(root / f'components/elm/src/dyn_subgrid/{name}.F90.in')],
                                          text=True, cwd=path)
            (path / (name + '.F90')).write_text(text)
            generated.append(name + '.F90')
        subprocess.run(shlex.split(os.environ.get('FC', 'gfortran')) + [
            '-cpp', '-ffree-line-length-none', '-fcheck=all', '-O0', '-g',
            '-ffpe-trap=invalid,zero,overflow', '-I' + str(root / 'share/include')]
            + flags('--fflags') + ['dependencies.F90'] + generated
            + [str(here / 'netcdf_test_support.F90'), str(here / 'dynamic_topounit_fractions_test.F90'), '-o', 'test']
            + flags('--flibs'), cwd=path, check=True)
        subprocess.run([str(path / 'test'), 'valid'], cwd=path, check=True)
        for mode, message in [('nan', 'Nonfinite active topounit fractions'),
                              ('fill', 'Out-of-range active topounit fractions')]:
            result = subprocess.run([str(path / 'test'), mode], cwd=path, text=True, capture_output=True)
            if result.returncode == 0 or message not in result.stdout + result.stderr:
                raise RuntimeError(f'{mode} not rejected: {result.stdout}\n{result.stderr}')
            print(f'PASS: dynamic active {mode} rejected')


if __name__ == '__main__':
    main()
