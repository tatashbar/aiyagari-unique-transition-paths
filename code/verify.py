"""Run the checks behind the computer-assisted statements of the paper.

    python3 code/verify.py                       all groups
    python3 code/verify.py dated_stages          one or more groups by name

Groups: dated_stages, small_changes, five_state, scaled, tax_and_curvature, risk_aversion_two, risk_aversion_three.
Needs Python 3.11 or later with assertions enabled and GNU g++ with C++20 and static libraries.
The groups small_changes and tax_and_curvature read files of Paper 2: run
    python3 code/fetch_paper2_inputs.py
once before them.
Every output is written to outputs/<group>/, with the command in its first line.
The group risk_aversion_two writes its single logs to code/risk_aversion_two/results/
and only its screen output to outputs/.
The run stops at any failed check.
"""
from pathlib import Path
import os
import subprocess as sp
import sys
import tempfile
import time

if not __debug__:
    raise SystemExit('Enable assertions')
top = Path(__file__).resolve().parents[1]
code = top/'code'
os.environ['PYTHONDONTWRITEBYTECODE'] = '1'
os.environ.pop('PYTHONOPTIMIZE', None)


def save(group, name, command, args):
    start = time.monotonic()
    done = sp.run(args, cwd=top, stdout=sp.PIPE, stderr=sp.STDOUT)
    text = done.stdout.replace(b'\r\n', b'\n')
    folder = top/'outputs'/group
    folder.mkdir(parents=True, exist_ok=True)
    (folder/(name+'.txt')).write_bytes(b'$ '+command.encode()+b'\n'+text)
    if done.returncode:
        print(text.decode(errors='replace')[-2000:])
        raise SystemExit(f'FAIL {group}/{name}')
    print(f'PASS {group}/{name} {time.monotonic()-start:.1f} s', flush=True)


def python(group, name, *args):
    script = f'code/{group}/{name}.py'
    save(group, name.replace('/', '_')+''.join('_'+Path(a).stem for a in args[:1]),
         ' '.join(['python3', '-B', script, *args]),
         [sys.executable, '-B', script, *args])


def dated_stages():
    group, d = 'dated_stages', 'code/dated_stages'
    python(group, 'capital_bounds/run')
    python(group, 'capital_bounds_check')
    python(group, 'moving_paths/envelope')
    python(group, 'moving_paths/stages')
    python(group, 'stages_check')
    python(group, 'household_check')
    for n in ('61', '62'):
        python(group, 'household_check', f'{d}/moving_paths/high{n}.txt', n)
    python(group, 'old_tax/verify_tax')
    python(group, 'old_law')
    python(group, 'old_tax_check')
    with tempfile.TemporaryDirectory() as folder:
        def build(source, *options):
            program = str(Path(folder)/Path(source).stem)
            sp.run(['g++', '-O3', '-std=c++17', '-static', *options, f'{d}/{source}', '-o', program],
                   cwd=top, check=True)
            return program
        one = build('moving_paths/energy.cpp', '-ffp-contract=off')
        two = build('energy_check.cpp')
        m = f'{d}/moving_paths/'

        def compiled(program, name, label, *args):
            save(group, name, ' '.join([label, *args]), [program, *args])
        compiled(one, 'energy', 'energy', m+'box.txt', m+'fee.txt')
        compiled(two, 'energy_check', 'energy_check', m+'box.txt', m+'fee.txt')
        for n in ('1', '8', '17', '61', '62'):
            table = m+('high' if n in ('61', '62') else 'low')+n+'.txt'
            for j in '01':
                compiled(one, f'energy_{n}_{j}', 'energy', table, m+f'fee{n}.txt', n, j)
            compiled(two, f'energy_check_{n}', 'energy_check', table, m+f'fee{n}.txt', n)


def small_changes():
    for name in ('log', 'log_check', 'curvature', 'curvature_check', 'local_check'):
        python('small_changes', name)


def five_state():
    for name in ('stationary', 'stationary_check', 'paths', 'paths_check', 'search'):
        python('five_state', name)


def runner(group):
    save(group, 'run', f'python3 -B code/{group}/run.py',
         [sys.executable, '-B', f'code/{group}/run.py'])


groups = {'dated_stages': dated_stages, 'small_changes': small_changes, 'five_state': five_state,
          'scaled': lambda: runner('scaled'), 'tax_and_curvature': lambda: runner('tax_and_curvature'),
          'risk_aversion_two': lambda: runner('risk_aversion_two'),
          'risk_aversion_three': lambda: runner('risk_aversion_three')}
chosen = sys.argv[1:] or list(groups)
if any(name not in groups for name in chosen):
    raise SystemExit(__doc__)
if {'small_changes', 'tax_and_curvature'} & set(chosen):
    sys.path.insert(0, str(code))
    from fetch_paper2_inputs import missing
    if missing():
        raise SystemExit(f'STOP: {len(missing())} input files of Paper 2 are missing in code/paper2_inputs. '
                         'Run python3 code/fetch_paper2_inputs.py first.')
clock = time.monotonic()
for name in chosen:
    groups[name]()
print(f'PASS {", ".join(chosen)}: {time.monotonic()-clock:.0f} s')
