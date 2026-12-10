"""Replay every check behind the paper. Run from any directory:

    python3 -B run_all.py            # standard library only, a few minutes
    python3 -B run_all.py --full     # also rebuild simulations and the graph replay (C++ with OpenMP, hours)
                                     # (the graph replay only if graphcheck/derived/graphs.gz exists; see graphcheck/README.md)
    python3 -B run_all.py --ext      # also the u<1 search spot checks, magnitude and frequency (NumPy, SciPy)
    python3 -B run_all.py --figures  # also redraw the two figures (NumPy, Matplotlib)
    python3 -B run_all.py --cross-checks  # independent forward check (C++) and proxy check (mpmath)

All work happens in a disposable copy. Recorded outputs are compared cell by cell:
text and integers must match exactly; floating-point cells must agree to a relative
tolerance of 1e-9, because the last digit can differ between platforms' maths libraries.
Success ends with the line PASS.
"""
import argparse, csv, gzip, hashlib, io, math, os, shutil, subprocess, sys, tempfile
from pathlib import Path

here = Path(__file__).resolve().parent
parser = argparse.ArgumentParser()
parser.add_argument('--full', action='store_true', help='regenerate Monte Carlo histories and the graph replay')
parser.add_argument('--ext', action='store_true', help='run the numerical extension checks (needs numpy, scipy)')
parser.add_argument('--figures', action='store_true', help='redraw figures into a temporary folder (needs matplotlib)')
parser.add_argument('--cross-checks', dest='checks', action='store_true', help='direct capped forward check (C++) and mode-centred proxy (mpmath)')
parser.add_argument('--cxx', default=os.environ.get('CXX', 'g++'), help='C++ compiler with OpenMP for --full')
parser.add_argument('--threads', default=os.environ.get('OMP_NUM_THREADS', '2'))
opt = parser.parse_args()
if not __debug__:
    raise RuntimeError('Do not disable assertions')
py = [sys.executable, '-B']


def run(work, cmd, output=None):
    print('Running', work.name, ' '.join(cmd[1:] if cmd[0] == sys.executable else cmd), flush=True)
    env = dict(os.environ, OMP_NUM_THREADS=str(opt.threads))
    if output is None:
        subprocess.run(cmd, check=True, cwd=work, env=env)
    else:
        with (work / output).open('wb') as f:
            subprocess.run(cmd, cwd=work, env=env, stdout=f, check=True)


def number(cell):
    try:
        return float(cell)
    except ValueError:
        return None


def compare(tmp, name, rel=1e-9):
    new, old = (tmp / name).read_text(), (here / name).read_text()
    if new == old:
        print('Identical:', name, flush=True)
        return
    a, b = list(csv.reader(io.StringIO(new))), list(csv.reader(io.StringIO(old)))
    assert len(a) == len(b), f'{name}: row count differs'
    worst = 0.0
    for i, (ra, rb) in enumerate(zip(a, b)):
        assert len(ra) == len(rb), f'{name}: row {i} length differs'
        for x, y in zip(ra, rb):
            if x == y:
                continue
            fx, fy = number(x), number(y)
            assert fx is not None and fy is not None and not (x.lstrip('-').isdigit() and y.lstrip('-').isdigit()), \
                f'{name}: row {i}: {x!r} != {y!r}'
            err = abs(fx - fy) / max(abs(fy), 1e-300)
            assert math.isclose(fx, fy, rel_tol=rel, abs_tol=1e-15), f'{name}: row {i}: {x} vs {y}'
            worst = max(worst, err)
    print(f'Within tolerance: {name} (largest relative difference {worst:.1e})', flush=True)


sums = here.parent / 'SHA256SUMS'
if sums.exists():
    for line in sums.read_text().splitlines():
        digest, f = line.split('  ', 1)
        if f.startswith('code/'):
            assert digest == hashlib.sha256((here.parent / f).read_bytes()).hexdigest(), f
    print('All code and data checksums match SHA256SUMS.')

with tempfile.TemporaryDirectory() as d:
    root = Path(d) / 'code'
    shutil.copytree(here, root, ignore=shutil.ignore_patterns('__pycache__'))
    # Exact interval certificates
    run(root / 'finite', py + ['test_certify.py'])
    run(root / 'finite', py + ['certify.py'], 'bounds.csv'); compare(root, 'finite/bounds.csv')
    run(root / 'bridges', py + ['threshold.py'], 'thresholds.csv'); compare(root, 'bridges/thresholds.csv')
    run(root / 'deadline-ag', py + ['certify.py'], 'results.csv'); compare(root, 'deadline-ag/results.csv')
    run(root / 'deadline-ag', py + ['excess.py'], 'excess.csv'); compare(root, 'deadline-ag/excess.csv')
    run(root / 'bridgecalc', py + ['bridge.py', '--grid'], 'examples.csv'); compare(root, 'bridgecalc/examples.csv')
    run(root / 'bridgecalc', py + ['-m', 'unittest', '-v'])
    run(root / 'cohort', py + ['test_audit.py'])
    # Simulations and graph replay
    run(root / 'simcheck', py + ['tiny_check.py'])
    run(root / 'tiescheck', py + ['check_ranks.py'])
    for folder, src in [('simcheck', 'arrival'), ('tiescheck', 'policies')]:
        w = root / folder
        if opt.full:
            run(w, [opt.cxx, '-std=c++17', '-fopenmp', '-O3', src + '.cpp', '-o', 'sim'])
            run(w, ['./sim'], 'raw.csv'); compare(root, folder + '/raw.csv')
        run(w, py + ['summarise.py']); compare(root, folder + '/summary.csv')
    compare(root, 'tiescheck/differences.csv')
    g = root / 'graphcheck'
    if opt.full:
        # The projected graphs are not redistributed; build derived/graphs.gz with extract.py (graphcheck/README.md).
        gz = g / 'derived' / 'graphs.gz'
        if not gz.exists():
            print('SKIPPED graph-replay rebuild: graphcheck/derived/graphs.gz is absent (see graphcheck/README.md);'
                  ' summaries below use the shipped runs-1.csv and runs-2.csv.', flush=True)
        else:
            want = [l.split()[0] for l in (g / 'graphs.sha256').read_text().splitlines() if l and not l.startswith('#')][0]
            assert hashlib.sha256(gzip.decompress(gz.read_bytes())).hexdigest() == want, 'derived/graphs.gz does not match graphs.sha256'
            run(g, [opt.cxx, '-std=c++17', '-fopenmp', '-O3', 'stream.cpp', '-lz', '-o', 'streams'])
            run(g, ['./streams', 'derived/graphs.gz'], 'rebuilt.csv')
            sys.path.insert(0, str(g)); import runs_io
            assert (g / 'rebuilt.csv').read_bytes() == runs_io.joined_bytes(g), 'graph replay differs from runs-1.csv + runs-2.csv'
            print('Identical: graphcheck/runs-1.csv + runs-2.csv (byte for byte)', flush=True)
    run(g, py + ['summarise.py'])
    run(g, py + ['file_check.py'])
    for f in ('means', 'signs', 'inventory'):
        compare(root, 'graphcheck/' + f + '.csv')
    run(root, py + ['check_claims.py'])
    if opt.checks:
        run(root, py + ['check_proxy.py'])
        run(root, [opt.cxx, '-O3', '-std=c++17', 'check_forward.cpp', '-o', 'direct'])
        run(root, ['./direct'])
        run(root, py + ['finite/certify.py', '--case', '3/5', '1/5', '3/10', '1'])
    if opt.ext:
        run(root / 'ext', py + ['magnitude.py'])
        run(root / 'ext', py + ['check_ext.py'])
    if opt.figures:
        run(root / 'deadline-ag', py + ['plot.py'])
        run(root, py + ['figure.py'])
        print('Figures written to a temporary folder and discarded; compare visually if required.')
print('PASS')
