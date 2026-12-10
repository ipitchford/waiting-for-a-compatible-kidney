# Replay receipt (release 0.1.0-candidate)

Fresh copy of the frozen candidate, run from `code/` on 2026-12-10T19:24:17Z (ended 2026-12-10T19:26:47Z):

    python -B run_all.py --ext --cross-checks --threads 1

- Interpreter: CPython 3.12.11 (via uv), numpy 2.5.5 scipy 1.18.1 mpmath 1.4.1; Apple clang for `check_forward.cpp`; OMP/BLAS threads 1; macOS (arm64).
- Result: exit 0, ends `PASS`. All code and data checksums matched SHA256SUMS; 11 recorded outputs reproduced identically (finite/bounds.csv, bridges/thresholds.csv, deadline-ag/results.csv, deadline-ag/excess.csv, bridgecalc/examples.csv, simcheck/summary.csv, tiescheck/summary.csv, tiescheck/differences.csv, graphcheck/means.csv, graphcheck/signs.csv, graphcheck/inventory.csv); every PASS line printed, including the extension spot checks and the cross-checks. Wall time about 2.5 minutes. The package files were unchanged by the run.
- `run_all.py` refuses to run with assertions disabled (`python -O`), so an optimised run cannot pass silently.
- Not rerun at release: `--full` (simulation and graph-replay rebuild; hours; the graph replay also needs the public Glasgow archive), `--figures`, and the full u < 1 search grids (about an hour; spot checks run by `--ext`).
- After the replay only the DOI line in manuscript.tex, the rebuilt manuscript.pdf, the DOI paragraph in README.md, SHA256SUMS and these release records changed; no code or recorded output changed.
- GitHub CI (Linux, CPython 3.12) runs `sha256sum -c SHA256SUMS` and the default `python -B run_all.py` on every push.
