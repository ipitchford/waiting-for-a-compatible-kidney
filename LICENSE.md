# Licences

## Text, figures, recorded outputs and documentation: CC0 1.0

To the extent possible under law, the author (Anonymous) has waived all copyright and related or neighbouring rights to the manuscript, the figures, the recorded outputs and the documentation in this package. Full legal text: <https://creativecommons.org/publicdomain/zero/1.0/legalcode>.

## Code: MIT

The source files in `code/` (Python and C++) are released under the MIT licence (`licences/MIT.txt`), copyright (c) 2026 Anonymous. Anyone may also treat them as covered by the CC0 waiver above.

## Adapted data: CC BY 4.0

The derived files `code/graphcheck/instances.csv`, `inventory.csv`, `runs-1.csv`, `runs-2.csv`, `means.csv` and `signs.csv` are adapted from Delorme, M., Garcia, S., Gondzio, J., Kalcsics, J., Manlove, D., Pettersson, W. and Trimble, J. (2021), *Improved instance generation for kidney exchange programmes* [Data collection], University of Glasgow, <https://doi.org/10.5525/gla.researchdata.1213>, licensed under CC BY 4.0 (`licences/CC-BY-4.0.txt`). Changes: fields were removed and projected, and arrival streams were simulated from the graphs; `code/graphcheck/README.md` documents the projection and the source checksums. The adapted graphs themselves are no longer redistributed; `code/graphcheck/extract.py` rebuilds them from the archive, and `code/graphcheck/graphs.sha256` records their digest. The original authors do not endorse this work. The data are synthetic and contain no personal information.

## Fonts embedded in the PDFs

- Latin Modern (text and mathematics in `manuscript.pdf`): GUST Font License, `licences/GUST-FONT-LICENSE.txt`.
- DejaVu Sans (labels in the figures): Bitstream Vera / DejaVu licence, `licences/DejaVu.txt`.
