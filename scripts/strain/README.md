# Torsion strain calculation

See the [root README](../../README.md#torsion-strain-calculation) for installation,
commands, required attribution and references. The scripts provide a pinned
CCD-to-MOL2 calculation path for explicit inputs. Archived execution records and
conformer-level inputs were recovered for all 450 benchmark models. The original
scoring engine and torsion library match the pinned hashes; recalculation with
this implementation exactly reproduced all 450 strain sums and all 1,135
conformer scores, including repeated conformers across methods.

- `upstream.json`: original commit and SHA-256 hashes of five original files.
- `upstream.py`: download, verify, and load the unmodified `strainfilter` engine.
- `chemistry.py`: CCD atom names, charges and bonds; exact PDB coordinates to MOL2.
- `calculate_strain.py`: per-conformer scoring and the unnormalized occupancy sum.
- `requirements.txt`: extra chemistry dependencies used by the conversion.

Input CCD files must be retained with the experiment; their checksums are recorded.
The calculation does not fetch or silently update them. It preserves the original
PDB and rejects an existing output directory. A failed run may leave intermediate
MOL2 files for inspection; retry into a new directory.

The original engine and XML are not bundled or relicensed. The downloader preserves
all original headers, including the Torsion Library authorship text and references.
No independent software LICENSE or COPYING file was found at the pinned upstream
revision. The XML use/attribution notice is reproduced in the root README.
