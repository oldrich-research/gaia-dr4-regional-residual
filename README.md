# Do two kinds of giant stars agree on distances in the new Gaia data?

Not towards the outer edge of the Milky Way. There the two differ by about 3 per cent of the distance, and we cannot say which side is wrong.

**A regional residual in Gaia DR4 parallaxes of red giants with astrometric and spectroscopic orbits**
Oldřich Dvořák, 2026-12-28. Preprint, not peer-reviewed. DOI [10.5281/zenodo.25708502](https://doi.org/10.5281/zenodo.25708502)

The same in plain words, with the numbers and their limits: [English](https://research.oldrich.me/measurements/gaia-parallaxes/) · [Czech](https://research.oldrich.me/cs/mereni/paralaxy-gaia/)

## In plain words

The Gaia satellite finds how far a star is from a tiny yearly shift of its position on the sky. Its data of December 2026 come with a published correction, called tentative by its authors, for small errors of this shift. Does the correction work in every direction?

On average over the sky, well. We tested it with 26,688 giant stars that have a companion; their orbits give the distance in a second way. The average residual went from −51.7 to +2.9 millionths of an arcsecond. But in the direction away from the centre of the Galaxy these giants leave a remainder, and another kind of giant, the red clump stars, does not. The two disagree there by about 3 per cent of the distance.

Distances of stars are the base for much of what we know about the Galaxy. The correction, the orbits or the brightness of the clump stars may be at fault. We cannot tell which, so the paper recommends no further correction and names the tests that could decide.

## The numbers

All values are robust mean residuals in microarcseconds (µas). For the binaries the residual is Gaia’s parallax times the logarithm of its ratio to the parallax from the orbits, for small differences simply the first minus the second; for the clump stars it is Gaia’s parallax minus the inverse of the other distance. In the marked region (longitudes 150° to 210°, within 15° of the galactic plane) each group is compared with matched stars elsewhere.

| | |
|---|---|
| Whole sky, 26,688 giants, before · after the correction | −51.7 ± 0.3 · +2.9 ± 0.3 µas |
| Prediction for a second class (4 to 10 µas), found with 23,592 stars | 7.6 ± 0.8 µas |
| Giants with two orbits in the region, after · before the correction | +13.3 ± 1.8 · +2.1 ± 1.8 µas |
| Red clump stars in the region, after the correction | +0.6 ± 2.9 µas |
| The binaries most similar to them | +17.4 ± 3.0 µas |
| Gap between these two | 17 ± 4 µas, about 3 % of the distance |

± is one standard error unless said otherwise.

![Residual of the parallaxes of giants in binaries along the galactic plane. With the corrected parallax the points rise to about 15 microarcseconds between longitudes 210 and 150 degrees; with the listed parallax they stay near zero, while the published correction dips.](figure.png)

Giants in binaries: squares show the parallax as listed, dots the corrected one, the line the published correction. Grey: the region described above. Right: the same for red clump stars.

## What this does not show

- The source of the difference is not found, and the choice of the matched stars matters. The paper advises nobody to change the published correction. Wentao Li (Skydex, 25 December 2026) tested the correction before us, with the orbits of 8,101 red giants of the same data release. Ours are the contrast of this region with matched binaries, the prediction for a second class and the comparison with clump stars.
- The region was chosen on the map after the pattern had been seen. Only the prediction for the second class of stars was written down before.
- A gap of 13 ± 4 µas between the two kinds of stars is already there before the correction.
- The binaries are not independent of Gaia’s own parallax, so the +2.9 µas left over the whole sky is not a measured error of the correction. A third way, the oscillations of 314 giants, stays inconclusive.

## Recompute the numbers

```sh
tar xzf supplement.tar.gz && tar xzf latex-source.tar.gz
pip install -r supplement/requirements.txt
cd supplement && ./run_all.sh "$(command -v python3)" "$(cd ../source && pwd)/main.tex"
```

One command rebuilds the main measurements, Table I and both figures from the reduced tables. The queries to the Gaia archive are included, but not repeated.

## Files

| path | content |
|---|---|
| `paper.pdf` | the paper, 6 pages, in English |
| `figure.png` | Fig. 1 of the paper |
| `supplement/` | Queries, reduced tables, both programs, expectations written before the tests; its README says what each file is |
| `source/` | LaTeX source |
| `CITATION.cff` | citation for programs |
| `LICENSE`, `LICENSE-GAIA.txt` | licences, see below |

The archived version is the Zenodo record; the files of the [release](https://github.com/oldrich-research/gaia-dr4-regional-residual/releases/tag/v1) are the same byte for byte.

Too large for this tree, so only in the release: `gaia/giants.npz` (11 MB). To recompute, take `supplement.tar.gz` from the [release](https://github.com/oldrich-research/gaia-dr4-regional-residual/releases/tag/v1) or from Zenodo.

## How to cite

```bibtex
@misc{dvorak2026gaiadr4regionalresidual,
  author    = {Dvořák, Oldřich},
  title     = {A regional residual in Gaia DR4 parallaxes of red giants with astrometric and spectroscopic orbits},
  year      = {2026},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.25708502},
  url       = {https://doi.org/10.5281/zenodo.25708502}
}
```

## Licence

Paper, programs and results: [CC BY 4.0](LICENSE). Inside the supplement another licence holds for `supplement/gaia/`: contains data of ESA's mission Gaia, processed by the DPAC, distributed under [CC BY-NC 3.0 IGO](https://creativecommons.org/licenses/by-nc/3.0/igo/); credit: ESA, Gaia DPAC. Not for commercial use without ESA's permission. See [LICENSE-GAIA.txt](LICENSE-GAIA.txt).

## Use of AI, contact

Large language models were used in the computations and in drafting the text; the author directed the work and takes full responsibility for its content (statement in the paper). Corrections and questions: research@oldrich.me
