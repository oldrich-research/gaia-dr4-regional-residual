# Do two kinds of giant stars agree on distances in the new Gaia data?

The agreement is not the same in every direction. After the published correction, the distances of giants with a companion fit their orbits less well in one part of the sky, towards the outer edge of the Milky Way, than those of similar giants elsewhere. For red clump stars we detect no such change. We do not know why.

**A regional residual in Gaia DR4 parallaxes of red giants with astrometric and spectroscopic orbits**
Oldřich Dvořák, 2026-12-29. Preprint, not peer-reviewed. DOI [10.5281/zenodo.25754716](https://doi.org/10.5281/zenodo.25754716)

The same in plain words, with the numbers and their limits: [English](https://research.oldrich.me/measurements/gaia-parallaxes/) · [Czech](https://research.oldrich.me/cs/mereni/paralaxy-gaia/)

## In plain words

The Gaia satellite finds how far a star is from a tiny yearly shift of its position on the sky. Its data of December 2026 come with a published correction, called tentative by its authors, for small errors of this shift. Does the correction work in every direction?

On average over the sky, well. We tested it with 26,688 giant stars whose companion should give only little light; the size of the orbit on the sky and the speed of the giant give the distance in a second way, also from Gaia’s data. The average residual, roughly the shift Gaia measured minus the shift expected from the orbits, went from −51.7 to +2.9 millionths of an arcsecond. But in one part of the sky, towards the outer edge of the Galaxy, the residual after the correction is higher than for similar giants elsewhere, by 13.3 ± 1.8 millionths. For another kind of giant, the red clump stars (a type of star, not a star cluster), whose distance comes from their brightness, we detect no such excess. The binaries most similar to them do show it, and the two results differ by 17 ± 4 millionths of an arcsecond. At the typical distance of the clump stars that is equivalent to about 3 per cent of the distance.

Distances of stars are the base for much of what we know about the Galaxy. The correction, the orbits, the choice of the stars or the distances of the clump stars may be at fault, or the shift that Gaia measures may err differently for the two kinds of stars; several causes may also act at once. We cannot tell which, so the paper recommends no further correction and names the tests that could help to decide.

## The numbers

The first line gives robust mean residuals (outliers count less) over the whole sky, in microarcseconds (µas). For the binaries the residual is Gaia’s parallax times the natural logarithm of its ratio to the parallax from the orbits, for small differences nearly the first minus the second; for the clump stars it is Gaia’s parallax minus the inverse of the other distance. All other lines compare groups. The second and the third set a wide strip of longitudes against the rest of the sky. Those two lines fit an additive shift to log ratios, not the mean residual used for the region. The next three give, for the marked region (longitudes 150° to 210°, within 15° of the galactic plane), the mean residual of a group minus that of its twins: its own matched stars outside the strip. Zero there does not mean that the stars have no residual: for the clump stars it is −14.4 in the region and −15.0 for the twins.

| | |
|---|---|
| Mean residual over the whole sky, 26,688 giants in binaries, before · after the correction | −51.7 ± 0.3 · +2.9 ± 0.3 µas |
| First prediction, other stars, corrected parallaxes: the fitted shift at longitudes 120° to 240° minus that in the rest of the sky must be 3.5 to 10.5 µas and exceed 2.5 times the error of the difference. Result for 1,079 giants | 5.8 ± 7.9 µas, missed |
| Second prediction, second class, corrected parallaxes: the same difference must be 4 to 10 µas and exceed three times its error. Result for 23,592 giants | 7.6 ± 0.8 µas |
| Region minus twins, 1,157 giants in binaries, before · after the correction | +2.1 ± 1.8 · +13.3 ± 1.8 µas |
| Region minus twins, 1,379 red clump stars, after the correction | +0.6 ± 2.9 µas |
| Region minus twins, the 664 binaries most similar to the clump stars, after the correction | +17.4 ± 3.0 µas |
| Gap between the last two | 17 ± 4 µas, about 3 % of the distance at the median distance of the clump stars |

± is a fit error in the first three lines and an error from resampled patches of sky in the next three; in the last it combines the errors of the two lines above it as if they were independent.

![Giants in binaries along the galactic plane, each group minus its twins elsewhere. With the corrected parallax the points rise to about 15 microarcseconds between longitudes 210 and 150 degrees; with the listed parallax they stay near zero, while the published correction dips.](figure.png)

Giants in binaries, a wider selection than in the table, each group minus its own twins elsewhere: squares show the contrast in residuals with the parallaxes as listed, dots the contrast with corrected parallaxes. The line shows the same difference in the published correction, which is subtracted from each listed parallax. Grey: the longitudes of the region described above. Right: the same for red clump stars.

## What this does not show

- The source of the difference is not found, and the choice of the matched stars matters. The paper advises nobody to change the published correction. Wentao Li (Skydex, 25 December 2026) tested the correction before us, with the orbits of 8,101 red giants of the same data release. Maps by Deng et al. (arXiv:2612.30241) already show positive residuals around the galactic anticentre relative to Cepheid distances, and a mixed picture for red clump stars. We compared this region with matched binaries elsewhere, tested a prediction for a second class and set the result beside that of the clump stars.
- We used only orbits that are measured well enough and not seen almost face-on. These limits matter a little: without three of them the excess in the region is 11.5 ± 1.5 µas instead of 13.3 ± 1.8. The first version of the paper did not name these three; the second version does. We set these limits after we had seen the pattern.
- We found the pattern in one class of giants at the end of a search with some 200 looks. The first prediction for a wide strip of the sky, for 1,079 other stars, missed the rule we had written down: the excess came out at 5.8 ± 7.9 µas, too imprecise to decide. We already knew the mean residuals of a second class, which shares no star with the first. We wrote down the second prediction before comparing its residuals by longitude. That prediction came true. The smaller region was chosen on the map later; its numbers describe the pattern and do not confirm it.
- We turned to matched red clump stars after trying unmatched fits. The first, simpler fit had given an excess of 8.5 ± 1.2 µas for the wide strip and met the rule we had written down. We did not trust it, because it vanished for the stars with the least dust. We had also first meant to recommend a further correction; the red clump stars made us drop it. A table in the supplement lists our decisions, when we took them and what we had seen by then.
- The two contrasts already differ by 13 ± 4 µas before the correction: +5.7 for the binaries most similar to the clump stars, −7.7 for the clump stars, each group against its own twins.
- The binaries are not independent of Gaia’s own parallax, and a little light of the companions can shift their mean, so the +2.9 µas left over the whole sky is not a measured error of the correction. A third way, the oscillations of 314 giants, stays inconclusive: the rule we had written down for it can be read in two ways, and with one more field of stars it decides in neither.

## Recompute the numbers

Start in an empty folder with `supplement.tar.gz` and `latex-source.tar.gz` from the [release](https://github.com/oldrich-research/gaia-dr4-regional-residual/releases/tag/v2) or from Zenodo; this tree lacks `supplement/gaia/giants.npz`.

```sh
tar xzf supplement.tar.gz && tar xzf latex-source.tar.gz
pip install -r supplement/requirements.txt
cd supplement && ./run_all.sh "$(command -v python3)" "$(cd ../source && pwd)/main.tex"
```

One command rebuilds the main measurements, Table I and both figures from the reduced tables. The queries to the Gaia archive are included, but not repeated.

## Files

| path | content |
|---|---|
| `paper.pdf` | the paper, 7 pages, in English |
| `figure.png` | Fig. 1 of the paper |
| `supplement/` | Queries, reduced tables, both programs, expectations written before the tests, table of decisions; its README says what each file is |
| `source/` | LaTeX source |
| `CITATION.cff` | machine-readable citation of the paper and its data |
| `LICENSE`, `LICENSE-GAIA.txt` | licences, see below |

The archived version is the Zenodo record; the files of the [release](https://github.com/oldrich-research/gaia-dr4-regional-residual/releases/tag/v2) are the same byte for byte.

Too large for this tree, so only in the release: `gaia/giants.npz` (11 MB). To recompute, take `supplement.tar.gz` from the [release](https://github.com/oldrich-research/gaia-dr4-regional-residual/releases/tag/v2) or from Zenodo.

## How to cite

```bibtex
@misc{dvorak2026gaiadr4regionalresidual,
  author    = {Dvořák, Oldřich},
  title     = {A regional residual in Gaia DR4 parallaxes of red giants with astrometric and spectroscopic orbits},
  year      = {2026},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.25754716},
  url       = {https://doi.org/10.5281/zenodo.25754716}
}
```

## Licence

Paper, programs and results: [CC BY 4.0](LICENSE). Inside the supplement another licence holds for `supplement/gaia/`: contains data of ESA's mission Gaia, processed by the DPAC, distributed under [CC BY-NC 3.0 IGO](https://creativecommons.org/licenses/by-nc/3.0/igo/); credit: ESA, Gaia DPAC. Not for commercial use without ESA's permission. See [LICENSE-GAIA.txt](LICENSE-GAIA.txt). Data of other owners stay under their own terms (README of the supplement).

## Use of AI, contact

Large language models were used in finding, computing and checking the results and in drafting the text; the author directed the work and takes full responsibility for it (statement in the paper). Corrections and questions: research@oldrich.me
