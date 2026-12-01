# Limits of defect-insertion bounds for slow-phonon pair order in the Holstein model

## Plain-language overview

The paper studies whether rare regions with unusual oscillator fields can help establish pair order when phonons are slow. It proves that, under explicit low-temperature, hopping, and support conditions, a centered local phonon-history weight makes a normalized defect insertion exponentially small. That bound counts defect sites; it does not control correlations between separated regions or a connected polymer activity. A zero-hopping calculation rules out one prefactor-free quadratic shortcut for an uncentered weight, but leaves other costs open. The conjectured linear-in-phonon-frequency pairing ceiling remains open, and this paper establishes no pairing-temperature bound.

![The exact centered-insertion upper-bound factor versus the number of defect sites; these are bounds, not measurements.](paper/figures/quantitative_bound.png)

The figure plots the exact factor $e^{-\lambda|B|/48}$ from `paper/main.tex`, Theorem 1, for $\lambda\in\{64,128,256\}$, $a^2=1/252$, $g=U/4$, $t=0$, a $5\times5$ periodic lattice, $K_O=1$, and $B'=\varnothing$. It is a formula-derived bound, not measured or replay data.

| Result | Conditions and scope | Status and location |
| :-- | :-- | :-- |
| Centered insertion bound | Two-spin Holstein model on finite periodic square lattices of side at least two, no self-loops, weighted degree at most four, nearest-neighbor hopping $-t$, and no oscillator-Hilbert-space truncation; $U,\Omega>0$, $0<g\le U/4$, $0\le t\le g/64$, $\lambda=\beta U\ge64$, $a=\beta\Omega>0$, $a^2\le1/252$; any real $\mu$, finite volume, finite deterministic $B,B'\subset\Lambda$, $B\ne\varnothing$, $\lvert B\cup B'\rvert\le7\lvert B\rvert$, no nesting assumption; uniform over fixed ordered thermal times and bounded insertions $O_j$, with $K_O=\prod_j\lVert O_j\rVert_{\mathrm{op}}$ (one if none). | proved; Theorem 1 |
| Positive-envelope obstruction | $t=0$, fixed $[?25l\lambda,[?25h\eta,C>0$, any $g>0$ and finite real $[?25l\mu[?25h$; the prefactor-free quadratic estimate fails for all sufficiently small $a>0$. | proved; Appendix B, Proposition 1 |
| Polymer criterion | Connected site-set polymers with $\lvert z(\gamma)\rvert\le z^{\lvert\gamma\rvert}$ and incompatibility at graph distance at most one; for $A(\gamma)=\lvert\gamma\rvert$, $21ze\le1$ suffices, but the activity bound is not proved. | conditional; Appendix C |
| Admissible temperature interval | Under the theorem's hypotheses, $6\sqrt7\,\Omega\le k_BT\le U/64$; the interval is nonempty exactly when $\Omega\le U/(384\sqrt7)$ and is not a pairing-temperature bound. | proved; Section 6 |
| Linear-in-frequency pairing ceiling | The insertion estimate gives no $T_{\mathrm{pair}}$ bound. | open; Section 6 |

**Manuscript build:** `_readable/main.pdf`, 9 pages, 166,071 bytes. SHA-256: `652358a402e145e403b86f94b13f78e0637505112c78dbaca143e0d6c10cb916`.

Research record: [Limits of defect-insertion bounds for slow-phonon pair order in the Holstein model](https://supermatics.io/research/holstein-defect-insertion-limits).

Davis Rens  
SuperMatics Inc.  
[ORCID 0000-0001-5839-5197](https://orcid.org/0000-0001-5839-5197)

Paper DOI: [10.5281/zenodo.24385569](https://doi.org/10.5281/zenodo.24385569). Supplement DOI: [10.5281/zenodo.24385573](https://doi.org/10.5281/zenodo.24385573).  
Source repository: https://github.com/SuperMatics-Inc/holstein-defect-insertion-limits

## Scope and evidence

The preprint proves an exponential estimate for centered defect-insertion observables in the spinful Holstein model under a stated low-temperature parameter regime. The estimate is uniform over finite periodic square lattices, chemical potential, insertion times, and deterministic insertion sets, with explicit restrictions on the coupling, hopping, temperature, and support sizes. The paper also identifies limits of converting this estimate into an uncentered envelope bound or a connected polymer expansion. These method-specific results do not prove or disprove a linear-in-phonon-frequency bound for pair order in the full Gibbs state. No material prediction, measurement, or claim about realized pair order is made.

The supplement replays finite rational calculations and guarded mutants. These checks do not formalize the analytic arguments. This preprint has not been peer reviewed.

## Contents and replay

- `paper/` contains the publication-metadata-filled manuscript source and its unchanged bibliography.
- `replay/` contains the dispatcher and the reviewed finite replay scripts for the three defect-insertion arguments, together with the source pins.
- `ADMITTED.sha256` records the raw-byte hashes of the complete admitted source whitelist, including the original PDF retained in release custody but not included in this repository.
- `MANIFEST.sha256` pins each file in this repository except itself.

With Python 3.12+, install the pinned replay dependencies and run both modes:

```sh
python -m pip install numpy==2.5.5 scipy==1.18.1 mpmath==1.4.1 python-flint==0.9.0
(cd replay && python -B replay.py)
(cd replay && python -B replay.py --all-mutants)
sha256sum -c MANIFEST.sha256
```

Build the manuscript with Tectonic 0.17.0 and the pinned timestamp:

```sh
mkdir -p _readable
SOURCE_DATE_EPOCH=1795861613 tectonic -X compile paper/main.tex --keep-logs --outdir _readable
```

See [BUILD.md](BUILD.md) for the clean-archive build and checksum check.

The GitHub Actions workflow checks the source manifest and replay pins, runs the base and mutant modes, verifies the manuscript prose and URLs, and builds the PDF with Tectonic.

## Licenses and provenance

The manuscript text in `paper/` is distributed under CC-BY-4.0 through the paper record. The replay code and repository documentation use Apache-2.0. The Zenodo supplement is software licensed under Apache-2.0.

AI agents generated the proofs, code, and manuscript drafts under D. Rens' direction. Separate AI agents performed independent reviews.
