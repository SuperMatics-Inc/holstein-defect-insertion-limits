# Readable revision

- Replaced the purpose-and-context opening with a plain-language Overview, a complete Results at a glance table, figure callouts, and a short theorem proof sketch. The headline Theorem 1 remains in Section 3. The corresponding-author email is `davisrens@gmail.com`; the affiliation line and required confirmation comment are preserved.
- Moved Theorem 1's full proof and constant budget to Appendix A; moved the positive-envelope obstruction and atomic proof to Appendix B; moved the detailed buffer arithmetic, conditional polymer criterion, and shared-angle example to Appendix C. The main text retains concise summaries and the exact scope limits. The conclusion was tightened without adding claims.
- Preserved the AI-use disclosure verbatim. The origin manuscript contains no funding, acknowledgment, competing-interests, or separate data/code-availability statements.

## Review fixes

- Table 1 now follows definitions of its notation. Its caption says “top row” to satisfy the existing CI prose check without changing that check or any row hypothesis. The Overview now includes an Organisation paragraph mapping Sections 2 to 7 and Appendices A to C.
- The argument map follows the model definitions. Removed the mid-text float barrier that could force both figures onto a separate page. The quantitative plot sits below body text rather than interrupting it. Both figures stay before the appendix boundary.
- The argument map wraps the insertion text inside its box and labels all three site colors, including the overlap. The quantitative plot reserves separate space for the title, subtitle, and axes; plotted values and parameters are unchanged.
- Restored single hyphens in the Hubbard-Holstein and Kotecký-Preiss names. The README states the current build facts without revision commentary, uses a table delimiter that does not contain `---`, and spells out that polymer incompatibility means graph distance at most one.

### Round 2

- Removed undefined notation from the abstract and early Overview. The Overview now states only what this insertion estimate lacks for the proposed route to a full-state correlation bound. The README introduces plot and table notation in context.
- Both results tables now state the exact normalized restricted-insertion bound, including the operator-norm prefactor. All headline hypotheses and scope are retained. The argument map makes clear that the bound uses all of Theorem 1's hypotheses, not just the displayed support conditions.
- The bibliography spells out both page ranges without changing their endpoints. The published DOI remains unchanged in `CITATION.cff`; pagination belongs to the tracked repository PDF, not to that DOI's citation.

### Round 3

- Defined the insertion-norm prefactor before the README plot. Both results tables distinguish the joint defect probability (no insertions and empty weight support) from the defect-restricted centered-envelope expectation (no insertions and general weight support).
- Specified that the atomic obstruction concerns the conditional expectation of the positive uncentered supremum weight given the static defect event. The model now defines imaginary time and the site and spin operators before the electronic generator, and gives the time domain of the history supremum.
- Kept the statements, exact formula, figure inputs, and published-DOI citation unchanged. No erratum is needed.

### Round 4

- Restored the side-at-least-25 condition for the 625 distinct sites in the radius-12 max-norm singleton buffer. On a periodic lattice of side two, the same buffer covers only four distinct sites, within the theorem's seven-site cap. Appendix C and the formal statements are unchanged. The optional table-heading polish was outside the single required fix.

### Round 5

- Both polymer rows now specify connected site-set polymers on a finite periodic nearest-neighbor square lattice with at most four neighbors per site. That neighbor bound is used in Appendix C's rooted-set and incompatible-root counts. The per-site activity bound remains an unproved hypothesis; the criterion is conditional, not a Holstein convergence result.
- Compared all five rows in both summaries with their sources. The atomic row now explicitly names the untruncated zero-hopping Holstein atom. The temperature row identifies the two dimensionless restrictions that give the interval, rather than invoking unrelated insertion hypotheses. The insertion and open-ceiling rows already retain their conditions and scope. Renamed the manuscript table column to “Conditions and scope.”
- Kept the formal statements, proofs, figures, and published DOI values unchanged. The graph-scope fix corrects the summaries only, so no statement erratum is needed.

## Statement corrections

None.

## Figures

- `paper/figures/argument_map.pdf` and `paper/figures/argument_map.png`: conceptual map of the supports, normalized restricted insertion, and proved control. Source: definitions in `paper/main.tex`, Section 2, and Theorem 1; no numerical data.
- `paper/figures/quantitative_bound.pdf` and `paper/figures/quantitative_bound.png`: exact factor `exp(-lambda |B|/48)` from `paper/main.tex`, Theorem 1, plotted for `lambda = 64, 128, 256` and `|B| = 1,...,20`. Caption parameters are `a^2 = 1/252`, `g = U/4`, `t = 0`, a `5 x 5` periodic lattice, `B' = empty`, and `K_O = 1`. These are formula-derived bounds, not measurements or replay data.
- Both figures are generated by `paper/figures/make_figures.py`.

## Verbatim check

Command (from the repository root, in Git Bash):

```sh
D:/dev/.cache/venvs/paperpipe/Scripts/python.exe - <<'PY'
from collections import Counter
from pathlib import Path
import re, subprocess
repo = Path.cwd()
path = 'paper/main.tex'
origin = subprocess.check_output(['git', '-C', str(repo), 'show', f'origin/main:{path}'])
current = (repo / path).read_bytes()
pattern = re.compile(rb'\\begin\{(theorem|lemma|proposition|corollary|conjecture|remark|proof)\}(\[[^\]]*\])?(.*?)\\end\{\1\}', re.S)
refs = re.compile(rb'\\(?:label|ref|eqref|autoref)\{[^{}]*\}')
def extract(src):
    return Counter((kind, b' '.join((title or b'').split()), b' '.join(refs.sub(b'', body).split()))
                   for kind, title, body in pattern.findall(src))
old, new = map(extract, (origin, current))
print('Environments (origin/main -> current):', sum(old.values()), '->', sum(new.values()))
print('Kinds:', ', '.join(sorted(kind.decode() for kind, _, _ in new)))
assert old and old == new, (old-new, new-old)
print('Normalized theorem-like diff: EMPTY')
for path, prefix in (('paper/main.tex', rb'\\paragraph\{Disclosure\.\}'), ('README.md', rb'AI agents generated')):
    prefix = re.compile(rb'^' + prefix + rb'.*$', re.M)
    base = subprocess.check_output(['git', '-C', str(repo), 'show', f'origin/main:{path}'])
    old_line, new_line = prefix.findall(base), prefix.findall((repo/path).read_bytes())
    assert old_line and old_line == new_line, path
    print(f'{path} disclosure: byte-identical')
for label in (rb'\label{thm:uniform}', rb'\label{prop:envelope}'):
    current = current.replace(label, b'')
assert Counter(pattern.findall(origin)) == Counter(pattern.findall(current))
print('Titles and bodies: byte-identical after removing only two added labels')
PY
```

Output:

```text
Environments (origin/main -> current): 3 -> 3
Kinds: proposition, remark, theorem
Normalized theorem-like diff: EMPTY
paper/main.tex disclosure: byte-identical
README.md disclosure: byte-identical
Titles and bodies: byte-identical after removing only two added labels
```

The check includes optional titles and compares the theorem, proposition, and remark. No other theorem-like or proof environments were present.

## Build

- Pinned `SOURCE_DATE_EPOCH=1795861613` in the local build instructions and CI, using the `origin/main` commit timestamp.
- Baseline: 6 pages, built from `origin/main` source with Tectonic in a temporary directory.
- Build: Tectonic 0.17.0 with the pinned timestamp and `-X compile paper/main.tex --keep-logs --outdir _readable`. See [BUILD.md](BUILD.md) for the clean-archive check.
- PDF: tracked at `paper/main.pdf`, 9 pages, 168,498 bytes; SHA-256 `3811a44b20618565bc2bd13407906a6541f66092d1a55138a5ca5d9bb58bf9ae`. The CI page check remains at 9. `CITATION.cff` points to `BUILD.md` for the repository PDF and does not attribute its pagination to the published DOI. `ADMITTED.sha256` still pins the distinct published PDF.
- All nine pages were rendered at 2x. The revised table is on page 2; the other eight page renders are pixel-identical to round four. The build log contains no undefined references or citations, overfull boxes, underfull boxes, or badness 10000.
