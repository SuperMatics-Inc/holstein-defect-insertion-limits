# Manuscript build

Use Tectonic 0.17.0 with `SOURCE_DATE_EPOCH=1795861613`. The tracked manuscript, [`paper/main.pdf`](paper/main.pdf), is 9 pages and 168,498 bytes. Its SHA-256 is `3811a44b20618565bc2bd13407906a6541f66092d1a55138a5ca5d9bb58bf9ae`.

From the repository root, verify the tracked PDF and compare it with builds from the working copy and a clean archive of `HEAD`:

```sh
set -euo pipefail
export SOURCE_DATE_EPOCH=1795861613
mkdir -p _readable
tectonic -X compile paper/main.tex --keep-logs --outdir _readable

archive=$(mktemp -d _readable/archive.XXXXXX)
trap 'rm -rf -- "$archive"' EXIT
git -C . archive HEAD | tar -x -C "$archive"
mkdir "$archive/build"
tectonic -X compile "$archive/paper/main.tex" --keep-logs --outdir "$archive/build"
cmp paper/main.pdf _readable/main.pdf
cmp "$archive/paper/main.pdf" "$archive/build/main.pdf"
cmp paper/main.pdf "$archive/paper/main.pdf"
sha256sum -c MANIFEST.sha256
```

The pinned PDF was built with Tectonic 0.17.0 on Windows. `ADMITTED.sha256` records the distinct original PDF associated with the published paper DOI.
