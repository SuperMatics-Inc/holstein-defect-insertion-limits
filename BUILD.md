# Manuscript build

Use Tectonic 0.17.0 with `SOURCE_DATE_EPOCH=1795861613`. The manuscript builds to 9 pages and 166,071 bytes.

From the repository root, build the working copy and check it against a build of the files in `HEAD`:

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
cmp _readable/main.pdf "$archive/build/main.pdf"
printf '%s\n' '652358a402e145e403b86f94b13f78e0637505112c78dbaca143e0d6c10cb916  _readable/main.pdf' | sha256sum -c -
```

The hash records the Tectonic 0.17.0 build on Windows. The PDF is a local build output and is not tracked.
