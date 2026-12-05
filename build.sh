#!/usr/bin/env bash
set -euo pipefail

usage() {
    echo "Usage: $0 sltools [--all | --no-doc | --no-pdf | --devel DIR] [-o BASENAME]"
}

root=$(cd "$(dirname "$0")" && pwd -P)
version=$(head -n1 "$root/etc/version.txt")
output="sltools-v$version"
mode=--all
project=
while (($#)); do
    case "$1" in
        sltools) project=sltools ;;
        --all|--no-doc|--no-pdf) mode=$1 ;;
        -h|--help) usage; exit 0 ;;
        --devel|-o)
            if [[ -z ${2:-} ]]; then usage >&2; exit 2; fi
            if [[ $1 == -o ]]; then output=$2; else mode=--devel; dest=$2; fi
            shift ;;
        *) usage >&2; exit 2 ;;
    esac
    shift
done
[[ $project == sltools ]] || { usage >&2; exit 2; }

if [[ $mode == --devel ]]; then
    dest=$(cd "$dest" && pwd -P)
    if [[ $dest == "$root" || $dest == "$root/"* ]]; then
        echo "Choose a destination outside the source tree." >&2
        exit 1
    fi
    mkdir -p "$dest/sltools"
    for entry in "$root"/*; do
        [[ $entry == "$root/build.sh" ]] && continue
        while IFS= read -r -d '' path; do
            target="$dest/sltools/${path#"$root/"}"
            if [[ -d $path && ! -L $path ]]; then
                mkdir -p "$target"
            else
                ln -sfn "$path" "$target"
            fi
        done < <(find "$entry" -print0)
    done
    exit 0
fi

name=$(basename -- "$output")
[[ $name != . && $name != .. ]] || { usage >&2; exit 2; }
# Stage on the destination filesystem so publishing the archive is atomic.
stage=$(mktemp -d "$(cd "$(dirname "$output")" && pwd -P)/.sltools-build.XXXXXXXX")
trap 'rm -rf -- "$stage"' EXIT
mkdir "$stage/tree"
package="$stage/tree/$name"
mkdir "$package"
while read -r directory; do
    [[ -z $directory || $directory == \#* ]] && continue
    cp -a "$root/sltools/$directory" "$package/"
done < "$root/etc/BUILD_FILES/DIRECTORIES_TO_INCLUDE_IN_BUILD"
cp -a "$root/sltools/__init__.py" "$root/sltools/bin" "$package/"
cp "$root"/etc/{HISTORY,INSTALL,README,dependencies_c.txt,version.txt} "$package/"
sed "s/%VERSION%/$version/g" "$root/etc/install.sh" > "$package/install.sh"
chmod +x "$package/install.sh"
while read -r directory; do
    make -s -C "$package/$directory" clean
done < "$root/etc/BUILD_FILES/C_MODULES_TO_INCLUDE_IN_BUILD"
find "$package" -type d -name __pycache__ -prune -exec rm -rf {} +
find "$package" -type f -name '*.pyc' -delete

if [[ $mode != --no-doc ]]; then
    command -v doxypy.py >/dev/null || { echo "Missing doxypy.py" >&2; exit 1; }
    mkdir "$package/doc"
    sed -e 's/%PROJECT_NAME%/SLtools/g' -e "s/%PROJECT_NUMBER%/$version/g" \
        -e 's/^EXCLUDE_PATTERNS *\(=.*\)/EXCLUDE_PATTERNS \1 __init__.py/' \
        "$root/doc/doxygen.cfg" > "$package/doc/doxygen.cfg"
    (cd "$package" && doxygen doc/doxygen.cfg)
    if [[ $mode != --no-pdf ]]; then
        make -C "$package/doc/latex"
        mv "$package/doc/latex/refman.pdf" "$package/doc/latex/sltools-v$version.pdf"
    fi
fi
tar -czf "$stage/archive.tmp" -C "$stage/tree" -- "$name"
[[ ! -d "$output.tgz" ]] || { echo "Archive path is a directory" >&2; exit 1; }
mv -- "$stage/archive.tmp" "$output.tgz"
echo "Created $output.tgz"
