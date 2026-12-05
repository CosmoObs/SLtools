#!/usr/bin/env bash
set -euo pipefail
version=%VERSION%
cd "$(dirname "$0")"
case "$(uname -s)" in
    Linux) target=module_lnx ;;
    Darwin) target=module_mac ;;
    *) echo "Unsupported operating system" >&2; exit 1 ;;
esac
for module in get_nfw_concentration compute_nfw_lens_parameters; do
    make -C "lens/$module" clean
    make -C "lens/$module" "$target"
done
read -r -p "Install SLtools under [${HOME}/lib]? " prefix || true
prefix=${prefix:-"$HOME/lib"}
mkdir -p "$prefix"
prefix=$(cd "$prefix" && pwd -P)
if [[ $prefix == "$(pwd -P)" || $prefix == "$(pwd -P)/"* ]]; then
    echo "Choose an installation directory outside the extracted package." >&2
    exit 1
fi
destination="$prefix/sltools-$version"
mkdir -p "$destination/sltools"
cp -R . "$destination/sltools/"
rm -f "$destination/sltools/install.sh"
printf 'export PYTHONPATH=%q:$PYTHONPATH\n' "$destination"
printf 'export PATH=%q:$PATH\n' "$destination/sltools/bin"
