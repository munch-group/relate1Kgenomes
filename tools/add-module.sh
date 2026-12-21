#!/usr/bin/env bash
# Add an analysis module (a repository made from munch-group-tool) as a git
# submodule in modules/, at a released version.
#
# usage: tools/add-module.sh NAME [VERSION] [--from PATH]
#        (or: pixi run add-module NAME ...)
#
#   NAME          the module's repository in the munch-group organization
#                 (relate, rfmix, ...), or a full git URL
#   VERSION       the release to use, vX.Y.Z (default: the newest release)
#   --from PATH   clone from a local checkout instead of GitHub (in a walls
#                 box, which cannot reach GitHub); .gitmodules still records
#                 the GitHub URL, so other clones fetch from there
#
# Then add a section for it to analyses.yml, run `pixi run install-envs`,
# and commit .gitmodules and modules/NAME.
set -euo pipefail

usage() { sed -n '2,/^set -e/p' "$0" | sed '$d; s/^# \{0,1\}//'; exit 0; }
die() { echo "error: $*" >&2; exit 1; }

name="" version="" from=""
while [ $# -gt 0 ]; do
  case $1 in
    -h|--help) usage ;;
    --from) from=${2:?--from needs a path}; shift ;;
    -*) die "unknown option $1" ;;
    *) if [ -z "$name" ]; then name=$1; elif [ -z "$version" ]; then version=$1; else die "too many arguments"; fi ;;
  esac
  shift
done
[ -n "$name" ] || die "give the module's name (see --help)"

cd "$(git rev-parse --show-toplevel)"
case $name in
  *://*|*@*:*) url=$name; name=$(basename "$name" .git) ;;
  *) url=https://github.com/munch-group/$name.git ;;
esac
path=modules/$name
[ ! -e "$path" ] || die "$path exists already (to change its version: cd $path && git checkout vX.Y.Z)"

if [ -n "$from" ]; then
  from=$(cd "$from" && pwd)
  git -c protocol.file.allow=always submodule add -q "$from" "$path"
  git config -f .gitmodules "submodule.$path.url" "$url"
  git submodule sync -q -- "$path"
  git -C "$path" remote set-url origin "$url"
  git -C "$path" fetch -q --tags "$from" 2>/dev/null || true
else
  git submodule add -q "$url" "$path"
fi

if [ -z "$version" ]; then
  version=$(git -C "$path" tag --list 'v[0-9]*' | grep -E '^v[0-9]+\.[0-9]+\.[0-9]+$' | sort -V | tail -1 || true)
fi
if [ -n "$version" ]; then
  git -C "$path" -c advice.detachedHead=false checkout -q "$version"
  echo "Added $name $version in $path."
else
  echo "Added $name in $path at $(git -C "$path" log -1 --format='%h %s'): it has no release yet."
fi
git add .gitmodules "$path"

cat <<MSG

Next:
  1. Add a section to analyses.yml, under modules:
       ${name//-/_}:
         path: $path
         analyses: [...]
     The module's settings: $path/docs/configuration.qmd; an example:
     $path/analyses.yml.
  2. pixi run install-envs      # the module's software
  3. pixi run test && pixi run gwf status
  4. git commit -m "Add $name ${version:-$(git -C "$path" rev-parse --short HEAD)}"
MSG
