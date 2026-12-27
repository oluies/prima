#!/usr/bin/env bash
# Fetch a HiGHS release into DIR, for the ports that call its C library: C++, Ada and Blood.
#
#   GH_TOKEN=... .github/scripts/fetch_highs.sh DIR
#
# The project's own static build for Linux x86_64, checked against the checksum written here.
# `lib/libhighs.a`, `lib/libhighs_extras.a` and `include/highs` end up in DIR.
set -euo pipefail

version=1.16.1
sha256=c642f5d8115eed942be9a94f625eef05469a36a7bb93aeb7fb428a55bd906f5f

dir=${1:?usage: fetch_highs.sh DIR}
archive="highs-$version-x86_64-linux-gnu-static-mit.tar.gz"
mkdir -p "$dir"
gh release download "v$version" --repo ERGO-Code/HiGHS --pattern "$archive" --dir "$dir" --clobber
echo "$sha256  $dir/$archive" | sha256sum --check
tar xzf "$dir/$archive" -C "$dir"
rm "$dir/$archive"
test -f "$dir/lib/libhighs.a"
