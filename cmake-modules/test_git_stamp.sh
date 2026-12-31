#!/bin/bash
# test_git_stamp.sh <source> <build>: the stamp linked into a binary must match its source.
# Oracle: git's own answer in a copy of <source>, configured with <build>'s dependencies.
# Catches a build folder outside the repository, an edit after configure, a foreign or
# snapshot repository and an exported tree being stamped "clean" or with a wrong hash.
set -u
source=$1 parent=$2
if ! git -C "$source" merge-base --is-ancestor 714e687a HEAD 2>/dev/null; then
    echo "SKIP: $source has no Dendro-GR history to copy"
    exit 77
fi
work=$(mktemp -d "$parent/git_stamp_test.XXXXXX")
trap 'rm -rf "$work"' EXIT
copy=$work/outer/copy build=$work/build fails=0
# the git identity below must not reach the user's own configuration
export HOME=$work XDG_CONFIG_HOME=$work GIT_CONFIG_GLOBAL=$work/.gitconfig
git config --global user.name test
git config --global user.email test@example.invalid
git config --global safe.directory '*'

cxx=$(sed -n 's/^CMAKE_CXX_COMPILER:[A-Z]*=//p' "$parent/CMakeCache.txt")
cache_args=()
while IFS= read -r entry; do
    cache_args+=("-D$entry")
done < <(grep -E '^(FETCHCONTENT_SOURCE_DIR_[A-Z0-9_]+|DENDRO_dendrolib_DIR|CMAKE_(C|CXX|Fortran)_COMPILER):[A-Z]+=.' "$parent/CMakeCache.txt")
for dep in "$parent"/_deps/*-src; do
    [ -d "$dep" ] || continue
    name=$(basename "$dep" -src)
    cache_args+=("-DFETCHCONTENT_SOURCE_DIR_${name^^}=$dep")
done

cat > "$work/print.cpp" <<'CPP'
#include <iostream>
#include "git_version_and_date.h"
int main() {
    std::cout << compile_info::currGitHash << compile_info::dirtyStatus << "\n";
}
CPP

configure() {
    cmake -S "$copy" -B "$build" "${cache_args[@]}" "$@" > "$work/configure.log" 2>&1 ||
        { tail -30 "$work/configure.log"; echo "FAIL: configure"; exit 1; }
}

# expect <case> <extended regex for the whole stamp> [<tree id>]: rebuild without cmake, then compare
expect() {
    local stamp tree
    cmake --build "$build" --target dendro_git_version_and_date > "$work/build.log" 2>&1 &&
        "$cxx" -I"$build/generated" "$work/print.cpp" "$build/libdendro_git_version_and_date.a" -o "$work/print" ||
        { tail -30 "$work/build.log"; echo "FAIL: build"; exit 1; }
    stamp=$("$work/print")
    if [[ $stamp =~ ^($2)$ ]]; then echo "ok:   $1: $stamp"
    else echo "FAIL: $1: '$stamp' does not match '$2'"; fails=$((fails + 1)); fi
    [ $# -lt 3 ] && return
    tree=$(sed -n 's/.*sourceTree = "\(.*\)".*/\1/p' "$build/generated/git_version_and_date.cpp")
    if [ "$tree" != "$3" ]; then echo "FAIL: $1: source tree '$tree', git says '$3'"; fails=$((fails + 1)); fi
}
head_hash() { git -C "$copy" rev-parse --short HEAD; }
head_tree() { git -C "$copy" rev-parse 'HEAD^{tree}'; }
edit() { echo "// edited" >> "$copy/BSSN_GR/src/grUtils.cpp"; }

# the copy holds the files under test, committed or not
mkdir "$work/outer"
git clone --quiet "$source" "$copy"
git -C "$copy" rm -r --quiet .
(cd "$source" && git ls-files -z --cached --others --exclude-standard | tar -c --null --ignore-failed-read -T - 2>/dev/null) | tar -x -C "$copy"
git -C "$copy" add --all --force
git -C "$copy" commit --quiet --allow-empty -m "files under test"

edit
configure
expect "edited before configure" "$(head_hash)-dirty"
git -C "$copy" checkout --quiet .
configure
expect "clean" "$(head_hash) \(clean repo\)" "$(head_tree)"
edit
expect "edited after configure" "$(head_hash)-dirty"
git -C "$copy" add --all
expect "edit staged" "$(head_hash)-dirty"
git -C "$copy" commit --quiet -m edit
expect "committed after configure" "$(head_hash) \(clean repo\)" "$(head_tree)"
touch "$copy/BSSN_GR/include/new.h"
expect "new untracked file" "$(head_hash)-dirty \(git lists only untracked files\)"
rm "$copy/BSSN_GR/include/new.h"

commit=$(head_hash) tree=$(head_tree)
git clone --quiet --depth 1 "file://$copy" "$work/shallow"
mv "$copy/.git" "$work/full.git"
expect "exported, no repository" "unknown \(no readable git repository at the source\)" "$tree"
git -C "$work/outer" init --quiet
git -C "$work/outer" commit --quiet --allow-empty -m outer
expect "exported into another repository" "unknown \(no readable git repository at the source\)" "$tree"
mv "$work/shallow/.git" "$copy/.git"
expect "shallow clone" "unknown \(shallow clone, .*\)" "$tree"
rm -rf "$copy/.git"
git -C "$copy" init --quiet
git -C "$copy" add --all
git -C "$copy" commit --quiet -m snapshot
expect "snapshot commit" "unknown \(the repository at the source lacks .*\)" "$tree"

configure "-DDENDRO_GR_SOURCE_COMMIT=$commit:$tree"
expect "snapshot, commit passed in" "$commit \(clean, commit passed in at configure\)" "$tree"
edit
expect "snapshot edited, commit passed in" "$commit-dirty \(commit passed in at configure\)"

echo "$fails failed"
[ "$fails" -eq 0 ]
