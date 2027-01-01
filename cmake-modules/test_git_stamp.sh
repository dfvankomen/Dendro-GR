#!/bin/bash
# test_git_stamp.sh <source> <build>: the stamp linked into a binary must match its source and its dendrolib.
# Oracle: git's own answer in a copy of each, configured with <build>'s dependencies.
# Catches an edited, foreign, snapshot or exported tree stamped "clean" or with a wrong
# hash, and old objects kept under a new stamp.
set -u
source=$1 parent=$2
if ! git -C "$source" merge-base --is-ancestor 714e687a HEAD 2>/dev/null; then
    echo "SKIP: $source has no Dendro-GR history to copy"
    exit 77
fi
library=$(sed -n 's/^DENDRO_dendrolib_DIR:[A-Z]*=//p' "$parent/CMakeCache.txt")
if ! git -C "$library" merge-base --is-ancestor e9007a8d HEAD 2>/dev/null; then
    echo "SKIP: $library has no dendrolib history to copy"
    exit 77
fi
work=$(mktemp -d "$parent/git_stamp_test.XXXXXX")
trap 'rm -rf "$work"' EXIT
copy=$work/outer/copy lib=$work/lib build=$work/build fails=0
# the git identity below must not reach the user's own configuration
export HOME=$work XDG_CONFIG_HOME=$work GIT_CONFIG_GLOBAL=$work/.gitconfig
git config --global user.name test
git config --global user.email test@example.invalid
git config --global safe.directory '*'

cxx=$(sed -n 's/^CMAKE_CXX_COMPILER:[A-Z]*=//p' "$parent/CMakeCache.txt")
cache_args=()
while IFS= read -r entry; do
    cache_args+=("-D$entry")
done < <(grep -E '^(FETCHCONTENT_SOURCE_DIR_[A-Z0-9_]+|USE_LOCAL_XSMM|LOCAL_XSMM_PATH|CMAKE_PREFIX_PATH|GSL_ROOT_DIR|CMAKE_(C|CXX|Fortran)_COMPILER):[A-Z]+=.' "$parent/CMakeCache.txt")
for dep in "$parent"/_deps/*-src; do
    [ -d "$dep" ] && [ "$dep" != "$library" ] || continue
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
cat > "$work/print_lib.cpp" <<'CPP'
#include <iostream>
#include "git_version_and_date.h"
int main() {
    std::cout << compile_info::libGitHash << compile_info::libDirtyStatus << "\n";
}
CPP

try_configure() {
    cmake -S "$copy" -B "$build" "-DDENDRO_dendrolib_DIR=$lib" "${cache_args[@]}" "$@" > "$work/configure.log" 2>&1
}
configure() {
    try_configure "$@" ||
        { tail -30 "$work/configure.log"; echo "FAIL: configure"; exit 1; }
}

build_stamp() { cmake --build "$build" --target dendro_git_version_and_date > "$work/build.log" 2>&1; }

# expect <case> <extended regex for the whole stamp> [<tree id>]: rebuild without cmake, then compare
expect() { expect_of print sourceTree "$@"; }
# expect_lib: the same for the library's stamp
expect_lib() { expect_of print_lib libSourceTree "$@"; }
expect_of() {
    local stamp tree program=$1 tree_name=$2
    shift 2
    build_stamp &&
        "$cxx" -I"$build/generated" "$work/$program.cpp" "$build/libdendro_git_version_and_date.a" -o "$work/print" >> "$work/build.log" 2>&1 ||
        { tail -30 "$work/build.log"; echo "FAIL: $1: build"; fails=$((fails + 1)); return; }
    stamp=$("$work/print")
    if [[ $stamp =~ ^($2)$ ]]; then echo "ok:   $1: $stamp"
    else echo "FAIL: $1: '$stamp' does not match '$2'"; fails=$((fails + 1)); fi
    [ $# -lt 3 ] && return
    tree=$(sed -n 's/.* \*'"$tree_name"' = "\(.*\)".*/\1/p' "$build/generated/git_version_and_date.cpp")
    if [ "$tree" != "$3" ]; then echo "FAIL: $1: source tree '$tree', git says '$3'"; fails=$((fails + 1)); fi
}
# refused <case> <extended regex> <command...>: the command must fail and its log must say why
refused() {
    local name=$1 reason=$2 rc=0
    shift 2
    : > "$work/configure.log"; : > "$work/build.log"
    "$@" || rc=$?
    if [ $rc -ne 0 ] && cat "$work"/{configure,build}.log | tr -s ' \n' ' ' | grep -qE "$reason"; then
        echo "ok:   $name: refused"
    else echo "FAIL: $name: rc=$rc, expected a refusal matching '$reason'"; fails=$((fails + 1)); fi
}
head_hash() { git -C "${1:-$copy}" rev-parse --short HEAD; }
head_tree() { git -C "${1:-$copy}" rev-parse 'HEAD^{tree}'; }
edit() { echo "// edited" >> "$copy/BSSN_GR/src/grUtils.cpp"; }

# the copy holds the files under test, committed or not
mkdir "$work/outer"
git clone --quiet "$source" "$copy"
git -C "$copy" rm -r --quiet .
(cd "$source" && git ls-files -z --cached --others --exclude-standard | tar -c --null --ignore-failed-read -T - 2>/dev/null) | tar -x -C "$copy"
git -C "$copy" add --all --force
git -C "$copy" commit --quiet --allow-empty -m "files under test"
git clone --quiet "$library" "$lib"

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

expect_lib "library clean" "$(head_hash "$lib") \(clean repo\)" "$(head_tree "$lib")"
echo "// edited" >> "$lib/include/mesh.h"
expect_lib "library edited" "$(head_hash "$lib")-dirty"
git -C "$lib" checkout --quiet .
lib_commit=$(head_hash "$lib") lib_tree=$(head_tree "$lib")
other_commit=$(git -C "$lib" rev-parse --short HEAD~1)
refused "library hash and tree of two commits" "names two different commits" \
    try_configure "-DDENDRO_dendrolib_SOURCE_COMMIT=$other_commit:$lib_tree"
mv "$lib/.git" "$work/lib.git"
configure "-DDENDRO_dendrolib_SOURCE_COMMIT="
expect_lib "library exported" "unknown \(no readable git repository at the source\)" "$lib_tree"
configure "-DDENDRO_dendrolib_SOURCE_COMMIT=$lib_commit:$lib_tree"
expect_lib "library exported, commit passed in" "$lib_commit \(clean, commit passed in at configure\)" "$lib_tree"

# a file unpacked with its old time over a used build folder
echo "// unpacked" >> "$lib/include/mesh.h"
touch -d "2020-01-01" "$lib/include/mesh.h"
refused "library file changed, time older than the build" "files changed since the last build.* include/mesh.h" build_stamp
refused "the same at configure" "files changed since the last build.* include/mesh.h" try_configure
touch "$lib/include/mesh.h"
expect_lib "the same file touched" "$lib_commit-dirty \(commit passed in at configure\)"
edit
touch -d "2020-01-01" "$copy/BSSN_GR/src/grUtils.cpp"
refused "file changed, time older than the build" "files changed since the last build.* BSSN_GR/src/grUtils.cpp" build_stamp
touch "$copy/BSSN_GR/src/grUtils.cpp"
echo new > "$copy/BSSN_GR/include/new.h"
touch -d "2020-01-01" "$copy/BSSN_GR/include/new.h"
chmod +x "$copy/BSSN_GR/include/grUtils.h"
expect "new file and new mode, old times" "$commit-dirty \(commit passed in at configure\)"
rm -f "$build"/git-stamp.*.files
refused "used build folder without a record" "built without a record" build_stamp

echo "$fails failed"
[ "$fails" -eq 0 ]
