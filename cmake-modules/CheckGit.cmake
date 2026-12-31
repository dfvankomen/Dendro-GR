# This CheckGit functionality comes in part from https://gitlab.com/jhamberg/cmake-examples
# and has been modified by David Van Komen for the purposes of this project

# ORIGINAL LICENSE:
#
# MIT License
#
# Copyright (c) 2901 Jonathan Hamberg
#
# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:
#
# The above copyright notice and this permission notice shall be included in all
# copies or substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
# AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
# OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
# SOFTWARE.
#

# Stamps the binary with the commit of its source. "Same as the commit" means that
# the git tree id of the files on disk equals the commit's, computed in a private
# index in the build folder, so a copy without a repository is checked the same way.

# the update step runs this file as a script, where no project has set the policies
if (CMAKE_SCRIPT_MODE_FILE)
    cmake_minimum_required(VERSION 3.18)
endif ()

set(CHECKGIT_MODULE_DIR ${CMAKE_CURRENT_LIST_DIR})
# first commit of Dendro-GR: a repository without it is a snapshot or another project
set(CHECKGIT_ROOT_COMMIT 714e687a39b88ca81cec71b691b3991a8c4ffad4)

set(DENDRO_GR_SOURCE_COMMIT "" CACHE STRING
    "Commit of a source copied without its repository: output of git show -s --format=%h:%T <commit>")

# Run git on the source tree. Sets <out> to its output and <out>_OK to whether it succeeded.
function(CheckGitRun out)
    execute_process(
        COMMAND ${CMAKE_COMMAND} -E env --unset=GIT_DIR --unset=GIT_WORK_TREE --unset=GIT_INDEX_FILE
            --unset=GIT_OBJECT_DIRECTORY --unset=GIT_COMMON_DIR
            git --no-replace-objects -c core.excludesFile=${CHECKGIT_BINARY_DIR}/git-stamp.exclude ${ARGN}
        WORKING_DIRECTORY ${CHECKGIT_SOURCE_DIR}
        RESULT_VARIABLE result
        OUTPUT_VARIABLE output
        OUTPUT_STRIP_TRAILING_WHITESPACE
        ERROR_QUIET
        )
    set(${out} "${output}" PARENT_SCOPE)
    if (result EQUAL 0)
        set(${out}_OK TRUE PARENT_SCOPE)
    else ()
        set(${out}_OK FALSE PARENT_SCOPE)
    endif ()
endfunction()

# Set <out> to the git tree id of the files in the source folder, or to "unknown".
function(CheckGitSourceTree out)
    # a build folder inside the source is not source
    file(RELATIVE_PATH build_path ${CHECKGIT_SOURCE_DIR} ${CHECKGIT_BINARY_DIR})
    if (build_path MATCHES "^\\.\\." OR CHECKGIT_BINARY_DIR STREQUAL CHECKGIT_SOURCE_DIR)
        set(build_path "")
    else ()
        set(build_path "/${build_path}/\n")
    endif ()
    file(WRITE ${CHECKGIT_BINARY_DIR}/git-stamp.exclude "git-stamp.git/\n${build_path}")

    set(private --git-dir=${CHECKGIT_BINARY_DIR}/git-stamp.git --work-tree=${CHECKGIT_SOURCE_DIR}
        -c core.autocrlf=false -c core.looseCompression=0)
    file(REMOVE_RECURSE ${CHECKGIT_BINARY_DIR}/git-stamp.git)
    CheckGitRun(init init --quiet --bare ${CHECKGIT_BINARY_DIR}/git-stamp.git)
    CheckGitRun(add ${private} add --all)
    CheckGitRun(tree ${private} write-tree)
    if (init_OK AND add_OK AND tree_OK)
        set(${out} ${tree} PARENT_SCOPE)
    else ()
        set(${out} "unknown" PARENT_SCOPE)
    endif ()
endfunction()

# Set <why> to the reason the repository at the source cannot name a Dendro-GR commit, or to "".
function(CheckGitRepository why)
    CheckGitRun(prefix rev-parse --show-prefix)
    CheckGitRun(shallow rev-parse --is-shallow-repository)
    CheckGitRun(descends merge-base --is-ancestor ${CHECKGIT_ROOT_COMMIT} HEAD)
    if (NOT prefix_OK OR NOT prefix STREQUAL "")
        set(${why} "no readable git repository at the source" PARENT_SCOPE)
    elseif (shallow STREQUAL "true")
        set(${why} "shallow clone, its history cannot be checked" PARENT_SCOPE)
    elseif (NOT descends_OK)
        set(${why} "the repository at the source lacks the Dendro-GR history" PARENT_SCOPE)
    else ()
        set(${why} "" PARENT_SCOPE)
    endif ()
endfunction()

function(CheckGitVersion)
    CheckGitSourceTree(SOURCE_TREE)
    CheckGitRepository(no_commit)

    set(clean " (clean repo)")
    set(dirty "-dirty")
    # a passed commit wins over the repository, whose own commit may be a snapshot of it
    if (DENDRO_GR_SOURCE_COMMIT)
        if (NOT DENDRO_GR_SOURCE_COMMIT MATCHES "^([0-9a-f]+):([0-9a-f]+)$")
            message(FATAL_ERROR "DENDRO_GR_SOURCE_COMMIT='${DENDRO_GR_SOURCE_COMMIT}' is not "
                "the output of: git show -s --format=%h:%T <commit>")
        endif ()
        set(GIT_HASH ${CMAKE_MATCH_1})
        set(commit_tree ${CMAKE_MATCH_2})
        set(clean " (clean, commit passed in at configure)")
        set(dirty "-dirty (commit passed in at configure)")
    elseif (no_commit)
        set(GIT_HASH "unknown")
    else ()
        CheckGitRun(GIT_HASH rev-parse --short HEAD)
        CheckGitRun(commit_tree rev-parse HEAD^{tree})
        CheckGitRun(changed diff --name-only HEAD)
        CheckGitRun(untracked ls-files --others --exclude-standard)
        if (changed STREQUAL "" AND NOT untracked STREQUAL "")
            set(dirty "-dirty (git lists only untracked files)")
        endif ()
    endif ()

    if (GIT_HASH STREQUAL "unknown")
        set(GIT_DIRTY " (${no_commit})")
    elseif (SOURCE_TREE STREQUAL "unknown")
        set(GIT_DIRTY " (not compared with the source)")
    elseif (SOURCE_TREE STREQUAL commit_tree)
        set(GIT_DIRTY "${clean}")
    else ()
        set(GIT_DIRTY "${dirty}")
    endif ()

    # rewrite the file only when the stamp changes, so an unchanged tree does not relink
    set(generated ${CHECKGIT_BINARY_DIR}/generated)
    set(state_file ${CHECKGIT_BINARY_DIR}/git-state.txt)
    set(state "${GIT_HASH}${GIT_DIRTY} ${SOURCE_TREE}")
    set(old_state "")
    if (EXISTS ${state_file})
        file(READ ${state_file} old_state)
    endif ()
    configure_file(${CHECKGIT_MODULE_DIR}/git_version_and_date.h ${generated}/git_version_and_date.h COPYONLY)
    if (NOT state STREQUAL old_state OR NOT EXISTS ${generated}/git_version_and_date.cpp)
        execute_process(COMMAND date OUTPUT_VARIABLE COMPILE_DATE_TIME OUTPUT_STRIP_TRAILING_WHITESPACE)
        configure_file(${CHECKGIT_MODULE_DIR}/git_version_and_date.cpp.in
            ${generated}/git_version_and_date.cpp @ONLY)
        file(WRITE ${state_file} "${state}")
    endif ()
endfunction()

function(CheckGitSetup)
    set(CHECKGIT_SOURCE_DIR ${CMAKE_SOURCE_DIR})
    set(CHECKGIT_BINARY_DIR ${CMAKE_BINARY_DIR})
    set(stamp_file ${CMAKE_BINARY_DIR}/generated/git_version_and_date.cpp)

    add_custom_target(AlwaysCheckGit COMMAND ${CMAKE_COMMAND}
        -DCHECKGIT_SOURCE_DIR=${CHECKGIT_SOURCE_DIR}
        -DCHECKGIT_BINARY_DIR=${CHECKGIT_BINARY_DIR}
        -DDENDRO_GR_SOURCE_COMMIT=${DENDRO_GR_SOURCE_COMMIT}
        -P ${CHECKGIT_MODULE_DIR}/CheckGit.cmake
        BYPRODUCTS ${stamp_file}
        VERBATIM
        )

    add_library(dendro_git_version_and_date ${stamp_file})
    target_include_directories(dendro_git_version_and_date PUBLIC ${CMAKE_BINARY_DIR}/generated)
    add_dependencies(dendro_git_version_and_date AlwaysCheckGit)

    CheckGitVersion()
endfunction()

if (CMAKE_SCRIPT_MODE_FILE)
    CheckGitVersion()
endif ()
