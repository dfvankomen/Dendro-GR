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

# Stamps the binary with the commits of its two sources, Dendro-GR and dendrolib.
# "Same as the commit" means that the git tree id of the files on disk equals the
# commit's, computed in a private index in the build folder, so a copy without a
# repository is checked the same way.

# the update step runs this file as a script, where no project has set the policies
if (CMAKE_SCRIPT_MODE_FILE)
    cmake_minimum_required(VERSION 3.18)
endif ()

set(CHECKGIT_MODULE_DIR ${CMAKE_CURRENT_LIST_DIR})
# first commit of each project: a repository without it is a snapshot or another project
set(CHECKGIT_ROOT_Dendro-GR 714e687a39b88ca81cec71b691b3991a8c4ffad4)
set(CHECKGIT_ROOT_dendrolib e9007a8d6955a0423fe3056ea57570db9192a3c9)
# tracked files that the project's own .gitignore hides
set(CHECKGIT_FORCE_ADD_dendrolib docs/fig/sc16.pdf docs/html/_formulas.log)

set(DENDRO_GR_SOURCE_COMMIT "" CACHE STRING
    "Commit of a source copied without its repository: output of git show -s --format=%h:%T <commit>")
set(DENDRO_dendrolib_SOURCE_COMMIT "" CACHE STRING
    "The same for dendrolib: output of git show -s --format=%h:%T <commit> in its repository")

# The functions below work on the source in CHECKGIT_SOURCE_DIR, whose project is CHECKGIT_NAME.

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

# Stop if a source file changed since the last build but is older than its start: make would
# keep the old object. <files> is git's listing, <started> a file touched before it was made.
function(CheckGitStaleObjects files started)
    set(record ${CHECKGIT_BINARY_DIR}/git-stamp.${CHECKGIT_NAME})
    set(files "source ${CHECKGIT_SOURCE_DIR}\n${files}\n")
    set(old_files "")
    set(stale "")
    if (EXISTS ${record}.files)
        file(READ ${record}.files old_files)
    elseif (EXISTS ${CHECKGIT_BINARY_DIR}/libdendro_git_version_and_date.a)
        message(FATAL_ERROR "${CHECKGIT_BINARY_DIR} was built without a record of its "
            "${CHECKGIT_NAME} source files, so its objects may be stale. Start from an empty build folder.")
    endif ()

    # objects are compiled again when the source is at another path
    string(FIND "${old_files}" "source ${CHECKGIT_SOURCE_DIR}\n" same_source)
    if (same_source EQUAL 0 AND NOT files STREQUAL old_files)
        string(REPLACE "\n" ";" changed "${files}")
        string(REPLACE "\n" ";" old_lines "${old_files}")
        list(REMOVE_ITEM changed ${old_lines})
        foreach (line IN LISTS changed)
            # "<mode> <blob> 0<tab><path>"; a new file has no object, a new mode does not matter
            string(REGEX MATCH "^[0-9]+( [0-9a-f]+ 0(\t(.*)))$" matched "${line}")
            set(path "${CMAKE_MATCH_3}")
            string(FIND "${old_files}" "${CMAKE_MATCH_2}\n" known)
            string(FIND "${old_files}" "${CMAKE_MATCH_1}\n" same_content)
            if (matched AND NOT known EQUAL -1 AND same_content EQUAL -1
                    AND NOT ${CHECKGIT_SOURCE_DIR}/${path} IS_NEWER_THAN ${record}.time)
                list(APPEND stale "${path}")
            endif ()
        endforeach ()
    endif ()
    if (stale)
        string(REPLACE ";" "\n  " stale "${stale}")
        message(FATAL_ERROR "These ${CHECKGIT_NAME} files changed since the last build in "
            "${CHECKGIT_BINARY_DIR}, but their times are older than it, so make would keep "
            "the old objects:\n  ${stale}\nStart from an empty build folder, or touch these files.")
    endif ()

    # configuring compiles nothing, so only a build renews the record
    if (CMAKE_SCRIPT_MODE_FILE)
        file(WRITE ${record}.files "${files}")
        file(RENAME ${started} ${record}.time)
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
    file(WRITE ${CHECKGIT_BINARY_DIR}/git-stamp.exclude "git-stamp.*\n${build_path}")

    set(private --git-dir=${CHECKGIT_BINARY_DIR}/git-stamp.git --work-tree=${CHECKGIT_SOURCE_DIR}
        -c core.autocrlf=false -c core.quotePath=false -c core.looseCompression=0)
    file(REMOVE_RECURSE ${CHECKGIT_BINARY_DIR}/git-stamp.git)
    set(started ${CHECKGIT_BINARY_DIR}/git-stamp.started)
    file(TOUCH ${started})
    CheckGitRun(init init --quiet --bare ${CHECKGIT_BINARY_DIR}/git-stamp.git)
    CheckGitRun(add ${private} add --all)
    foreach (hidden IN LISTS CHECKGIT_FORCE_ADD_${CHECKGIT_NAME})
        if (EXISTS ${CHECKGIT_SOURCE_DIR}/${hidden})
            CheckGitRun(hidden_add ${private} add --force ${hidden})
        endif ()
    endforeach ()
    CheckGitRun(tree ${private} write-tree)
    CheckGitRun(files ${private} ls-files --stage)
    if (init_OK AND add_OK AND tree_OK AND files_OK)
        CheckGitStaleObjects("${files}" ${started})
        set(${out} ${tree} PARENT_SCOPE)
    else ()
        message(WARNING "git could not read ${CHECKGIT_SOURCE_DIR}: the ${CHECKGIT_NAME} source is not "
            "compared with its commit, nor checked for files older than the last build")
        set(${out} "unknown" PARENT_SCOPE)
    endif ()
endfunction()

# Set <why> to the reason the repository at the source cannot name a commit of the project, or to "".
function(CheckGitRepository why)
    CheckGitRun(prefix rev-parse --show-prefix)
    CheckGitRun(shallow rev-parse --is-shallow-repository)
    CheckGitRun(descends merge-base --is-ancestor ${CHECKGIT_ROOT_${CHECKGIT_NAME}} HEAD)
    if (NOT prefix_OK OR NOT prefix STREQUAL "")
        set(${why} "no readable git repository at the source" PARENT_SCOPE)
    elseif (shallow STREQUAL "true")
        set(${why} "shallow clone, its history cannot be checked" PARENT_SCOPE)
    elseif (NOT descends_OK)
        set(${why} "the repository at the source lacks the ${CHECKGIT_NAME} history" PARENT_SCOPE)
    else ()
        set(${why} "" PARENT_SCOPE)
    endif ()
endfunction()

# Set <prefix>GIT_HASH, <prefix>GIT_DIRTY and <prefix>SOURCE_TREE to the stamp of one source.
# <commit_option> names the cache variable that passes its commit in.
function(CheckGitStamp prefix CHECKGIT_NAME CHECKGIT_SOURCE_DIR commit_option)
    CheckGitSourceTree(SOURCE_TREE)
    CheckGitRepository(no_commit)

    set(clean " (clean repo)")
    set(dirty "-dirty")
    # a passed commit wins over the repository, whose own commit may be a snapshot of it
    if (${commit_option})
        if (NOT ${commit_option} MATCHES "^([0-9a-f]+):([0-9a-f]+)$")
            message(FATAL_ERROR "${commit_option}='${${commit_option}}' is not "
                "the output of: git show -s --format=%h:%T <commit>")
        endif ()
        set(GIT_HASH ${CMAKE_MATCH_1})
        set(commit_tree ${CMAKE_MATCH_2})
        # only a repository that has the commit can tell whether the two halves belong together
        CheckGitRun(prefix_in_repository rev-parse --show-prefix)
        CheckGitRun(true_tree rev-parse --verify --quiet ${GIT_HASH}^{tree})
        if (prefix_in_repository_OK AND prefix_in_repository STREQUAL "" AND true_tree_OK
                AND NOT true_tree STREQUAL commit_tree)
            message(FATAL_ERROR "${commit_option}='${${commit_option}}' names two different commits: "
                "the tree of ${GIT_HASH} is ${true_tree}")
        endif ()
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

    foreach (value GIT_HASH GIT_DIRTY SOURCE_TREE)
        set(${prefix}${value} "${${value}}" PARENT_SCOPE)
    endforeach ()
endfunction()

function(CheckGitVersion)
    CheckGitStamp("" Dendro-GR ${CHECKGIT_GR_DIR} DENDRO_GR_SOURCE_COMMIT)
    CheckGitStamp(LIB_ dendrolib ${CHECKGIT_LIB_DIR} DENDRO_dendrolib_SOURCE_COMMIT)

    # rewrite the file only when the stamp changes, so an unchanged tree does not relink
    set(generated ${CHECKGIT_BINARY_DIR}/generated)
    set(state_file ${CHECKGIT_BINARY_DIR}/git-state.txt)
    set(state "${GIT_HASH}${GIT_DIRTY} ${SOURCE_TREE} ${LIB_GIT_HASH}${LIB_GIT_DIRTY} ${LIB_SOURCE_TREE}")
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

# Call after dendrolib is added: its objects wait for the check too.
function(CheckGitSetup dendrolib_dir)
    set(CHECKGIT_GR_DIR ${CMAKE_SOURCE_DIR})
    set(CHECKGIT_LIB_DIR ${dendrolib_dir})
    set(CHECKGIT_BINARY_DIR ${CMAKE_BINARY_DIR})
    set(stamp_file ${CMAKE_BINARY_DIR}/generated/git_version_and_date.cpp)

    add_custom_target(AlwaysCheckGit COMMAND ${CMAKE_COMMAND}
        -DCHECKGIT_GR_DIR=${CHECKGIT_GR_DIR}
        -DCHECKGIT_LIB_DIR=${CHECKGIT_LIB_DIR}
        -DCHECKGIT_BINARY_DIR=${CHECKGIT_BINARY_DIR}
        -DDENDRO_GR_SOURCE_COMMIT=${DENDRO_GR_SOURCE_COMMIT}
        -DDENDRO_dendrolib_SOURCE_COMMIT=${DENDRO_dendrolib_SOURCE_COMMIT}
        -P ${CHECKGIT_MODULE_DIR}/CheckGit.cmake
        BYPRODUCTS ${stamp_file}
        VERBATIM
        )

    add_library(dendro_git_version_and_date ${stamp_file})
    target_include_directories(dendro_git_version_and_date PUBLIC ${CMAKE_BINARY_DIR}/generated)
    add_dependencies(dendro_git_version_and_date AlwaysCheckGit)
    add_dependencies(dendro5 AlwaysCheckGit)

    CheckGitVersion()
endfunction()

if (CMAKE_SCRIPT_MODE_FILE)
    if (NOT CHECKGIT_LIB_DIR)
        message(FATAL_ERROR "The build folder was configured by another version of the source. "
            "Start from an empty one.")
    endif ()
    CheckGitVersion()
endif ()
