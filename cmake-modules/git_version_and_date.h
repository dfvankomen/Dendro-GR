#ifndef GIT_VERSION_H
#define GIT_VERSION_H

namespace compile_info {

extern const char *currGitHash;
extern const char *dirtyStatus;
extern const char *sourceTree;  // git tree id of the source files
// the same three for the dendrolib source the binary was built with
extern const char *libGitHash;
extern const char *libDirtyStatus;
extern const char *libSourceTree;
extern const char *compileDate;

}  // namespace compile_info

#endif
