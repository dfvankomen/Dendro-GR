#ifndef GIT_VERSION_H
#define GIT_VERSION_H

namespace compile_info {

extern const char *currGitHash;
extern const char *dirtyStatus;
extern const char *sourceTree;  // git tree id of the source files
extern const char *compileDate;

}  // namespace compile_info

#endif
