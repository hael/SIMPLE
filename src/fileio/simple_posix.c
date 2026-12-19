/**
 *   simple_posix.c
 *   POSIX system calls for SIMPLE
 *
 *   OS file utilities to allow simple to interface to POSIX functions without using system calls
 *
 *   Michael Eager   2018
 */
#define  _POSIX_C_SOURCE 200809L
#define _THREAD_SAFE
#define _DEFAULT_SOURCE
#define _GNU_SOURCE             /* See feature_test_macros(7) */
#ifdef __APPLE__
#define _DARWIN_C_SOURCE
#include <MacTypes.h>
#define _BSD_SOURCE
#define __DARWIN_C_SOURCE
#endif
#include <sys/types.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <sys/statvfs.h>       /* free-space query */
#include <fcntl.h> // for open, O_RDWR, O_CREAT
#include <fts.h>               /* file traversal */
#include <sys/wait.h>
#if defined(__linux__)
#include <sys/sysmacros.h>     /* major()/minor() on modern glibc */
#endif
#include <string.h>
#include <ctype.h>
#include <errno.h>          /*     extern int errno;   */
#include <pwd.h>
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <unistd.h>       /* getpid()  */
#include <sys/resource.h>
#include <pthread.h>
#include <dirent.h>      /* DIR and scandir,DT_DIR */
#include <time.h>
#include <glob.h>
#include <regex.h>
#include <limits.h>      /* PATH_MAX */
#include <ftw.h>
void noprint(FILE *f,...){}
#define dgprintf noprint
#define LONGSTRLEN 1024
#define MAKEDIR makedir_
#define REMOVEDIR removedir_
#define LIST_DIRS list_dirs_
#define GLOB_FILE_LIST glob_file_list_
#define GLOB_RM_ALL glob_rm_all_
#define GET_ABSOLUTE_PATHNAME get_absolute_pathname_
#define SUBPROCESS subprocess_
#define WAIT_PID wait_pid_
#define GET_SYSINFO get_sysinfo_
#define RMDIRECTORIES rmDirectories_
#define REMOVE_DIRECTORY remove_directory_

static int saved_stdout_fd = -1;
static int saved_stderr_fd = -1;

// Protect fortran strings by appending '\0' to end
char *F90to_cstring(char *str, int len)
{
    char *res; /* C arrays are from 0:len-1 */
    if(len > LONGSTRLEN) {
        fprintf(stderr, "Warning: simple_posix.c: possible strlen error in converting f90 string to c-string\n");
    }
    if((res = (char*)malloc(len + 1))) {
        strncpy(res, str, len);
        res[len] = '\0';
    }
    return res;
}

int fstrlen(char *f, int max_f)
{
    for(; max_f > 0 && (isspace(f[max_f - 1]) || f[max_f - 1] == '\0'); max_f--);
    return max_f;
}

static char *c2fstr(char* cstr, char *fstr, int elem_len, int sizeofcstr)
{
    int i, j;
    /* elem_len includes \0 for C strings. Fortran strings don't have term. \0.
       Useful size of string must be the same in both languages. */
    for(i = 0; i < sizeofcstr / elem_len; i++) {
        for(j = 1; j < elem_len && *cstr; j++) *fstr++ = *cstr++;
        cstr += 1 + elem_len - j;
        for(; j < elem_len; j++) *fstr++ = ' ';
    } /* f951 - Seems to be returning the original fstr. */
    return fstr - sizeofcstr + sizeofcstr / elem_len;
}

void f2cstr(char* f_str, char* c_str, unsigned length)
{
    /* fprintf (stderr, "f2cstr in '%.*s'\n", length, f_str); */

    unsigned i = length - 1;
    strncpy(c_str, f_str, length);

    while(f_str[i] == ' ') {
        c_str[i] = '\0';
        if(i == 0)
            break;
        i--;
    }
    /* fprintf (stderr, "f2cstr out '%s'\n", c_str); */
}

int simple_sync_file_path(const char *path)
{
    int fd = open(path, O_RDONLY);
    int status;
    if(fd < 0) return -1;
    status = fsync(fd);
    if(close(fd) != 0 && status == 0) status = -1;
    return status;
}

int simple_sync_directory_path(const char *path)
{
    int fd = open(path, O_RDONLY);
    int status;
    if(fd < 0) return -1;
    status = fsync(fd);
    if(close(fd) != 0 && status == 0) status = -1;
    return status;
}

int simple_atomic_replace_path(const char *source, const char *destination)
{
    return rename(source, destination);
}

int simple_redirect_output(char *path, int *len)
{
    char *cpath = NULL;
    int fd;
    if(path == NULL || len == NULL || *len < 1) return -1;
    fflush(NULL);
    if(saved_stdout_fd >= 0 || saved_stderr_fd >= 0) return -2;
    cpath = F90to_cstring(path, *len);
    if(cpath == NULL) return -3;
    saved_stdout_fd = dup(STDOUT_FILENO);
    saved_stderr_fd = dup(STDERR_FILENO);
    if(saved_stdout_fd < 0 || saved_stderr_fd < 0) {
        free(cpath);
        return -4;
    }
    fd = open(cpath, O_WRONLY | O_CREAT | O_APPEND, 0666);
    free(cpath);
    if(fd < 0) return -5;
    if(dup2(fd, STDOUT_FILENO) < 0) {
        close(fd);
        return -6;
    }
    if(dup2(fd, STDERR_FILENO) < 0) {
        close(fd);
        return -7;
    }
    close(fd);
    return 0;
}

int simple_restore_output(void)
{
    int status = 0;
    fflush(NULL);
    if(saved_stdout_fd >= 0) {
        if(dup2(saved_stdout_fd, STDOUT_FILENO) < 0) status = -2;
        close(saved_stdout_fd);
        saved_stdout_fd = -1;
    }
    if(saved_stderr_fd >= 0) {
        if(dup2(saved_stderr_fd, STDERR_FILENO) < 0) status = -3;
        close(saved_stderr_fd);
        saved_stderr_fd = -1;
    }
    return status;
}

/* Preserve the GNU Fortran STAT field order on compilers with a 32-bit intrinsic. */
int simple_stat_path(const char *path, int64_t values[13])
{
    struct stat info;
    if (stat(path, &info) != 0) return errno;
    values[0]  = info.st_dev;
    values[1]  = info.st_ino;
    values[2]  = info.st_mode;
    values[3]  = info.st_nlink;
    values[4]  = info.st_uid;
    values[5]  = info.st_gid;
    values[6]  = info.st_rdev;
    values[7]  = info.st_size;
    values[8]  = info.st_atime;
    values[9]  = info.st_mtime;
    values[10] = info.st_ctime;
    values[11] = info.st_blksize;
    values[12] = info.st_blocks;
    return 0;
}

int isdir(char* pathname, int* len, size_t ivf_pathname)
{
    if(pathname == NULL  || *len < 1) {
        perror("Failed : simple_posix.c::isdir inputs poorly defined");
        return 0;
    }
    //printf("isdir pathname :%s: len %d\n",  pathname, *len);
    char* cpathname = F90to_cstring(pathname, *len);
    if(!cpathname) {
        printf("%d %s\nisdir failed to create str %s\n", errno, strerror(errno), pathname);
        perror("Failed : simple_posix.c::isdir ");
        return 0;
    }
    dgprintf(stderr, "DEBUG: In simple_posix.c::isdir pathname :%s:\n",  cpathname);

    struct stat ibuf;
    int i = stat(cpathname, &ibuf);
    free(cpathname);
    if (i != 0) return 0;
    dgprintf(stderr, "DEBUG: In isdir stat mode %ud\t isdir %d\n", ibuf.st_mode, S_ISDIR(ibuf.st_mode));
    dgprintf(stderr, "DEBUG: In isdir stat mode s_ifdir %d\n" , (ibuf.st_mode & S_IFMT) == S_IFDIR);

    return S_ISDIR(ibuf.st_mode) ? 1 : 0;
}

// Recursive make directory
int makedir(char *path,
    int* charLen,
    size_t ivf_path)
{
    /* https://gist.github.com/JonathonReinhart/8c0d90191c38af2dcadb102c4e202950 */
    /* Adapted from http://stackoverflow.com/a/2336245/119527 */

    /*
      EACCES The parent directory does not allow write permission to the process,
      or one of the directories in pathname did not allow search permission. (See
      also path_resolution(7).)

      EDQUOT The user's quota of disk blocks or inodes on the filesystem has been
      exhausted.

      EEXIST pathname already exists (not necessarily as a directory). This
      includes the case where pathname is a symbolic link, dangling or not.

      EFAULT pathname points outside your accessible address space.

      ELOOP  Too many symbolic links were encountered in resolving pathname.

      EMLINK The number of links to the parent directory would exceed LINK_MAX.

      ENAMETOOLONG
      pathname was too long.

      ENOENT A directory component in pathname does not exist or is a dangling
      symbolic link.

      ENOMEM Insufficient kernel memory was available.

      ENOSPC The device containing pathname has no room for the new directory.

      ENOSPC The new directory cannot be created because the user's disk quota is
      exhausted.

      ENOTDIR
      A component used as a directory in pathname is not, in fact, a directory.

      EPERM The filesystem containing pathname does not support the creation of
      directories.

      EROFS  pathname refers to a file on a read-only filesystem.

      The following additional errors can occur for mkdirat():

      EBADF  dirfd is not a valid file descriptor.

      ENOTDIR pathname is relative and dirfd is a file descriptor referring to a
      file other than a directory.
    */
    char *cpath = F90to_cstring(path, *charLen);
    // fprintf(stderr, "makedir  %d  %d %s  %s\n",  *charLen, strlen(path), path, cpath);
    if(cpath == NULL) {
        printf("%d %s\n makedir failed to convert string (unprotected) %s\n", errno, strerror(errno), path);
        perror("Failed : simple_posix.c::remove_dir ");
        return -2;
    }
    char _path[LONGSTRLEN];
    char *p;
    errno = 0;
    /* Copy string so its mutable */
    if(*charLen > sizeof(_path) - 1) {
        errno = ENAMETOOLONG;
        free(cpath);
        return -1;
    }
    strcpy(_path, cpath);
    // fprintf(stderr, "makedir %d [%s]\n" , strlen(_path), _path);
    free(cpath);
    /* Iterate the string */
    for(p = _path + 1; *p; p++) {
        if(*p == '/') {
            /* Temporarily truncate */
            *p = '\0';
            if(mkdir(_path, S_IRWXU|S_IRWXG) != 0) {
                if(errno != EEXIST) {
                    fprintf(stderr, "makedir %s\nerrno:%d msg:%s\n", _path, errno, strerror(errno));
                    perror("Failed : mkdir in simple_posix::makedir");
                    return -1;
                }
            }
            *p = '/';
        }
    }
    if(mkdir(_path, S_IRWXU|S_IRWXG) != 0) {
        if(errno != EEXIST) {
            fprintf(stderr, "makedir %s\nerrno:%d msg:%s\n", _path, errno, strerror(errno));
            perror("Failed : mkdir in simple_posix::makedir");
            return -1;
        }
    }
    return 0;
}

// Recursive remove directory
int removedir(char *path, int* len, int* count, size_t ivf_path)
{
    /* https://gist.github.com/JonathonReinhart/8c0d90191c38af2dcadb102c4e202950 */
    /* Adapted from http://stackoverflow.com/a/2336245/119527 */

    /*
      EACCES Write access to the directory containing pathname was not allowed, or
      one of the directories in the path prefix of pathname did not allow search
      permission. (See also path_resolution(7).

      EBUSY pathname is currently in use by the system or some process that
      prevents its removal. On Linux this means pathname is currently used as a
      mount point or is the root directory of the calling process.

      EFAULT pathname points outside your accessible address space.

      EINVAL pathname has .  as last component.

      ELOOP  Too many symbolic links were encountered in resolving pathname.

      ENAMETOOLONG
      pathname was too long.

      ENOENT A directory component in pathname does not exist or is a dangling
      symbolic link.

      ENOMEM Insufficient kernel memory was available.

      ENOTDIR pathname, or a component used as a directory in pathname, is not, in
      fact, a directory.

      ENOTEMPTY pathname contains entries other than . and .. ; or, pathname has
      .. as its final component. POSIX.1 also allows EEXIST for this condition.

      EPERM The directory containing pathname has the sticky bit (S_ISVTX) set and
      the process's effective user ID is neither the user ID of the file to be
      deleted nor that of the directory containing it, and the process is not
      privileged (Linux: does not have the CAP_FOWNER capability).

      EPERM The filesystem containing pathname does not support the removal of
      directories.

      EROFS  pathname refers to a directory on a read-only filesystem.
    */
    char *cpath = F90to_cstring(path, *len);
    if(cpath == NULL) {
        printf("%d %s\n removedir failed to convert string (unprotected) %s\n", errno, strerror(errno), path);
        perror("Failed : simple_posix.c::remove_dir ");
        return -2;
    }
    //  const size_t len = strlen(cpath);
    char _path[LONGSTRLEN];
    char *p;
    errno = 0;

    /* Copy string so its mutable */
    if(*len > (int)sizeof(_path) - 1) {
        errno = ENAMETOOLONG;
        free(cpath);
        return -1;
    }
    strncpy(_path, cpath, *len);
    free(cpath);
    printf("DEBUG:in removedir  rmdir %s\n", _path);
    if(rmdir(_path) != 0) {
        if(errno != ENOTEMPTY)
            return -1;
    }
    /* Iterate the string */
    for(p = _path + *len - 1; *p; p--) {
        if(*p == '/') {
            /* Temporarily truncate */
            *p = '\0';
            printf("DEBUG:  rmdir %s\n", _path);
            if(rmdir(_path) != 0) {
                if(errno != ENOTEMPTY)
                    printf("rmdir %s\nerrno:%d msg:%s\n", _path, errno, strerror(errno));
                perror("Failed : rmdir in simple_posix::removedir");
                return -1;
            }

            *p = '/';
        }
    }
    if(rmdir(_path) != 0) {
        if(errno != ENOTEMPTY) {
            printf("rmdir %s\nerrno:%d msg:%s\n", _path, errno, strerror(errno));
            perror("Failed : rmdir in simple_posix::removedir");
            return -1;
        }
    }
    *count = 1;
    printf("DEBUG:in removedir  completed rmdir %s\n", _path);
    return 0;
}

// list directories in directory 'path'
int list_dirs(char * path, int*len, char * fout, int*len_fout, int* count, size_t ivf_path)
{
    char *cpath = F90to_cstring(path, *len);
    if(cpath == NULL) {
        printf("%d %s\nlist_dirs failed to open convert string (unprotected) %s\n", errno, strerror(errno), path);
        perror("Failed : simple_posix.c::list_dirs ");
        return -1;
    }
    char *cfout = F90to_cstring(fout, *len_fout);
    if(cfout == NULL) {
        printf("%d %s\nlist_dirs failed to convert string (unprotected) %s\n", errno, strerror(errno), fout);
        perror("Failed : simple_posix.c::list_dirs ");
        free(cpath);
        return -1;
    }
    // errno is provided by <errno.h> and system headers; do not redeclare.
    DIR *d;
    int fcount = 0;
    d = opendir(cpath);
    free(cpath);
    if(d) {
        FILE* f = fopen(cfout, "w");
        if(f) {
            free(cfout);
            fcount = 0;
            struct dirent *dir;
            while((dir = readdir(d)) != NULL) {
                int is_directory = dir->d_type == DT_DIR;
                // NFS and other network filesystems may not populate d_type.
                if(!is_directory && dir->d_type == DT_UNKNOWN) {
                    struct stat entry_stat;
                    if(fstatat(dirfd(d), dir->d_name, &entry_stat, AT_SYMLINK_NOFOLLOW) == 0) {
                        is_directory = S_ISDIR(entry_stat.st_mode);
                    }
                }
                if(is_directory && strcmp(dir->d_name, ".") != 0 && strcmp(dir->d_name, "..") != 0) {
                    fprintf(f, "%s\n", dir->d_name);
                    fcount++;
                }
            }
            fclose(f);
        } else {
            printf("%d %s\nlist_dirs opendir failed to open temp file\n", errno, strerror(errno));
            perror("Failed : simple_posix.c::list_dirs ");
            free(cfout);
            closedir(d);
            return -1;
        }
        closedir(d);
    } else {
        printf("%d %s\nlist_dirs opendir failed to open %s\n", errno, strerror(errno), path);
        perror("Failed : simple_posix.c::list_dirs ");
        free(cfout);
        return -1;
    }
    *count = fcount;
    return 0;
}

int wait_pid(int* cpid)
{
    int status;
    pid_t w;
    if(*cpid > 0) {
        do {
          pid_t c = (pid_t) * cpid;
            w = waitpid(c , &status, WNOHANG | WUNTRACED | WCONTINUED);
            if(w == -1) {
                perror("waitpid");
                exit(1);
            }

            if(WIFEXITED(status)) {
                printf("exited, status=%d\n", WEXITSTATUS(status));
            } else if(WIFSIGNALED(status)) {
                printf("killed by signal %d\n", WTERMSIG(status));
            } else if(WIFSTOPPED(status)) {
                printf("stopped by signal %d\n", WSTOPSIG(status));
            } else if(WIFCONTINUED(status)) {
                printf("continued\n");
            }
        } while(!WIFEXITED(status) && !WIFSIGNALED(status));
    } else return -1;

    return (int) w;
}

char * lrealpath(const char *filename)
{
    /* Method 3: Now we're getting desperate!  The system doesn't have a
       compile time buffer size and no alternative function.  Query the
       OS, using pathconf(), for the buffer limit.  Care is needed
       though, some systems do not limit PATH_MAX (return -1 for
       pathconf()) making it impossible to pass a correctly sized buffer
       to realpath() (it could always overflow).  On those systems, we
       skip this.  */
    /* Find out the max path size.  */
    long path_max = pathconf("/", _PC_PATH_MAX);
    if(path_max > 0) {
        /* PATH_MAX is bounded.  */
        char *buf, *rp, *ret;
        buf = (char *) malloc(path_max);
        if(buf == NULL)
            return NULL;
        rp = realpath(filename, buf);
        ret = strdup(rp ? rp : filename);
        free(buf);
        return ret;
    }
    return NULL;
}

// returns a null-terminated string containing the canonicalized absolute pathname corresponding to path.
int  get_absolute_pathname(char* in, int* inlen, char* out, int* outlen)
{
    // realpath(in, resolved_path);
    //      printf("\n%s\n",resolved_path);
    //      return 0;
    char *filein = F90to_cstring(in, *inlen);
#if defined(HAVE_CANONICALIZE_FILE_NAME)
    char *resolved = canonicalize_file_name(filein);
#else
    char *resolved = lrealpath(filein);
#endif

    if(resolved == NULL) {
      fprintf(stderr, "%d %s\nget_absolute_path failed to canonicalize  file %s\n", errno, strerror(errno), filein);
        perror("Failed : simple_posix.c::get_absolute_pathname ");
        return 1;
    }
    *outlen = strlen(resolved) ;
    if (*outlen > LONGSTRLEN){
      fprintf(stderr, "get_absolute_path: lrealpath returned string longer than str max (%d): \nstrlen %d  \npath:%s \n",LONGSTRLEN, *outlen, resolved);
    }
    strncpy(out, resolved, *outlen);
    out[*outlen] = '\0';

    c2fstr(resolved, out, *outlen, sizeof(resolved));
    out[0] = '/';

    free(filein);
    free(resolved);

    return 0;
}

#ifdef __APPLE__
#include <mach/mach.h>
#include <mach/vm_statistics.h>
#include <mach/mach_types.h>
#include <mach/mach_init.h>
#include <mach/mach_host.h>
#include <sys/sysctl.h>
#include <libproc.h>
#include <mach/vm_types.h>
#include <mach/vm_task.h>
#include <mach/task.h>
#else
#include <sys/sysinfo.h>
#endif
int get_sysinfo(long* HWMusage, long*totalram, long* sharedram, long* bufferram, long* totalhigh)
{
    *sharedram = 0L;       /* Amount of shared memory */
    *bufferram = 0L;       /* Memory used by buffers */
    *totalhigh = 0L;       /* Total high memory size */
    *HWMusage = 0L;        /* high water mark -- last peak memory used */

#ifdef __APPLE__
//Total RAM used
    int mib[2];
    int64_t physical_memory;
    mib[0] = CTL_HW;
    mib[1] = HW_MEMSIZE;
    size_t length = sizeof(int64_t);
    sysctl(mib, 2, &physical_memory, &length, NULL, 0);

    //Virtual Memory Currently Used by my Process
    struct task_basic_info t_info;
    mach_msg_type_number_t t_info_count = TASK_BASIC_INFO_COUNT;

    if(KERN_SUCCESS != task_info(mach_task_self(),
                                 TASK_BASIC_INFO, (task_info_t)&t_info,
                                 &t_info_count)) {
        perror("unable to get virtual memswap usage by calling taskinfo");
        return -1;
    }
// resident size is in t_info.resident_size;
// virtual size is in t_info.virtual_size;
    // RAM currently used
    vm_size_t page_size;
    mach_port_t mach_port;
    mach_msg_type_number_t count;
    vm_statistics64_data_t vm_stats;
    long long free_memory = 0;
    long long used_memory = 0;
    mach_port = mach_host_self();
    count = sizeof(vm_stats) / sizeof(natural_t);
    if(KERN_SUCCESS == host_page_size(mach_port, &page_size) &&
       KERN_SUCCESS == host_statistics64(mach_port, HOST_VM_INFO,
                                         (host_info64_t)&vm_stats, &count)) {
        free_memory = (int64_t)vm_stats.free_count * (int64_t)page_size;

        used_memory = ((int64_t)vm_stats.active_count +
                                 (int64_t)vm_stats.inactive_count +
                                 (int64_t)vm_stats.wire_count) * (int64_t)page_size;
        printf("free memory: %lld\nused memory: %lld\n", free_memory, used_memory);
    }


    *totalram =  physical_memory;           /* Total usable main memory size (bytes)*/
    *sharedram = t_info.virtual_size;       /* Amount of shared memory */
    *bufferram = t_info.resident_size;      /* Memory used by buffers */
    *totalhigh = free_memory + used_memory; /* Total high water mark memory size */
    *HWMusage =  used_memory;               /* high memory size used */

#else
        struct sysinfo s;
        if( sysinfo(&s) ) {
            perror("simple_posix.c::get_sysinfo unable to get mem usage by calling sysinfo");
            return -1;
        } else {
            *totalram = s.totalram;           /* Total usable main memory size */
            //*freeram=s.freeram;               /* Available memory size */
            *sharedram = s.sharedram;       /* Amount of shared memory */
            *bufferram = s.bufferram;              /* Memory used by buffers */
            *totalhigh = s.totalhigh;              /* Total high memory size */
            *HWMusage = s.totalhigh - s.freehigh; /* high memory size used */
        }
#endif
        return 0;
}

#if defined(__linux__)
/* clear_refs resets the Linux RSS peak for every reader in this process. */
static int64_t rss_peak_before_reset;
#endif

/* Peak resident set size for the current process, normalized to bytes.
 * Linux reports ru_maxrss in KiB while macOS reports bytes. Include peaks
 * saved before any Linux interval reset. */
int64_t simple_peak_rss_bytes(void)
{
    struct rusage usage;
    if (getrusage(RUSAGE_SELF, &usage) != 0) return -1;
#ifdef __APPLE__
    return (int64_t)usage.ru_maxrss;
#elif defined(__linux__)
    int64_t peak = (int64_t)usage.ru_maxrss * 1024;
    int64_t earlier = __atomic_load_n(&rss_peak_before_reset, __ATOMIC_RELAXED);
    return peak > earlier ? peak : earlier;
#else
    return (int64_t)usage.ru_maxrss * 1024;
#endif
}

/* Current resident set size for the current process, normalized to bytes.
 * Unlike the peak query this value may decrease after phase-local teardown,
 * although an allocator is free to retain released pages. */
int64_t simple_current_rss_bytes(void)
{
#if defined(__APPLE__)
    struct task_basic_info info;
    mach_msg_type_number_t count = TASK_BASIC_INFO_COUNT;
    if (task_info(mach_task_self(), TASK_BASIC_INFO, (task_info_t)&info, &count) != KERN_SUCCESS) return -1;
    return (int64_t)info.resident_size;
#elif defined(__linux__)
    FILE *stream;
    unsigned long ignored_pages, resident_pages;
    long page_size;
    stream = fopen("/proc/self/statm", "r");
    if (stream == NULL) return -1;
    if (fscanf(stream, "%lu %lu", &ignored_pages, &resident_pages) != 2) {
        fclose(stream);
        return -1;
    }
    fclose(stream);
    page_size = sysconf(_SC_PAGESIZE);
    if (page_size <= 0) return -1;
    return (int64_t)resident_pages * (int64_t)page_size;
#else
    return -1;
#endif
}

/* Host memory in use, excluding reclaimable file pages. */
int64_t simple_node_mem_in_use_bytes(void)
{
#if defined(__APPLE__)
    vm_statistics64_data_t vm;
    mach_msg_type_number_t count = HOST_VM_INFO64_COUNT;
    mach_port_t host = mach_host_self();
    kern_return_t rc = host_statistics64(host, HOST_VM_INFO64, (host_info64_t)&vm, &count);
    mach_port_deallocate(mach_task_self(), host);
    if (rc != KERN_SUCCESS || count < HOST_VM_INFO64_REV1_COUNT) return -1;
    int64_t pages = (int64_t)vm.wire_count + vm.compressor_page_count +
                    vm.internal_page_count - vm.purgeable_count;
    return pages * (int64_t)vm_kernel_page_size;
#elif defined(__linux__)
    FILE *stream;
    char line[256];
    long long kib, total_kib = -1, avail_kib = -1;
    stream = fopen("/proc/meminfo", "r");
    if (stream == NULL) return -1;
    while (fgets(line, sizeof(line), stream) != NULL) {
        if (sscanf(line, "MemTotal: %lld kB", &kib) == 1) total_kib = kib;
        else if (sscanf(line, "MemAvailable: %lld kB", &kib) == 1) avail_kib = kib;
    }
    fclose(stream);
    if (total_kib < 0 || avail_kib < 0) return -1;
    return (int64_t)(total_kib - avail_kib) * 1024;
#else
    return -1;
#endif
}

/* Physical memory of the node in bytes: MemTotal on Linux, hw.memsize on macOS; -1 elsewhere */
int64_t simple_node_mem_total_bytes(void)
{
#if defined(__APPLE__)
    int mib[2] = {CTL_HW, HW_MEMSIZE};
    int64_t physical_memory = 0;
    size_t length = sizeof(physical_memory);
    if (sysctl(mib, 2, &physical_memory, &length, NULL, 0) != 0 || physical_memory <= 0) return -1;
    return physical_memory;
#elif defined(__linux__)
    FILE *stream;
    char line[256];
    long long kib, total_kib = -1;
    stream = fopen("/proc/meminfo", "r");
    if (stream == NULL) return -1;
    while (fgets(line, sizeof(line), stream) != NULL) {
        if (sscanf(line, "MemTotal: %lld kB", &kib) == 1) {
            total_kib = kib;
            break;
        }
    }
    fclose(stream);
    return total_kib < 0 ? -1 : (int64_t)total_kib * 1024;
#else
    return -1;
#endif
}

/* The node's processor, for info_machine: its model in model (NUL-terminated, at most model_len bytes), the
 * logical and physical cores, the packages (sockets), and the core types (performance levels, macOS's
 * hw.perflevel<i>): nlevels of them, each with its name (level_len bytes a name, NUL-terminated, in level_names)
 * and its physical cores. A count that cannot be read is -1; nlevels is 0 where the platform has no levels.
 * macOS: sysctl. Linux: /proc/cpuinfo (physical cores and packages from its distinct physical and core ids,
 * -1 where it gives none, as on most ARM systems) and the online processors. */
#define SIMPLE_CPU_MAX_PAIRS 8192
void simple_cpu_info(char *model, int model_len, int *nlogical, int *nphysical, int *npackages,
                     int *nlevels, int max_levels, char *level_names, int level_len, int *level_cores)
{
    int i;
    if (model_len > 0) model[0] = '\0';
    *nlogical = *nphysical = *npackages = -1;
    *nlevels  = 0;
    for (i = 0; i < max_levels; i++) {
        if (level_len > 0) level_names[i * level_len] = '\0';
        level_cores[i] = -1;
    }
#if defined(__APPLE__)
    {
        int    value, nperf = 0;
        size_t length;
        char   key[64];
        length = (size_t)model_len;
        if (model_len > 0 && sysctlbyname("machdep.cpu.brand_string", model, &length, NULL, 0) != 0) model[0] = '\0';
        length = sizeof(value);
        if (sysctlbyname("hw.logicalcpu", &value, &length, NULL, 0) == 0) *nlogical = value;
        length = sizeof(value);
        if (sysctlbyname("hw.physicalcpu", &value, &length, NULL, 0) == 0) *nphysical = value;
        length = sizeof(value);
        if (sysctlbyname("hw.packages", &value, &length, NULL, 0) == 0) *npackages = value;
        length = sizeof(nperf);
        if (sysctlbyname("hw.nperflevels", &nperf, &length, NULL, 0) != 0) nperf = 0;
        if (nperf > max_levels) nperf = max_levels;
        for (i = 0; i < nperf; i++) {
            snprintf(key, sizeof(key), "hw.perflevel%d.name", i);
            length = (size_t)level_len;
            if (level_len > 0 && sysctlbyname(key, &level_names[i * level_len], &length, NULL, 0) != 0)
                level_names[i * level_len] = '\0';
            snprintf(key, sizeof(key), "hw.perflevel%d.physicalcpu", i);
            length = sizeof(value);
            if (sysctlbyname(key, &value, &length, NULL, 0) == 0) level_cores[i] = value;
        }
        *nlevels = nperf;
        if (model_len > 0) model[model_len - 1] = '\0';
        for (i = 0; i < nperf; i++) if (level_len > 0) level_names[i * level_len + level_len - 1] = '\0';
    }
#elif defined(__linux__)
    {
        FILE  *stream;
        char   line[512], *colon, *value;
        int    phys = -1, core = -1, npairs = 0, j, seen;
        int    *pkg = NULL, *cid = NULL;
        long   online = sysconf(_SC_NPROCESSORS_ONLN);
        size_t n;
        if (online > 0) *nlogical = (int)online;
        stream = fopen("/proc/cpuinfo", "r");
        if (stream == NULL) return;
        pkg = (int *)malloc(SIMPLE_CPU_MAX_PAIRS * sizeof(int));
        cid = (int *)malloc(SIMPLE_CPU_MAX_PAIRS * sizeof(int));
        if (pkg == NULL || cid == NULL) {
            free(pkg);
            free(cid);
            fclose(stream);
            return;
        }
        while (fgets(line, sizeof(line), stream) != NULL) {
            colon = strchr(line, ':');
            if (colon == NULL) {
                /* a blank line ends one processor's record */
                if (phys >= 0 && core >= 0 && npairs < SIMPLE_CPU_MAX_PAIRS) {
                    seen = 0;
                    for (j = 0; j < npairs; j++) if (pkg[j] == phys && cid[j] == core) { seen = 1; break; }
                    if (!seen) { pkg[npairs] = phys; cid[npairs] = core; npairs++; }
                }
                phys = core = -1;
                continue;
            }
            value = colon + 1;
            while (*value == ' ' || *value == '\t') value++;
            n = strlen(value);
            while (n > 0 && (value[n - 1] == '\n' || value[n - 1] == ' ')) value[--n] = '\0';
            if (model_len > 0 && model[0] == '\0' &&
                (strncmp(line, "model name", 10) == 0 || strncmp(line, "Model", 5) == 0 ||
                 strncmp(line, "Hardware", 8) == 0)) {
                strncpy(model, value, (size_t)model_len - 1);
                model[model_len - 1] = '\0';
            } else if (strncmp(line, "physical id", 11) == 0) {
                phys = atoi(value);
            } else if (strncmp(line, "core id", 7) == 0) {
                core = atoi(value);
            }
        }
        if (phys >= 0 && core >= 0 && npairs < SIMPLE_CPU_MAX_PAIRS) {
            seen = 0;
            for (j = 0; j < npairs; j++) if (pkg[j] == phys && cid[j] == core) { seen = 1; break; }
            if (!seen) { pkg[npairs] = phys; cid[npairs] = core; npairs++; }
        }
        fclose(stream);
        if (npairs > 0) {
            *nphysical = npairs;
            *npackages = 0;
            for (i = 0; i < npairs; i++) {
                seen = 0;
                for (j = 0; j < i; j++) if (pkg[j] == pkg[i]) { seen = 1; break; }
                if (!seen) (*npackages)++;
            }
        }
        free(pkg);
        free(cid);
    }
#endif
}

/* ---- Read-only particle stack I/O without Fortran units ------------------------------------
 * Policy: AI_notes/policies/particle_read_path_policy.md. Opens,
 * positioned reads and closes on plain descriptors, safe to call from many threads at once; a
 * prefetcher thread serves positioned reads into caller-owned buffers. Failures return -errno. */

/* Test hooks: at most fault_chunk bytes per pread call (0 = no limit), an EINTR every fault_eintr
 * calls (0 = never), and advice reported unsupported. Set by the unit tests only. */
static int64_t simple_io_fault_chunk = 0;
static int     simple_io_fault_eintr = 0;
static int     simple_io_fault_noadvice = 0;
static int     simple_io_fault_calls = 0;

void simple_io_set_faults(int64_t max_chunk, int eintr_every, int no_advice)
{
    simple_io_fault_chunk    = max_chunk > 0 ? max_chunk : 0;
    simple_io_fault_eintr    = eintr_every > 0 ? eintr_every : 0;
    simple_io_fault_noadvice = no_advice;
    simple_io_fault_calls    = 0;
}

int simple_ro_open(const char *path, int len)
{
    char *cpath = F90to_cstring((char *)path, len);
    int fd;
    if (cpath == NULL) return -ENOMEM;
    do {
        fd = open(cpath, O_RDONLY | O_CLOEXEC);
    } while (fd < 0 && errno == EINTR);
    free(cpath);
    return fd < 0 ? -errno : fd;
}

int simple_ro_close(int fd)
{
    /* a close interrupted by a signal has still released the descriptor on Linux: never retry */
    return close(fd) != 0 && errno != EINTR ? -errno : 0;
}

/* All of [off, off+n) into buf: short reads are continued and EINTR retried. Returns the bytes read,
 * fewer than n only at end of file, or -errno. */
int64_t simple_pread_full(int fd, void *buf, int64_t n, int64_t off)
{
    int64_t done = 0;
    while (done < n) {
        size_t want = (size_t)(n - done);
        ssize_t got;
        if (simple_io_fault_chunk > 0 && (int64_t)want > simple_io_fault_chunk) want = (size_t)simple_io_fault_chunk;
        if (simple_io_fault_eintr > 0 &&
            __atomic_add_fetch(&simple_io_fault_calls, 1, __ATOMIC_RELAXED) % simple_io_fault_eintr == 0) {
            errno = EINTR;
            got = -1;
        } else {
            got = pread(fd, (char *)buf + done, want, (off_t)(off + done));
        }
        if (got < 0) {
            if (errno == EINTR) continue;
            return -errno;
        }
        if (got == 0) break; /* end of file */
        done += got;
    }
    return done;
}

/* Readahead hint for [off, off+len): 0 when given, 1 where the platform has no such advice, -errno */
int simple_fadvise_willneed(int fd, int64_t off, int64_t len)
{
    if (simple_io_fault_noadvice) return 1;
#if defined(__linux__)
    int rc = posix_fadvise(fd, (off_t)off, (off_t)len, POSIX_FADV_WILLNEED);
    return rc == 0 ? 0 : -rc;
#else
    (void)fd; (void)off; (void)len;
    return 1;
#endif
}

/* Descriptors open in this process (entries of /proc/self/fd on Linux, /dev/fd on macOS, its own
 * listing descriptor excluded), -1 where that is not available */
int simple_open_fd_count(void)
{
#if defined(__linux__) || defined(__APPLE__)
#if defined(__linux__)
    DIR *d = opendir("/proc/self/fd");
#else
    DIR *d = opendir("/dev/fd");
#endif
    struct dirent *e;
    int n = 0;
    if (d == NULL) return -1;
    while ((e = readdir(d)) != NULL) {
        if (e->d_name[0] != '.') n++;
    }
    closedir(d);
    return n - 1;
#else
    return -1;
#endif
}

/* Soft limit on open descriptors (the unit tests' descriptor-exhaustion child); 0 or -errno */
int simple_set_open_files_limit(int nmax)
{
    struct rlimit rl;
    if (getrlimit(RLIMIT_NOFILE, &rl) != 0) return -errno;
    rl.rlim_cur = (rlim_t)nmax;
    return setrlimit(RLIMIT_NOFILE, &rl) == 0 ? 0 : -errno;
}

/* Fortran callbacks need more than the default stack on Darwin and on Linux
 * with an unlimited stack. In the latter case glibc can report the entire
 * address range below the main thread's stack as its size. */
enum { FORTRAN_STACK_DEFAULT = 8 * 1024 * 1024, FORTRAN_STACK_MAX = 64 * 1024 * 1024 };

static size_t fortran_stack_size(void)
{
    struct rlimit limit;
    if (getrlimit(RLIMIT_STACK, &limit) != 0 || limit.rlim_cur == RLIM_INFINITY ||
        limit.rlim_cur > FORTRAN_STACK_MAX) return FORTRAN_STACK_DEFAULT;
    size_t size;
#ifdef __APPLE__
    size = pthread_get_stacksize_np(pthread_self());
#else
    pthread_attr_t caller;
    int err = pthread_getattr_np(pthread_self(), &caller);
    if (err) return FORTRAN_STACK_DEFAULT;
    err = pthread_attr_getstacksize(&caller, &size);
    pthread_attr_destroy(&caller);
    if (err) return FORTRAN_STACK_DEFAULT;
#endif
    return size >= FORTRAN_STACK_DEFAULT && size <= FORTRAN_STACK_MAX ? size : FORTRAN_STACK_DEFAULT;
}

static int start_fortran_thread(pthread_t *id, void *(*run)(void *), void *arg)
{
    pthread_attr_t attr;
    size_t size = fortran_stack_size();
    int rc = pthread_attr_init(&attr);
    if (rc) return rc;
    for (;;) {
        rc = pthread_attr_setstacksize(&attr, size);
        if (!rc) rc = pthread_create(id, &attr, run, arg);
        if (!rc || size == FORTRAN_STACK_DEFAULT) break;
        size = FORTRAN_STACK_DEFAULT;
    }
    pthread_attr_destroy(&attr);
    return rc;
}

#ifdef __APPLE__
int simple_run_thread_pair(void *(*work)(void *), void *first, void *second)
{
    pthread_t worker;
    int rc = start_fortran_thread(&worker, work, second);
    if (rc != 0) return rc;
    work(first);
    return pthread_join(worker, NULL);
}
#endif

/* The prefetcher: one thread serving positioned reads in submission order into the window buffer it
 * owns. A job reads [off, off+n) of fd into dst; the caller keeps fd open until the job is done. */
typedef struct {
    int     fd;
    int64_t off, n;
    void   *dst;
    int64_t result;
    int     done;
} simple_prefetch_job;

typedef struct {
    pthread_t            thread;
    pthread_mutex_t      mutex;
    pthread_cond_t       cond;
    simple_prefetch_job *jobs;
    int                  njobs, cap, next, stop;
    void                *window;
    int64_t              window_bytes;
} simple_prefetcher;

static void *simple_prefetch_main(void *arg)
{
    simple_prefetcher *p = (simple_prefetcher *)arg;
    pthread_mutex_lock(&p->mutex);
    for (;;) {
        while (p->next >= p->njobs && !p->stop) pthread_cond_wait(&p->cond, &p->mutex);
        if (p->next >= p->njobs && p->stop) break;
        {
            int i = p->next++;
            simple_prefetch_job job = p->jobs[i];
            int64_t r;
            pthread_mutex_unlock(&p->mutex);
            r = simple_pread_full(job.fd, job.dst, job.n, job.off);
            pthread_mutex_lock(&p->mutex);
            p->jobs[i].result = r;
            p->jobs[i].done   = 1;
            pthread_cond_broadcast(&p->cond);
        }
    }
    pthread_mutex_unlock(&p->mutex);
    return NULL;
}

void *simple_prefetch_new(void)
{
    simple_prefetcher *p = (simple_prefetcher *)calloc(1, sizeof(simple_prefetcher));
    int created = 0;
    if (p == NULL) return NULL;
    if (pthread_mutex_init(&p->mutex, NULL) != 0) {
        free(p);
        return NULL;
    }
    if (pthread_cond_init(&p->cond, NULL) != 0) {
        pthread_mutex_destroy(&p->mutex);
        free(p);
        return NULL;
    }
#if defined(__linux__)
    {
        /* free of the creating thread's binding: an OpenMP master bound to one core would otherwise
         * share it with the producer */
        pthread_attr_t attr;
        cpu_set_t      cpus;
        long           ncpu = sysconf(_SC_NPROCESSORS_ONLN), c;
        CPU_ZERO(&cpus);
        for (c = 0; c < ncpu && c < CPU_SETSIZE; c++) CPU_SET((int)c, &cpus);
        if (pthread_attr_init(&attr) == 0) {
            if (pthread_attr_setaffinity_np(&attr, sizeof(cpus), &cpus) == 0)
                created = pthread_create(&p->thread, &attr, simple_prefetch_main, p) == 0;
            pthread_attr_destroy(&attr);
        }
    }
#endif
    if (!created && pthread_create(&p->thread, NULL, simple_prefetch_main, p) != 0) {
        pthread_cond_destroy(&p->cond);
        pthread_mutex_destroy(&p->mutex);
        free(p);
        return NULL;
    }
    return p;
}

/* The window buffer, at least nbytes long; call only with no job pending (after a drain). NULL when
 * it cannot be allocated. */
void *simple_prefetch_window(void *h, int64_t nbytes)
{
    simple_prefetcher *p = (simple_prefetcher *)h;
    if (nbytes > p->window_bytes) {
        free(p->window);
        p->window       = malloc((size_t)nbytes);
        p->window_bytes = p->window != NULL ? nbytes : 0;
    }
    return p->window;
}

/* Queues one read; returns its job id, or -ENOMEM */
int simple_prefetch_submit(void *h, int fd, int64_t off, int64_t n, void *dst)
{
    simple_prefetcher *p = (simple_prefetcher *)h;
    int id;
    pthread_mutex_lock(&p->mutex);
    if (p->njobs == p->cap) {
        int cap = p->cap > 0 ? 2 * p->cap : 64;
        simple_prefetch_job *jobs = (simple_prefetch_job *)realloc(p->jobs, (size_t)cap * sizeof(simple_prefetch_job));
        if (jobs == NULL) {
            pthread_mutex_unlock(&p->mutex);
            return -ENOMEM;
        }
        p->jobs = jobs;
        p->cap  = cap;
    }
    id = p->njobs++;
    p->jobs[id].fd = fd; p->jobs[id].off = off; p->jobs[id].n = n; p->jobs[id].dst = dst;
    p->jobs[id].result = 0; p->jobs[id].done = 0;
    pthread_cond_broadcast(&p->cond);
    pthread_mutex_unlock(&p->mutex);
    return id;
}

/* Blocks until job id is done; returns its pread result (bytes read or -errno) */
int64_t simple_prefetch_wait(void *h, int id)
{
    simple_prefetcher *p = (simple_prefetcher *)h;
    int64_t r;
    pthread_mutex_lock(&p->mutex);
    if (id < 0 || id >= p->njobs) {
        pthread_mutex_unlock(&p->mutex);
        return -EINVAL;
    }
    while (!p->jobs[id].done) pthread_cond_wait(&p->cond, &p->mutex);
    r = p->jobs[id].result;
    pthread_mutex_unlock(&p->mutex);
    return r;
}

/* Waits for every queued job and forgets them, so the buffers and descriptors may be reused */
void simple_prefetch_drain(void *h)
{
    simple_prefetcher *p = (simple_prefetcher *)h;
    pthread_mutex_lock(&p->mutex);
    while (p->next < p->njobs || (p->njobs > 0 && !p->jobs[p->njobs - 1].done)) pthread_cond_wait(&p->cond, &p->mutex);
    p->njobs = 0;
    p->next  = 0;
    pthread_mutex_unlock(&p->mutex);
}

void simple_prefetch_free(void *h)
{
    simple_prefetcher *p = (simple_prefetcher *)h;
    if (p == NULL) return;
    simple_prefetch_drain(h);
    pthread_mutex_lock(&p->mutex);
    p->stop = 1;
    pthread_cond_broadcast(&p->cond);
    pthread_mutex_unlock(&p->mutex);
    pthread_join(p->thread, NULL);
    pthread_cond_destroy(&p->cond);
    pthread_mutex_destroy(&p->mutex);
    free(p->jobs);
    free(p->window);
    free(p);
}

/* Is the block device backing PATH a spinning disk?  Returns 1 for rotational,
 * 0 for solid state and -1 when the question cannot be answered -- which covers
 * macOS, network and distributed filesystems, and device-mapper stacks
 * whose st_dev has no /sys/dev/block entry.  Callers must treat -1 as unknown
 * rather than as either answer.  For a partition the queue/ directory belongs
 * to the parent disk, hence the second probe through "..". */
int simple_fs_is_rotational(char *path, int *len)
{
#if defined(__linux__)
    struct stat sbuf;
    char syspath[256];
    char *cpath;
    FILE *stream;
    int value, scanned, probe;

    cpath = F90to_cstring(path, *len);
    if(cpath == NULL) return -1;
    if(stat(cpath, &sbuf) != 0) {
        free(cpath);
        return -1;
    }
    free(cpath);
    for(probe = 0; probe < 2; probe++) {
        if(probe == 0) {
            snprintf(syspath, sizeof(syspath), "/sys/dev/block/%u:%u/queue/rotational",
                     major(sbuf.st_dev), minor(sbuf.st_dev));
        } else {
            /* partition: queue/ lives on the parent whole-disk node */
            snprintf(syspath, sizeof(syspath), "/sys/dev/block/%u:%u/../queue/rotational",
                     major(sbuf.st_dev), minor(sbuf.st_dev));
        }
        stream = fopen(syspath, "r");
        if(stream == NULL) continue;
        scanned = fscanf(stream, "%d", &value);
        fclose(stream);
        if(scanned == 1) return value != 0 ? 1 : 0;
    }
    return -1;
#else
    (void)path;
    (void)len;
    return -1;
#endif
}

/* Bytes available to an unprivileged writer on the filesystem holding PATH
 * (f_bavail, not f_bfree, so the root reserve is excluded).  Returns -1 when
 * the question cannot be answered; callers must treat that as unknown rather
 * than as zero. */
long long simple_fs_avail_bytes(char *path, int *len)
{
    struct statvfs vbuf;
    char *cpath;
    long long avail;

    cpath = F90to_cstring(path, *len);
    if(cpath == NULL) return -1LL;
    if(statvfs(cpath, &vbuf) != 0) {
        free(cpath);
        return -1LL;
    }
    free(cpath);
    avail = (long long)vbuf.f_bavail * (long long)vbuf.f_frsize;
    if(avail < 0) return -1LL;
    return avail;
}

#ifdef __linux__
/* Map the unified hierarchy path into this process's mount namespace. */
static void unescape_mount_path(char *path)
{
    char *out = path;
    while (*path) {
        if (*path == '\\' && path[1] >= '0' && path[1] <= '7' &&
            path[2] >= '0' && path[2] <= '7' && path[3] >= '0' && path[3] <= '7') {
            *out++ = (char)((path[1]-'0')*64 + (path[2]-'0')*8 + path[3]-'0');
            path += 4;
        } else *out++ = *path++;
    }
    *out = '\0';
}

static int read_cgroup_bytes(int dirfd, const char *name, int64_t *value)
{
    char token[64], *end;
    int fd = openat(dirfd, name, O_RDONLY | O_CLOEXEC);
    if (fd < 0) return errno;
    ssize_t n = read(fd, token, sizeof(token)-1);
    close(fd);
    if (n <= 0) return EIO;
    token[n] = '\0';
    if (!strcmp(token, "max\n")) {
        *value = INT64_MAX;
        return 0;
    }
    errno = 0;
    long long bytes = strtoll(token, &end, 10);
    if (errno || end == token || strcmp(end,"\n") || bytes < 0) return EINVAL;
    *value = bytes;
    return 0;
}

/* A negative result is unreadable; INT64_MAX means no visible finite limit. */
static int64_t cgroup_tree_headroom(char *dir, size_t mount_len)
{
    int64_t least = INT64_MAX;
    for (;;) {
        int fd = open(dir, O_RDONLY | O_DIRECTORY | O_CLOEXEC);
        if (fd < 0) return -1;
        int64_t limit, used;
        int rc = read_cgroup_bytes(fd, "memory.max", &limit);
        if (rc != 0 && rc != ENOENT) { close(fd); return -1; }
        if (rc == 0 && limit != INT64_MAX) {
            if (read_cgroup_bytes(fd, "memory.current", &used) != 0) { close(fd); return -1; }
            int64_t left = limit > used ? limit - used : 0;
            if (left < least) least = left;
        }
        close(fd);
        if (strlen(dir) <= mount_len) return least;
        char *slash = strrchr(dir, '/');
        if (!slash) return -1;
        dir[slash == dir ? 1 : (size_t)(slash-dir)] = '\0';
    }
}

static int64_t cgroup_headroom(const char **kind)
{
    *kind = "missing";
    FILE *file = fopen("/proc/self/cgroup", "r");
    if (!file) return -1;
    size_t cap = 0;
    char *line = NULL, *group = NULL;
    int64_t result = INT64_MAX;
    while (getline(&line, &cap, file) >= 0) {
        if (strncmp(line, "0::/", 4) == 0) {
            line[strcspn(line, "\n")] = '\0';
            group = strdup(line + 3);
            result = -1;
            break;
        }
    }
    if (ferror(file)) result = -1;
    fclose(file);
    if (group && !strstr(group, "/../") && (file = fopen("/proc/self/mountinfo", "r"))) {
        while (getline(&line, &cap, file) >= 0) {
            if (!strstr(line, " - cgroup2 ")) continue;
            char *save = NULL;
            strtok_r(line, " ", &save);   /* mount id, parent id, major:minor */
            strtok_r(NULL, " ", &save);
            strtok_r(NULL, " ", &save);
            char *root = strtok_r(NULL, " ", &save);
            char *mount = strtok_r(NULL, " ", &save);
            if (!root || !mount) continue;
            unescape_mount_path(root);
            unescape_mount_path(mount);
            size_t len = strcmp(root, "/") ? strlen(root) : 0;
            if (strncmp(root, group, len) || (group[len] && group[len] != '/')) continue;
            char dir[PATH_MAX];
            const char *suffix = group + len;
            if (!strcmp(suffix,"/")) suffix = "";
            int n = snprintf(dir, sizeof(dir), "%s%s", mount, suffix);
            if (n < 0 || (size_t)n >= sizeof(dir)) continue;
            int64_t left = cgroup_tree_headroom(dir, strlen(mount));
            if (left >= 0 && (result < 0 || left < result)) result = left;
        }
        fclose(file);
    }
    if (result >= 0) *kind = !group ? "no_v2" : (result == INT64_MAX ? "unlimited" : "finite");
    free(group);
    free(line);
    return result;
}
#endif

#if defined(__APPLE__) && defined(RUSAGE_INFO_V4)
/* Exported by libSystem on systems that support interval footprint accounting. */
extern int proc_reset_footprint_interval(pid_t) __attribute__((weak_import));
#endif

/* A capture fixture must release the physical pages immediately at unmap. */
void *simple_capture_test_map(size_t bytes)
{
    long page = sysconf(_SC_PAGESIZE);
    if (page <= 0) return NULL;
    char *region = mmap(NULL, bytes, PROT_READ | PROT_WRITE, MAP_ANONYMOUS | MAP_PRIVATE, -1, 0);
    if (region == MAP_FAILED) return NULL;
    for (size_t i = 0; i < bytes; i += (size_t)page) region[i] = 1;
    return region;
}

/* Returned with the named marker, under the sampler lock. */
typedef struct {
    double elapsed;
    int64_t current_rss, peak_rss, footprint;
    int64_t lifetime, interval; /* lifetime and interval high-water marks of the kind below; -1 when unread */
    int kind;                   /* 0 missing, 1 footprint, 2 resident set */
} simple_memory_sample;

/* Process-wide periodic memory telemetry.  The sampler and its file I/O stay
 * entirely in C, apart from the Fortran runtime.  Named phase samples are
 * serialized through the same mutex. */
static const char monitor_csv_header[] =
    "run_id,elapsed_s,pid,program,phase,current_rss_bytes,peak_rss_bytes,current_rss_mib,peak_rss_mib,"
    "footprint_bytes,lifetime_footprint_hwm_bytes,interval_peak_bytes,interval_peak_kind,"
    "node_in_use_bytes,sampled_node_peak_bytes,cgroup_headroom_bytes,available_headroom_bytes,cgroup_kind\n";

typedef struct {
    pthread_mutex_t mutex;
    pthread_cond_t condition;
    pthread_t thread;
    FILE *stream;
    struct timespec start_time;
    int running;
    int stop_requested;
    int interval_seconds;
    int run_id;
    int process_id;
    int interval_valid;
    int64_t sampled_node_peak;
    char program[4096];
} simple_memory_monitor_state;

static simple_memory_monitor_state memory_monitor = {
    .mutex = PTHREAD_MUTEX_INITIALIZER,
    .condition = PTHREAD_COND_INITIALIZER
};

static void memory_monitor_copy_safe(char *output, size_t output_size,
                                     const char *input, int input_length)
{
    size_t i, count;
    if (output_size == 0) return;
    count = input_length > 0 ? (size_t)input_length : 0;
    if (count >= output_size) count = output_size - 1;
    for (i = 0; i < count; ++i) {
        char value = input[i];
        output[i] = (value == ',' || value == '"' || value == '\n' || value == '\r') ? '_' : value;
    }
    output[count] = '\0';
}

static double memory_monitor_elapsed(const struct timespec *timestamp)
{
    return (double)(timestamp->tv_sec - memory_monitor.start_time.tv_sec) +
           (double)(timestamp->tv_nsec - memory_monitor.start_time.tv_nsec) / 1000000000.0;
}

#ifdef __linux__
static int64_t monitor_rss_carry;
static int64_t bench_rss_carry = -1;

static int64_t linux_interval_rss(void)
{
    FILE *file = fopen("/proc/self/status", "r");
    if (!file) return -1;
    char line[256];
    long long kib;
    int64_t bytes = -1;
    while (fgets(line, sizeof(line), file)) {
        if (sscanf(line, "VmHWM: %lld kB", &kib) == 1) {
            bytes = kib * 1024;
            break;
        }
    }
    fclose(file);
    return bytes;
}

/* Both clients share one kernel counter. Preserve every open interval before resetting it. */
static int reset_rss_locked(void)
{
    int fd = open("/proc/self/clear_refs", O_WRONLY | O_CLOEXEC);
    if (fd < 0) return 0;
    int64_t interval = linux_interval_rss();
    int64_t lifetime = simple_peak_rss_bytes();
    int reset = 0;
    if (interval >= 0 && lifetime >= 0) {
        if (interval > lifetime) lifetime = interval;
        __atomic_store_n(&rss_peak_before_reset, lifetime, __ATOMIC_RELAXED);
        if (memory_monitor.interval_valid && monitor_rss_carry < interval) monitor_rss_carry = interval;
        if (bench_rss_carry >= 0 && bench_rss_carry < interval) bench_rss_carry = interval;
        reset = write(fd, "5", 1) == 1;
    }
    close(fd);
    return reset;
}
#endif

static void start_monitor_interval_locked(void)
{
    memory_monitor.interval_valid = 0;
#if defined(__APPLE__) && defined(RUSAGE_INFO_V4)
    memory_monitor.interval_valid = proc_reset_footprint_interval && proc_reset_footprint_interval(getpid()) == 0;
#elif defined(__linux__)
    memory_monitor.interval_valid = reset_rss_locked();
    monitor_rss_carry = 0;
#endif
}

/* An interval belongs to the two successive boundary markers. Periodic and live
 * samples observe it without resetting it. Unavailable counters stay at -1. */
static void monitor_process_memory(int64_t *footprint, int64_t *lifetime,
                                   int64_t *interval, const char **kind)
{
    *footprint = *lifetime = *interval = -1;
    *kind = "missing";
#ifdef __APPLE__
    task_vm_info_data_t info;
    mach_msg_type_number_t count = TASK_VM_INFO_COUNT;
    if (task_info(mach_task_self(), TASK_VM_INFO, (task_info_t)&info, &count) == KERN_SUCCESS) {
        if (count >= TASK_VM_INFO_REV1_COUNT) *footprint = info.phys_footprint;
        if (count >= TASK_VM_INFO_REV3_COUNT) *lifetime = info.ledger_phys_footprint_peak;
    }
#ifdef RUSAGE_INFO_V4
    struct rusage_info_v4 usage;
    if (memory_monitor.interval_valid && proc_pid_rusage(getpid(), RUSAGE_INFO_V4, (rusage_info_t*)&usage) == 0) {
        *interval = usage.ri_interval_max_phys_footprint;
        if (*interval < *footprint) *interval = *footprint;
        *kind = "interval_footprint_hwm";
    }
#endif
#elif defined(__linux__)
    if (memory_monitor.interval_valid) {
        *interval = linux_interval_rss();
        if (*interval >= 0) {
            if (monitor_rss_carry > *interval) *interval = monitor_rss_carry;
            *kind = "interval_rss_hwm";
        }
    }
#endif
}

static int memory_monitor_write_sample_locked(const char *phase, int phase_length,
                                              int boundary, int print_line, simple_memory_sample *sample)
{
    struct timespec timestamp;
    int64_t current_rss, peak_rss;
    double elapsed, current_mib, peak_mib;
    char safe_phase[4096];
    if (!memory_monitor.running || memory_monitor.stream == NULL) return -1;
    if (clock_gettime(CLOCK_MONOTONIC, &timestamp) != 0) return -2;
    current_rss = simple_current_rss_bytes();
    peak_rss = simple_peak_rss_bytes();
    if (current_rss < 0 || peak_rss < 0) return -3;
    elapsed = memory_monitor_elapsed(&timestamp);
    if (elapsed < 0.0) elapsed = 0.0;
    current_mib = (double)current_rss / 1048576.0;
    peak_mib = (double)peak_rss / 1048576.0;
    memory_monitor_copy_safe(safe_phase, sizeof(safe_phase), phase, phase_length);
    int64_t footprint, lifetime, interval;
    const char *kind;
    monitor_process_memory(&footprint, &lifetime, &interval, &kind);
    if (boundary) start_monitor_interval_locked();
    int64_t used = simple_node_mem_in_use_bytes();
    int64_t total = simple_node_mem_total_bytes();
    int64_t headroom = used >= 0 && total >= used ? total - used : -1;
    int64_t group = -1;
    const char *group_kind = "not_applicable";
#ifdef __linux__
    group = cgroup_headroom(&group_kind);
    if (group < 0 || group < headroom) headroom = group;
    if (group == INT64_MAX) group = -1;
#endif
    if (used > memory_monitor.sampled_node_peak) memory_monitor.sampled_node_peak = used;
    fprintf(memory_monitor.stream, "%d,%.3f,%d,%s,%s,%lld,%lld,%.3f,%.3f,%lld,%lld,%lld,%s,%lld,%lld,%lld,%lld,%s\n",
            memory_monitor.run_id, elapsed, memory_monitor.process_id, memory_monitor.program, safe_phase,
            (long long)current_rss, (long long)peak_rss, current_mib, peak_mib,
            (long long)footprint, (long long)lifetime, (long long)interval, kind,
            (long long)used, (long long)memory_monitor.sampled_node_peak, (long long)group, (long long)headroom, group_kind);
    fflush(memory_monitor.stream);
    if (print_line) {
        fprintf(stdout, ">>> MEMORY elapsed=%10.3f s pid=%d program=%s phase=%s current=%10.1f MiB peak=%10.1f MiB\n",
                elapsed, memory_monitor.process_id, memory_monitor.program,
                safe_phase, current_mib, peak_mib);
        fflush(stdout);
    }
    if (sample) {
        int code = !strcmp(kind, "interval_footprint_hwm") ? 1 : (!strcmp(kind, "interval_rss_hwm") ? 2 : 0);
        *sample = (simple_memory_sample){elapsed, current_rss, peak_rss, footprint,
                                         lifetime >= 0 ? lifetime : peak_rss, interval, code};
    }
    return 0;
}

static void *memory_monitor_sampler(void *unused)
{
    (void)unused;
    pthread_mutex_lock(&memory_monitor.mutex);
    while (!memory_monitor.stop_requested) {
        struct timespec deadline;
        int wait_status;
        if (clock_gettime(CLOCK_REALTIME, &deadline) != 0) break;
        deadline.tv_sec += memory_monitor.interval_seconds;
        wait_status = 0;
        while (!memory_monitor.stop_requested && wait_status == 0)
            wait_status = pthread_cond_timedwait(&memory_monitor.condition,
                                                &memory_monitor.mutex, &deadline);
        if (!memory_monitor.stop_requested && wait_status == ETIMEDOUT)
            memory_monitor_write_sample_locked("periodic", 8, 0, 1, NULL);
    }
    pthread_mutex_unlock(&memory_monitor.mutex);
    return NULL;
}

/* fork() copies the monitor's state but not its sampler thread, so a child
 * stopping the inherited monitor would join a thread it does not have.  These
 * handlers make the child forget the parent's monitor; a child may then start
 * its own.  Holding the mutex across the fork means no sample is half written
 * and the child's copy of the mutex is not left locked by the sampler. */
static pthread_once_t memory_monitor_atfork_once = PTHREAD_ONCE_INIT;

static void memory_monitor_atfork_prepare(void)
{
    pthread_mutex_lock(&memory_monitor.mutex);
}

static void memory_monitor_atfork_parent(void)
{
    pthread_mutex_unlock(&memory_monitor.mutex);
}

static void memory_monitor_atfork_child(void)
{
#ifdef __linux__
    __atomic_store_n(&rss_peak_before_reset, 0, __ATOMIC_RELAXED);
    bench_rss_carry = -1;
    monitor_rss_carry = 0;
    memory_monitor.interval_valid = 0;
#endif
    /* every sample is flushed, so this drops only the child's copy of the descriptor */
    if (memory_monitor.stream != NULL) fclose(memory_monitor.stream);
    memory_monitor.stream         = NULL;
    memory_monitor.running        = 0;
    memory_monitor.stop_requested = 0;
    /* the copied condition still counts the parent's sampler as a waiter */
    pthread_cond_init(&memory_monitor.condition, NULL);
    pthread_mutex_unlock(&memory_monitor.mutex);
}

static void memory_monitor_register_atfork(void)
{
    pthread_atfork(memory_monitor_atfork_prepare, memory_monitor_atfork_parent,
                   memory_monitor_atfork_child);
}

/* An independent benchmark can span any number of monitor boundaries. */
void simple_begin_rss_benchmark(void)
{
#ifdef __linux__
    pthread_once(&memory_monitor_atfork_once, memory_monitor_register_atfork);
    pthread_mutex_lock(&memory_monitor.mutex);
    bench_rss_carry = reset_rss_locked() ? 0 : -1;
    pthread_mutex_unlock(&memory_monitor.mutex);
#endif
}

int64_t simple_end_rss_benchmark(void)
{
    int64_t peak = -1;
#ifdef __linux__
    pthread_mutex_lock(&memory_monitor.mutex);
    if (bench_rss_carry >= 0) {
        peak = linux_interval_rss();
        if (peak >= 0 && bench_rss_carry > peak) peak = bench_rss_carry;
        bench_rss_carry = -1;
    }
    pthread_mutex_unlock(&memory_monitor.mutex);
#endif
    return peak;
}

int simple_memory_monitor_start_c(const char *filename, int filename_length,
                                  const char *program, int program_length,
                                  int interval_seconds, int run_id)
{
    char filename_buffer[4096];
    int file_is_empty, thread_status;
    memory_monitor_copy_safe(filename_buffer, sizeof(filename_buffer), filename, filename_length);
    pthread_once(&memory_monitor_atfork_once, memory_monitor_register_atfork);
    pthread_mutex_lock(&memory_monitor.mutex);
    if (memory_monitor.running) {
        pthread_mutex_unlock(&memory_monitor.mutex);
        return -2;
    }
    memory_monitor.stream = fopen(filename_buffer, "a+");
    if (memory_monitor.stream == NULL) {
        pthread_mutex_unlock(&memory_monitor.mutex);
        return -3;
    }
    rewind(memory_monitor.stream);
    char existing_header[sizeof(monitor_csv_header)];
    file_is_empty = !fgets(existing_header, sizeof(existing_header), memory_monitor.stream);
    if (ferror(memory_monitor.stream) || (!file_is_empty && strcmp(existing_header, monitor_csv_header))) {
        fclose(memory_monitor.stream);
        memory_monitor.stream = NULL;
        pthread_mutex_unlock(&memory_monitor.mutex);
        return -6;
    }
    fseek(memory_monitor.stream, 0, SEEK_END);
    memory_monitor_copy_safe(memory_monitor.program, sizeof(memory_monitor.program), program, program_length);
    memory_monitor.interval_seconds = interval_seconds > 0 ? interval_seconds : 1;
    memory_monitor.interval_valid = 0;
    memory_monitor.sampled_node_peak = -1;
    memory_monitor.run_id = run_id;
    memory_monitor.process_id = (int)getpid();
    memory_monitor.stop_requested = 0;
    if (clock_gettime(CLOCK_MONOTONIC, &memory_monitor.start_time) != 0) {
        fclose(memory_monitor.stream);
        memory_monitor.stream = NULL;
        pthread_mutex_unlock(&memory_monitor.mutex);
        return -4;
    }
    if (file_is_empty) {
        fputs(monitor_csv_header, memory_monitor.stream);
        fflush(memory_monitor.stream);
    }
    memory_monitor.running = 1;
    thread_status = pthread_create(&memory_monitor.thread, NULL, memory_monitor_sampler, NULL);
    if (thread_status != 0) {
        memory_monitor.running = 0;
        fclose(memory_monitor.stream);
        memory_monitor.stream = NULL;
        pthread_mutex_unlock(&memory_monitor.mutex);
        return -5;
    }
    start_monitor_interval_locked();
    pthread_mutex_unlock(&memory_monitor.mutex);
    return 0;
}

int simple_memory_monitor_report_c(const char *phase, int phase_length, int boundary,
                                   simple_memory_sample *sample)
{
    int status;
    pthread_mutex_lock(&memory_monitor.mutex);
    status = memory_monitor_write_sample_locked(phase, phase_length, boundary, 0, sample);
    pthread_mutex_unlock(&memory_monitor.mutex);
    return status;
}

int simple_memory_monitor_stop_c(simple_memory_sample *sample)
{
    int status;
    pthread_mutex_lock(&memory_monitor.mutex);
    if (!memory_monitor.running) {
        pthread_mutex_unlock(&memory_monitor.mutex);
        return -1;
    }
    memory_monitor.stop_requested = 1;
    pthread_cond_signal(&memory_monitor.condition);
    pthread_mutex_unlock(&memory_monitor.mutex);
    pthread_join(memory_monitor.thread, NULL);
    pthread_mutex_lock(&memory_monitor.mutex);
    status = memory_monitor_write_sample_locked("finish", 6, 0, 0, sample);
    fclose(memory_monitor.stream);
    memory_monitor.stream = NULL;
    memory_monitor.running = 0;
    memory_monitor.interval_valid = 0;
    pthread_mutex_unlock(&memory_monitor.mutex);
    return status;
}

int unlink_cb(const char *fpath, const struct stat *sb, int typeflag, struct FTW *ftwbuf)
{
    int rv = remove(fpath);
    if(rv)
        perror(fpath);
    return rv;
}

/* Empty the directory open as dfd (the descriptor is consumed) and remove its entries one by one, stopping at the
 * first failure. The walk goes through directory descriptors: each child directory is opened relative to its parent
 * with O_NOFOLLOW before it is read, so a directory swapped for a symbolic link after it was listed is never followed;
 * such a link, like any other non-directory, is unlinked itself. */
static int remove_directory_fd(int dfd, int *count)
{
    DIR *d = fdopendir(dfd);
    if(!d) {
        close(dfd);
        return -1;
    }
    struct dirent *p;
    int r = 0;
    while(!r && (p = readdir(d))) {
        /* Skip the names "." and ".." as we don't want to recurse on them. */
        if(!strcmp(p->d_name, ".") || !strcmp(p->d_name, ".."))
            continue;
        int cfd = openat(dirfd(d), p->d_name, O_RDONLY | O_DIRECTORY | O_NOFOLLOW | O_CLOEXEC);
        if(cfd >= 0) {
            r = remove_directory_fd(cfd, count);
            if(!r) {
                r = unlinkat(dirfd(d), p->d_name, AT_REMOVEDIR);
                *count = *count + 1;
            }
        } else if(errno == ENOTDIR || errno == ELOOP) {
            /* a file or a symbolic link (also one swapped in for a directory): removed itself, never followed */
            r = unlinkat(dirfd(d), p->d_name, 0);
            *count = *count + 1;
        } else {
            r = -1;
        }
    }
    closedir(d);
    return r;
}

int remove_directory_recursive(char *path, int *len, int*count)
{
    char *cpath = F90to_cstring(path, *len);
    if(!cpath) return -1;
    size_t path_len = strlen(cpath);
    /* Trailing slashes must not make the open follow a root-directory symlink. */
    while(path_len > 1 && cpath[path_len - 1] == '/')
        cpath[--path_len] = '\0';
    /* O_NOFOLLOW: a root that is (or becomes) a symbolic link is never opened as a directory */
    int dfd = open(cpath, O_RDONLY | O_DIRECTORY | O_NOFOLLOW | O_CLOEXEC);
    int r = -1;
    if(dfd < 0) {
        struct stat root_stat;
        if(errno == ENOENT) {
            /* A missing root is a successful no-op, also without a Fortran existence precheck. */
            r = 0;
        } else if((errno == ENOTDIR || errno == ELOOP) && !lstat(cpath, &root_stat) && S_ISLNK(root_stat.st_mode)) {
            r = unlink(cpath);
            if(!r) *count = *count + 1;
        }
        free(cpath);
        return r;
    }
    r = remove_directory_fd(dfd, count);
    if(!r) {
        /* rmdir does not follow a symbolic link either: a root swapped for one now fails here */
        r = rmdir(cpath);
        *count = *count + 1;
    }
    free(cpath);
    return r;
}

int remove_directory(char *path, int *len, int*count)
{
    *count = 0;
    return remove_directory_recursive(path, len, count);
}

int touch(char* path, int*len)
{
    char *cpath = F90to_cstring(path, *len);
    if (!cpath) return -1;
    int fd = open(cpath, O_RDWR | O_CREAT, 0777);
    free(cpath);
    if (fd < 0) return -1;
    return close(fd);
}

// POSIX regular expression
int regexp_match(char* srcstr,  int*srclen, char* regexString , int*rgxlen)
{
  printf("Regexp_match:\nsrcstr:%s\nregex:%s\n", srcstr, regexString);
  regex_t regex;
  int reti;
  char msgbuf[100];
  char*rgxstr = F90to_cstring(regexString, *rgxlen);
  /* Compile regular expression */
  reti = regcomp(&regex, rgxstr, REG_EXTENDED|REG_ICASE|REG_NOSUB);
  if (reti) {
    fprintf(stderr, "Could not compile regex\n");
    free(rgxstr);
    return -1;
  }

  char*instr = F90to_cstring(srcstr, *srclen);
  /* Execute regular expression */
  reti = regexec(&regex, instr, 0, NULL, 0);
  if (!reti) {
    puts("Match");
  }
  else if (reti == REG_NOMATCH) {
    puts("No match");
  }
  else {
    regerror(reti, &regex, msgbuf, sizeof(msgbuf));
    fprintf(stderr, "Regex match failed: %s\n", msgbuf);
    free(rgxstr);
    free(instr);
    return -1;
  }
  /* Free memory allocated to the pattern buffer by regcomp() */
  regfree(&regex);
  free(rgxstr);
  free(instr);
  return reti;
}

/* The process's physical memory now: the macOS footprint, the resident set elsewhere; -1 when unknown. */
int64_t simple_current_footprint_bytes(void)
{
#ifdef __APPLE__
    task_vm_info_data_t info;
    mach_msg_type_number_t count = TASK_VM_INFO_COUNT;
    if (task_info(mach_task_self(), TASK_VM_INFO, (task_info_t)&info, &count) != KERN_SUCCESS) return -1;
    if (count < TASK_VM_INFO_REV1_COUNT) return -1;
    return (int64_t)info.phys_footprint;
#else
    return simple_current_rss_bytes();
#endif
}

/* The least headroom under the process's finite cgroup v2 limits (bytes), -1 without one. kind: 0 not
 * applicable (not Linux), 1 no cgroup v2, 2 no finite limit, 3 finite, 4 the reading failed. */
int64_t simple_cgroup_headroom_bytes(int *kind)
{
#ifdef __linux__
    const char *name;
    int64_t left = cgroup_headroom(&name);
    if (!strcmp(name, "no_v2")) *kind = 1;
    else if (!strcmp(name, "unlimited")) *kind = 2;
    else if (!strcmp(name, "finite")) *kind = 3;
    else *kind = 4;
    return *kind == 3 ? left : -1;
#else
    *kind = 0;
    return -1;
#endif
}

/* The CPUs this process may run on (which = 0), or those any of its threads may (which = 1), in increasing
 * order (at most maxn written); returns their count, or minus ENOSYS where the platform has no affinity mask
 * (macOS). */
int simple_allowed_cpus(int which, int *cpus, int maxn)
{
#ifdef __linux__
    cpu_set_t set;
    int       i, n = 0;
    CPU_ZERO(&set);
    if (which == 0) {
        if (sched_getaffinity(0, sizeof(set), &set) != 0) return -errno;
    } else {
        DIR *dir = opendir("/proc/self/task");
        struct dirent *e;
        if (!dir) return -errno;
        while ((e = readdir(dir)) != NULL) {
            if (e->d_name[0] == '.') continue;
            pid_t tid = (pid_t)atoi(e->d_name);
            cpu_set_t one;
            CPU_ZERO(&one);
            if (sched_getaffinity(tid, sizeof(one), &one) != 0) continue;
            CPU_OR(&set, &set, &one);
        }
        closedir(dir);
    }
    for (i = 0; i < CPU_SETSIZE; i++) {
        if (CPU_ISSET(i, &set)) {
            if (n < maxn) cpus[n] = i;
            n++;
        }
    }
    return n;
#else
    (void)which; (void)cpus; (void)maxn;
    return -ENOSYS;
#endif
}

/* ------------------------------------------------------------------------------------------------
 * Resident lanes of the local queue: pipes that close on exec, a lane started with its two pipe ends
 * as descriptors 3 and 4, writes that report a reader that is gone instead of raising SIGPIPE,
 * reaping, a monotonic clock, the lane's parent watchdog and the program's own path. Where the platform lacks a call the function returns minus ENOSYS.
 * ------------------------------------------------------------------------------------------------ */
#include <spawn.h>
#include <signal.h>
extern char **environ;
#if defined(__linux__)
#include <sched.h>
#endif
#ifdef __APPLE__
#include <mach-o/dyld.h>
#endif

/* A pipe whose two ends close on exec: fds[0] reads, fds[1] writes. 0 or minus errno. */
int simple_pipe_cloexec(int *fds)
{
#if defined(__linux__)
    if (pipe2(fds, O_CLOEXEC) != 0) return -errno;
    return 0;
#else
    int p[2], e;
    if (pipe(p) != 0) return -errno;
    if (fcntl(p[0], F_SETFD, FD_CLOEXEC) != 0 || fcntl(p[1], F_SETFD, FD_CLOEXEC) != 0) {
        e = errno;
        close(p[0]);
        close(p[1]);
        return -e;
    }
    fds[0] = p[0];
    fds[1] = p[1];
    return 0;
#endif
}

/* Sets (on != 0) or clears O_NONBLOCK on fd. 0 or minus errno. */
int simple_fd_set_nonblock(int fd, int on)
{
    int flags = fcntl(fd, F_GETFL, 0);
    if (flags < 0) return -errno;
    flags = on ? (flags | O_NONBLOCK) : (flags & ~O_NONBLOCK);
    if (fcntl(fd, F_SETFL, flags) != 0) return -errno;
    return 0;
}

/* Makes fd close on exec. 0 or minus errno. */
int simple_fd_set_cloexec(int fd)
{
    int flags = fcntl(fd, F_GETFD, 0);
    if (flags < 0) return -errno;
    if (fcntl(fd, F_SETFD, flags | FD_CLOEXEC) != 0) return -errno;
    return 0;
}

/* Both lane programs and worker scripts start with normal signal handling,
 * even under nohup. Only a script needs its own cancellation group. */
static int spawn_program(pid_t *pid, char **argv, posix_spawn_file_actions_t *actions, int own_group)
{
    posix_spawnattr_t attr;
    sigset_t defaults, none;
    int rc = posix_spawnattr_init(&attr);
    if (rc) return rc;
    sigemptyset(&defaults);
    sigaddset(&defaults, SIGINT);
    sigaddset(&defaults, SIGTERM);
    sigaddset(&defaults, SIGHUP);
    sigaddset(&defaults, SIGPIPE);
    sigemptyset(&none);
    rc = posix_spawnattr_setsigdefault(&attr, &defaults);
    if (!rc) rc = posix_spawnattr_setsigmask(&attr, &none);
    if (!rc && own_group) rc = posix_spawnattr_setpgroup(&attr, 0);
    if (!rc) rc = posix_spawnattr_setflags(&attr, POSIX_SPAWN_SETSIGDEF | POSIX_SPAWN_SETSIGMASK |
                                                    (own_group ? POSIX_SPAWN_SETPGROUP : 0));
    if (!rc) rc = posix_spawnp(pid, argv[0], actions, &attr, argv, environ);
    posix_spawnattr_destroy(&attr);
    return rc;
}

/* Starts the program of nargs NUL-separated arguments (args, args_len bytes; the first names the program,
 * looked up on PATH when it holds no slash) with fd_in and fd_out as its descriptors 3 and 4. Every other
 * descriptor that closes on exec stays behind; SIGINT, SIGTERM, SIGHUP and SIGPIPE start at their defaults
 * and no signal is blocked. Returns the child's pid, or minus errno (the program not started included). */
int simple_spawn_lane(const char *args, int args_len, int nargs, int fd_in, int fd_out)
{
    posix_spawn_file_actions_t actions;
    char                     **argv = NULL;
    char                      *buf  = NULL, *p;
    int                        tmp_in = -1, tmp_out = -1, rc = 0, i;
    pid_t                      pid = 0;
    if (args == NULL || args_len < 1 || nargs < 1) return -EINVAL;
    buf  = malloc((size_t)args_len + 1);
    argv = calloc((size_t)nargs + 1, sizeof(char *));
    if (buf == NULL || argv == NULL) {
        free(buf);
        free(argv);
        return -ENOMEM;
    }
    memcpy(buf, args, (size_t)args_len);
    buf[args_len] = '\0';
    p = buf;
    for (i = 0; i < nargs; i++) {
        if (p > buf + args_len) {
            free(buf);
            free(argv);
            return -EINVAL;
        }
        argv[i] = p;
        p += strlen(p) + 1;
    }
    argv[nargs] = NULL;
    /* the child's ends are first copied above 3 and 4, so that mapping them there never meets them */
    tmp_in  = fcntl(fd_in,  F_DUPFD_CLOEXEC, 10);
    tmp_out = fcntl(fd_out, F_DUPFD_CLOEXEC, 10);
    if (tmp_in < 0 || tmp_out < 0) {
        rc = errno;
        if (tmp_in  >= 0) close(tmp_in);
        if (tmp_out >= 0) close(tmp_out);
        free(buf);
        free(argv);
        return -rc;
    }
    rc = posix_spawn_file_actions_init(&actions);
    if (!rc) {
        rc = posix_spawn_file_actions_adddup2(&actions, tmp_in, 3);
        if (!rc) rc = posix_spawn_file_actions_adddup2(&actions, tmp_out, 4);
        if (!rc) rc = spawn_program(&pid, argv, &actions, 0);
        posix_spawn_file_actions_destroy(&actions);
    }
    close(tmp_in);
    close(tmp_out);
    free(buf);
    free(argv);
    if (rc != 0) return -rc;
    return (int)pid;
}

/* Writes n bytes of buf to fd, retrying interrupted writes, so that a reader that is gone is reported as minus
 * EPIPE instead of ending the process: where the descriptor can refuse SIGPIPE (F_SETNOSIGPIPE, macOS, whose
 * pipes signal the whole process) it does; elsewhere SIGPIPE is blocked in this thread, to which Linux sends it,
 * and the one this write raised is taken. Returns the bytes written (fewer than n only when a non-blocking fd
 * would block), else minus errno. */
long simple_write_nosigpipe(int fd, const void *buf, long n)
{
    sigset_t pipe_set, old_set, pending;
    long     done = 0;
    int      err = 0, was_pending, sig;
    ssize_t  w;
#ifdef F_SETNOSIGPIPE
    fcntl(fd, F_SETNOSIGPIPE, 1);
#endif
    sigemptyset(&pipe_set);
    sigaddset(&pipe_set, SIGPIPE);
    if (pthread_sigmask(SIG_BLOCK, &pipe_set, &old_set) != 0) return -EINVAL;
    sigemptyset(&pending);
    sigpending(&pending);
    was_pending = sigismember(&pending, SIGPIPE);
    while (done < n) {
        w = write(fd, (const char *)buf + done, (size_t)(n - done));
        if (w > 0) {
            done += (long)w;
            continue;
        }
        if (w < 0 && errno == EINTR) continue;
        err = (w < 0) ? errno : EIO;
        break;
    }
    if (err == EPIPE && !was_pending) {
        sigemptyset(&pending);
        sigpending(&pending);
        if (sigismember(&pending, SIGPIPE)) sigwait(&pipe_set, &sig);
    }
    pthread_sigmask(SIG_SETMASK, &old_set, NULL);
    if (done > 0) return done;
    return err ? -(long)err : 0;
}

/* Waits for child pid (not blocking with nohang), retrying interrupted waits. Returns pid once it has ended,
 * *state 1 with its exit status in *code or 2 with the signal that ended it; 0 while it runs; minus errno. */
int simple_reap_child(int pid, int nohang, int *state, int *code)
{
    int   status = 0;
    pid_t w;
    *state = 0;
    *code  = 0;
    do {
        w = waitpid((pid_t)pid, &status, nohang ? WNOHANG : 0);
    } while (w < 0 && errno == EINTR);
    if (w < 0) return -errno;
    if (w == 0) return 0;
    if (WIFEXITED(status)) {
        *state = 1;
        *code  = WEXITSTATUS(status);
    } else if (WIFSIGNALED(status)) {
        *state = 2;
        *code  = WTERMSIG(status);
    }
    return (int)w;
}

/* Gives the heap's free memory back to the system where the C library can (glibc's malloc_trim), so that what a
 * resident lane's part freed is free for the master again; elsewhere nothing. Returns 1 when memory was released. */
#if defined(__GLIBC__)
#include <malloc.h>
#endif
int simple_release_free_heap(void)
{
#if defined(__GLIBC__)
    return malloc_trim(0);
#else
    return 0;
#endif
}

/* Nanoseconds on the monotonic clock, or -1. */
int64_t simple_monotonic_ns(void)
{
    struct timespec ts;
    if (clock_gettime(CLOCK_MONOTONIC, &ts) != 0) return -1;
    return (int64_t)ts.tv_sec * 1000000000LL + (int64_t)ts.tv_nsec;
}

static pthread_t watchdog_thread;
static int       watchdog_running   = 0;
static int       watchdog_stop      = 0;
static pid_t     watchdog_parent    = 0;
static int       watchdog_period_ms = 250;
static int       watchdog_exit_code = 75;

/* ends the process at once when its parent is no longer the one it was started by */
static void *watchdog_main(void *unused)
{
    sigset_t all;
    int      slept;
    struct timespec slice = {0, 10000000L};
    (void)unused;
    sigfillset(&all);
    pthread_sigmask(SIG_BLOCK, &all, NULL);
    while (!__atomic_load_n(&watchdog_stop, __ATOMIC_ACQUIRE)) {
        if (getppid() != watchdog_parent) _exit(watchdog_exit_code);
        for (slept = 0; slept < watchdog_period_ms; slept += 10) {
            if (__atomic_load_n(&watchdog_stop, __ATOMIC_ACQUIRE)) break;
            nanosleep(&slice, NULL);
        }
    }
    return NULL;
}

/* Starts the parent watchdog: every period_ms it compares the process's parent with parent_pid and ends the
 * process with exit_code (no clean-up) when they differ, the main thread blocked anywhere included. It reads
 * no descriptor and calls nothing of the program. 0, minus EALREADY when it runs, minus ESRCH when the parent
 * is already another, or minus errno. */
int simple_parent_watchdog_start(int parent_pid, int period_ms, int exit_code)
{
    int rc;
    if (watchdog_running) return -EALREADY;
    if (getppid() != (pid_t)parent_pid) return -ESRCH;
    watchdog_parent    = (pid_t)parent_pid;
    watchdog_period_ms = period_ms > 10 ? period_ms : 10;
    watchdog_exit_code = exit_code;
    __atomic_store_n(&watchdog_stop, 0, __ATOMIC_RELEASE);
    rc = pthread_create(&watchdog_thread, NULL, watchdog_main, NULL);
    if (rc != 0) return -rc;
    watchdog_running = 1;
    return 0;
}

/* Stops and joins the parent watchdog; a no-op when it does not run. */
int simple_parent_watchdog_stop(void)
{
    if (!watchdog_running) return 0;
    __atomic_store_n(&watchdog_stop, 1, __ATOMIC_RELEASE);
    pthread_join(watchdog_thread, NULL);
    watchdog_running = 0;
    return 0;
}

/* The path of the running program in buf (buflen bytes, not terminated); returns its length or minus errno. */
int simple_self_exe_path(char *buf, int buflen)
{
#if defined(__linux__)
    ssize_t n = readlink("/proc/self/exe", buf, (size_t)buflen);
    if (n < 0) return -errno;
    if (n >= buflen) return -ENAMETOOLONG;
    return (int)n;
#elif defined(__APPLE__)
    uint32_t size = (uint32_t)buflen;
    if (_NSGetExecutablePath(buf, &size) != 0) return -ENAMETOOLONG;
    return (int)strnlen(buf, (size_t)buflen);
#else
    (void)buf; (void)buflen;
    return -ENOSYS;
#endif
}

/* Only the scalar interfaces cross into Fortran. The system headers own the
 * constants, variable-argument calls, opaque objects and platform layouts. */
#include <arpa/inet.h>
#include <ifaddrs.h>
#include <net/if.h>
#include <poll.h>
#include <stdatomic.h>
#include <sys/socket.h>
#include <sys/time.h>
#include <stddef.h>

/* These are the native types used by the corresponding BIND(C) interfaces. */
_Static_assert(_Generic((pid_t)0, int: 1, default: 0), "pid_t must be C int");
_Static_assert(sizeof(useconds_t) == 4 && sizeof(useconds_t) == sizeof(int), "useconds_t must fit c_int");
_Static_assert(sizeof(ssize_t) == sizeof(size_t), "ssize_t must match c_size_t");
_Static_assert(offsetof(struct pollfd, fd) == 0 && offsetof(struct pollfd, events) == sizeof(int) &&
               offsetof(struct pollfd, revents) == sizeof(int) + sizeof(short) &&
               sizeof(struct pollfd) == sizeof(int) + 2 * sizeof(short), "unexpected pollfd layout");

int simple_sigterm = SIGTERM, simple_sigint = SIGINT, simple_sigkill = SIGKILL, simple_sighup = SIGHUP;
int simple_eagain = EAGAIN, simple_ewouldblock = EWOULDBLOCK, simple_eintr = EINTR, simple_epipe = EPIPE;
short simple_pollin = POLLIN, simple_pollout = POLLOUT, simple_pollerr = POLLERR,
      simple_pollhup = POLLHUP, simple_pollnval = POLLNVAL;

typedef void (*signal_handler)(int);
signal_handler simple_sig_ign(void) { return SIG_IGN; }
signal_handler simple_signal(int sig, signal_handler handler) { return signal(sig, handler); }

int simple_child_exited(int pid)
{
    siginfo_t info = {0};
    int rc;
    do {
        rc = waitid(P_PID, (id_t)pid, &info, WEXITED | WNOWAIT | WNOHANG);
    } while (rc < 0 && errno == EINTR);
    return rc == 0 && info.si_pid == pid;
}

int simple_open_log(const char *path) { return open(path, O_WRONLY | O_CREAT | O_TRUNC, 0644); }
/* Same-user processes for a controller. Only the numeric index of an exact
 * marker is returned. Command arguments must never count as an environment. */
struct process_sample {
    int pid, sid, mark;
    int64_t cpu_ns, rss;
};

static int marker_index(const char *entry, const char *prefix)
{
    size_t len = strlen(prefix);
    if (strncmp(entry, prefix, len) != 0 || !isdigit((unsigned char)entry[len])) return 0;
    char *end;
    long n = strtol(entry + len, &end, 10);
    return !*end && n > 0 && n <= INT_MAX ? (int)n : 0;
}

#ifdef __APPLE__
#include <sys/proc.h>
#include <mach/mach_time.h>

/* KERN_PROCARGS2 gives argc, executable path, padding, argv and optionally
 * the environment. Protected programs may expose only the arguments. */
static int process_marker(int pid, const char *prefix, char *buf, size_t capacity)
{
    int mib[] = {CTL_KERN, KERN_PROCARGS2, pid}, argc;
    size_t n = capacity;
    if (sysctl(mib, 3, buf, &n, NULL, 0) != 0 || n <= sizeof(argc)) return 0;
    memcpy(&argc, buf, sizeof(argc));
    if (argc < 1) return 0;
    char *end = buf + n, *p = memchr(buf + sizeof(argc), 0, n - sizeof(argc));
    if (!p) return 0;
    while (p < end && !*p) p++;
    while (argc-- > 0) {
        p = memchr(p, 0, end - p);
        if (!p) return 0;
        p++;
    }
    while (p < end && *p) {
        char *next = memchr(p, 0, end - p);
        if (!next) break;
        int mark = marker_index(p, prefix);
        if (mark) return mark;
        p = next + 1;
    }
    return 0;
}
#else
static int process_marker(int pid, const char *prefix)
{
    char path[64], *entry = NULL;
    size_t size = 0;
    snprintf(path, sizeof(path), "/proc/%d/environ", pid);
    FILE *f = fopen(path, "r");
    if (!f) return 0;
    int mark = 0;
    while (getdelim(&entry, &size, 0, f) > 0) {
        mark = marker_index(entry, prefix);
        if (mark) break;
    }
    free(entry);
    fclose(f);
    return mark;
}

/* Fields 3 to 24 follow the final ')' of the possibly space-containing name.
 * Skip the unused fields (including potentially unsigned kernel counters). */
static int sample_proc(int pid, struct process_sample *sample, long hz, long page, unsigned long long *start)
{
    char path[64], line[4096];
    snprintf(path, sizeof(path), "/proc/%d/stat", pid);
    FILE *f = fopen(path, "r");
    if (!f) return 0;
    struct stat st;
    size_t len = 0;
    if (fstat(fileno(f), &st) == 0 && st.st_uid == geteuid()) len = fread(line, 1, sizeof(line)-1, f);
    fclose(f);
    if (!len) return 0;
    line[len] = 0;
    char *p = strrchr(line, ')'), state;
    long long user, sys, pages;
    if (!p || sscanf(p + 1, " %c %*s %*s %d %*s %*s %*s %*s %*s %*s %*s %lld %lld"
                     " %*s %*s %*s %*s %*s %*s %llu %*s %lld", &state, &sample->sid, &user, &sys, start, &pages) != 6 ||
        state == 'Z' || state == 'X') return 0;
    sample->pid = pid;
    sample->cpu_ns = ((user + sys) / hz) * 1000000000LL + ((user + sys) % hz) * 1000000000LL / hz;
    sample->rss = pages * page;
    return 1;
}
#endif

/* An execution cannot predate its dispatcher. Skip older processes before
 * looking for a marker. Return more than capacity to retry, or a negative error. */
int simple_process_samples(const char *prefix, struct process_sample *rows, int capacity)
{
    int n = 0;
    pid_t self = getpid();
    if (!prefix || !*prefix || !rows || capacity <= 0) return -EINVAL;
#ifdef __APPLE__
    struct proc_bsdinfo parent;
    if (proc_pidinfo(self, PROC_PIDTBSDINFO, 0, &parent, sizeof(parent)) != sizeof(parent)) return -EIO;
    if (capacity > INT_MAX / (int)sizeof(pid_t)) return -EOVERFLOW;
    int bytes = capacity * (int)sizeof(pid_t);
    mach_timebase_info_data_t base;
    if (mach_timebase_info(&base) != KERN_SUCCESS || !base.denom) return -EIO;
    long arg_max = sysconf(_SC_ARG_MAX);
    if (arg_max <= 0) return -EINVAL;
    pid_t *pids = malloc(bytes);
    char *buf = malloc((size_t)arg_max);
    if (!pids || !buf) { free(pids); free(buf); return -ENOMEM; }
    int used = proc_listpids(PROC_UID_ONLY, geteuid(), pids, bytes);
    if (used <= 0) n = -EIO;
    else if (used == bytes) n = capacity + 1;
    else for (int i = 0; i < used / (int)sizeof(pid_t); i++) {
        int pid = pids[i];
        struct proc_taskallinfo info;
        if (pid <= 0 || pid == self || proc_pidinfo(pid, PROC_PIDTASKALLINFO, 0, &info, sizeof(info)) != sizeof(info) ||
            info.pbsd.pbi_status == SZOMB || info.pbsd.pbi_uid != geteuid()) continue;
        if (info.pbsd.pbi_start_tvsec < parent.pbi_start_tvsec ||
            (info.pbsd.pbi_start_tvsec == parent.pbi_start_tvsec &&
             info.pbsd.pbi_start_tvusec < parent.pbi_start_tvusec)) continue;
        int sid = getsid(pid);
        if (sid <= 0) continue;
        rows[n].pid = pid;
        rows[n].sid = sid;
        /* libproc reports Mach absolute time units, including on Apple silicon. */
        uint64_t ticks = info.ptinfo.pti_total_user + info.ptinfo.pti_total_system;
        rows[n].cpu_ns = (ticks / base.denom) * base.numer + (ticks % base.denom) * base.numer / base.denom;
        rows[n].rss = info.ptinfo.pti_resident_size;
        rows[n].mark = process_marker(pid, prefix, buf, (size_t)arg_max);
        n++;
    }
    free(buf);
    free(pids);
#else
    long hz = sysconf(_SC_CLK_TCK), page = sysconf(_SC_PAGESIZE);
    if (hz <= 0 || page <= 0) return -EINVAL;
    struct process_sample parent;
    unsigned long long first, start;
    if (!sample_proc(self, &parent, hz, page, &first)) return -EIO;
    DIR *dir = opendir("/proc");
    if (!dir) return -errno;
    struct dirent *entry;
    while ((entry = readdir(dir))) {
        if (!isdigit((unsigned char)entry->d_name[0])) continue;
        char *end;
        long pid = strtol(entry->d_name, &end, 10);
        if (*end || pid <= 0 || pid > INT_MAX || pid == self) continue;
        if (n == capacity) { n++; break; }
        if (!sample_proc((int)pid, &rows[n], hz, page, &start) || start < first) continue;
        rows[n].mark = process_marker((int)pid, prefix);
        n++;
    }
    closedir(dir);
#endif
    return n;
}

struct simple_mutex { pthread_mutex_t *handle; };

int simple_mutex_init(struct simple_mutex *mutex)
{
    pthread_mutex_t *p = malloc(sizeof(*p));
    if (!p) return ENOMEM;
    int rc = pthread_mutex_init(p, NULL);
    if (rc) free(p);
    else mutex->handle = p;
    return rc;
}

int simple_mutex_destroy(struct simple_mutex *mutex)
{
    if (!mutex->handle) return 0;
    int rc = pthread_mutex_destroy(mutex->handle);
    if (!rc) {
        free(mutex->handle);
        mutex->handle = NULL;
    }
    return rc;
}

int simple_mutex_lock(const struct simple_mutex *mutex) { return mutex->handle ? pthread_mutex_lock(mutex->handle) : EINVAL; }
int simple_mutex_unlock(const struct simple_mutex *mutex) { return mutex->handle ? pthread_mutex_unlock(mutex->handle) : EINVAL; }

struct thread_data {
    pthread_t id;
    void (*run)(void *);
    void *arg;
    atomic_int finished;
};
struct simple_thread { struct thread_data *handle; };

static void thread_finished(void *data)
{
    struct thread_data *thread = data;
    atomic_store(&thread->finished, 1);
}

/* A Fortran BIND(C) subroutine returns void. pthread_create needs a function
 * returning void *. Publish termination even when cancellation skips return. */
static void *run_thread(void *data)
{
    struct thread_data *thread = data;
    /* Only the worker script wait opts in to cancellation. */
    int old_state;
    pthread_setcancelstate(PTHREAD_CANCEL_DISABLE, &old_state);
    pthread_cleanup_push(thread_finished, data);
    thread->run(thread->arg);
    pthread_cleanup_pop(1);
    return NULL;
}

int simple_thread_create(struct simple_thread *thread, void (*run)(void *), void *arg)
{
    struct thread_data *data = malloc(sizeof(*data));
    if (!data) return ENOMEM;
    data->run = run;
    data->arg = arg;
    atomic_init(&data->finished, 0);
    int rc = start_fortran_thread(&data->id, run_thread, data);
    if (rc) free(data);
    else thread->handle = data;
    return rc;
}

int simple_thread_finished(const struct simple_thread *thread)
{
    if (!thread->handle) return -EINVAL;
    return atomic_load(&thread->handle->finished);
}

int simple_thread_cancel(const struct simple_thread *thread)
{
    if (!thread->handle) return EINVAL;
    return pthread_cancel(thread->handle->id);
}

int simple_thread_join(struct simple_thread *thread, void **retval)
{
    if (!thread->handle) return EINVAL;
    int rc = pthread_join(thread->handle->id, retval);
    if (!rc) {
        free(thread->handle);
        thread->handle = NULL;
    }
    return rc;
}

static void cancel_script(void *arg)
{
    pid_t pid = *(pid_t *)arg;
    int state, code;
    kill(-pid, SIGKILL);
    simple_reap_child(pid, 0, &state, &code);
}

/* The trampoline disables cancellation while in Fortran. Only waitpid can
 * be interrupted, with the handler installed before enabling cancellation. */
int simple_run_worker_script(char *path)
{
    char *argv[] = {"bash", "--", path, NULL};
    pid_t pid;
    int state, code, old_state, old_type, ignored;
    int rc = spawn_program(&pid, argv, NULL, 1);
    if (rc) return -rc;
    pthread_setcanceltype(PTHREAD_CANCEL_DEFERRED, &old_type);
    pthread_cleanup_push(cancel_script, &pid);
    pthread_setcancelstate(PTHREAD_CANCEL_ENABLE, &old_state);
    pthread_testcancel();
    rc = simple_reap_child(pid, 0, &state, &code);
    pthread_setcancelstate(old_state, &ignored);
    pthread_cleanup_pop(0);
    pthread_setcanceltype(old_type, &ignored);
    if (rc < 0) return rc;
    return state == 1 ? code : 128 + code;
}

int simple_poll(struct pollfd *fds, int count, int timeout)
{
    return poll(fds, (nfds_t)count, timeout);
}

int simple_socket_peek(int fd)
{
    char byte;
    return recv(fd, &byte, 1, MSG_PEEK | MSG_DONTWAIT) == 1;
}

static int configure_socket(int fd)
{
#ifdef SO_NOSIGPIPE
    int on = 1;
    if (fd >= 0 && setsockopt(fd, SOL_SOCKET, SO_NOSIGPIPE, &on, sizeof(on)) < 0) {
        int err = errno;
        close(fd);
        errno = err;
        return -1;
    }
#endif
    return fd;
}

int simple_tcp_socket(void) { return configure_socket(socket(AF_INET, SOCK_STREAM, 0)); }
int simple_accept(int fd) { return configure_socket(accept(fd, NULL, NULL)); }

static struct sockaddr_in tcp_address(int port)
{
    struct sockaddr_in addr = {0};
#ifdef __APPLE__
    addr.sin_len = sizeof(addr);
#endif
    addr.sin_family = AF_INET;
    addr.sin_port = htons((uint16_t)port);
    addr.sin_addr.s_addr = htonl(INADDR_ANY);
    return addr;
}

int simple_tcp_bind(int fd, int port)
{
    struct sockaddr_in addr = tcp_address(port);
    int on = 1;
    if (setsockopt(fd, SOL_SOCKET, SO_REUSEADDR, &on, sizeof(on)) < 0) return -1;
    return bind(fd, (struct sockaddr *)&addr, sizeof(addr));
}

int simple_tcp_connect(int fd, const char *ip, int port, int timeout_ms)
{
    struct sockaddr_in addr = tcp_address(port);
    if (port < 1 || port > UINT16_MAX || inet_pton(AF_INET, ip, &addr.sin_addr) != 1) return -1;
    if (timeout_ms > 0) {
        int on = 1;
        struct timeval tv = {timeout_ms / 1000, (timeout_ms % 1000) * 1000};
        if (setsockopt(fd, SOL_SOCKET, SO_KEEPALIVE, &on, sizeof(on)) < 0 ||
            setsockopt(fd, SOL_SOCKET, SO_SNDTIMEO, &tv, sizeof(tv)) < 0 ||
            setsockopt(fd, SOL_SOCKET, SO_RCVTIMEO, &tv, sizeof(tv)) < 0) return -1;
    } else {
        return connect(fd, (struct sockaddr *)&addr, sizeof(addr));
    }
    /* SO_SNDTIMEO alone does not bound a Darwin connect. */
    int flags = fcntl(fd, F_GETFL);
    if (flags < 0 || fcntl(fd, F_SETFL, flags | O_NONBLOCK) < 0) return -1;
    int64_t start = simple_monotonic_ns();
    int err = 0;
    if (start < 0) err = errno;
    else if (connect(fd, (struct sockaddr *)&addr, sizeof(addr)) < 0) err = errno;
    if (err == EINPROGRESS || err == EINTR) {
        struct pollfd pfd = {fd, POLLOUT, 0};
        socklen_t len = sizeof(err);
        int64_t deadline = start + (int64_t)timeout_ms * 1000000;
        for (;;) {
            int64_t now = simple_monotonic_ns();
            if (now < 0) { err = errno; break; }
            if (now >= deadline) { err = ETIMEDOUT; break; }
            int ready = poll(&pfd, 1, (int)((deadline - now + 999999) / 1000000));
            if (ready < 0 && errno == EINTR) continue;
            if (ready < 0) err = errno;
            else if (ready == 0) err = ETIMEDOUT;
            else if (getsockopt(fd, SOL_SOCKET, SO_ERROR, &err, &len) < 0) err = errno;
            break;
        }
    }
    if (fcntl(fd, F_SETFL, flags) < 0) return -1;
    if (err) { errno = err; return -1; }
    return 0;
}

/* Advertise addresses in the same family as the listener on both systems. */
int simple_server_ips(char *buf, int capacity)
{
    struct ifaddrs *list;
    int n = 0;
    if (getifaddrs(&list) != 0) return 0;
    for (struct ifaddrs *p = list; p; p = p->ifa_next) {
        if (!p->ifa_addr || p->ifa_addr->sa_family != AF_INET ||
            !(p->ifa_flags & IFF_UP) || (p->ifa_flags & IFF_LOOPBACK)) continue;
        struct sockaddr_in *addr = (struct sockaddr_in *)p->ifa_addr;
        char ip[INET_ADDRSTRLEN];
        if (!inet_ntop(AF_INET, &addr->sin_addr, ip, sizeof(ip))) continue;
        int len = (int)strlen(ip);
        if (n + (n != 0) + len > capacity) break;
        if (n) buf[n++] = ',';
        memcpy(buf + n, ip, len);
        n += len;
    }
    freeifaddrs(list);
    return n;
}

ssize_t simple_send(int fd, const void *buf, size_t n)
{
    return send(fd, buf, n, MSG_NOSIGNAL);
}
