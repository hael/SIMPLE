/**
 *   simple_omp_loop_start.c
 *   \brief the start of an OpenMP loop with a dynamic, guided or ordered schedule on Apple silicon
 *
 *   The first thread to reach such a loop writes its bounds into a record the team shares and then hands the
 *   record over. gfortran's runtime on macOS does not order the two writes, so on this processor another thread
 *   can start before the bounds are there: it runs past the end of the loop, or the team repeats iterations.
 *   SIMPLE's loops start here instead: one thread at a time enters the runtime, and the lock orders the bounds
 *   before their readers. The linker takes these entries because the library precedes the runtime on the link line.
 */
#if defined(__APPLE__) && defined(__aarch64__)
#include <dlfcn.h>
#include <os/lock.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>

typedef bool (*loop_start)(long, long, long, long, long *, long *);

static os_unfair_lock start_lock = OS_UNFAIR_LOCK_INIT;

/* the runtime's own entry of this name */
static loop_start runtime_entry(const char *name)
{
    loop_start entry = (loop_start) dlsym(RTLD_NEXT, name);
    if (!entry) {
        fprintf(stderr, "ERROR! the OpenMP runtime has no entry %s\n", name);
        abort();
    }
    return entry;
}

#define LOOP_START(name)                                                              \
bool name(long start, long end, long incr, long chunk, long *istart, long *iend);     \
bool name(long start, long end, long incr, long chunk, long *istart, long *iend)      \
{                                                                                     \
    static loop_start entry;                                                          \
    bool got;                                                                         \
    os_unfair_lock_lock(&start_lock);                                                 \
    if (!entry) entry = runtime_entry(#name);                                         \
    got = entry(start, end, incr, chunk, istart, iend);                               \
    os_unfair_lock_unlock(&start_lock);                                               \
    return got;                                                                       \
}

/* the entries gfortran calls for schedule(dynamic), schedule(guided) and ordered loops */
LOOP_START(GOMP_loop_nonmonotonic_dynamic_start)
LOOP_START(GOMP_loop_nonmonotonic_guided_start)
LOOP_START(GOMP_loop_ordered_static_start)
#endif
