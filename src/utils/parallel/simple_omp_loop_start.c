/**
 *   simple_omp_loop_start.c
 *   the start of an OpenMP loop with a dynamic, guided or ordered schedule on Apple silicon
 *
 *   The first thread to reach such a loop writes its bounds into a record the team shares and then hands the
 *   record over. GCC's runtime (libgomp) on macOS does not order the two writes, so on this processor another thread
 *   can start before the bounds are there: it runs past the end of the loop, or the team repeats iterations.
 *   SIMPLE's loops start here instead: one thread at a time enters the runtime, and the lock orders the bounds
 *   before their readers. The linker takes these entries because the library precedes the runtime on the link line.
 *
 *   LLVM's runtime (libomp, which conda-forge's gfortran links on macOS) orders the bounds itself, and a thread that
 *   starts a loop too far ahead of its team waits inside the start for a free record: under the lock it would wait
 *   for threads that need the lock, so with libomp the start goes to the runtime without it.
 */
#if defined(__APPLE__) && defined(__aarch64__)
#include <dlfcn.h>
#include <os/lock.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>

typedef bool (*loop_start)(long, long, long, long, long *, long *);

static os_unfair_lock start_lock = OS_UNFAIR_LOCK_INIT;
static loop_start dynamic_entry, guided_entry, ordered_entry;
static bool l_lock = true;

/* the runtime's entries and whether it needs the lock, found once at load, before any team exists */
static void __attribute__((constructor)) find_runtime_entries(void)
{
    dynamic_entry = (loop_start) dlsym(RTLD_NEXT, "GOMP_loop_nonmonotonic_dynamic_start");
    guided_entry  = (loop_start) dlsym(RTLD_NEXT, "GOMP_loop_nonmonotonic_guided_start");
    ordered_entry = (loop_start) dlsym(RTLD_NEXT, "GOMP_loop_ordered_static_start");
    /* libomp exports its own interface beside the GOMP one; libgomp does not */
    l_lock = dlsym(RTLD_DEFAULT, "__kmpc_dispatch_init_4") == NULL;
}

static bool start_loop(loop_start entry, const char *name, long start, long end, long incr, long chunk,
                       long *istart, long *iend)
{
    bool got;
    if (!entry) {
        fprintf(stderr, "ERROR! the OpenMP runtime has no entry %s\n", name);
        abort();
    }
    if (!l_lock) return entry(start, end, incr, chunk, istart, iend);
    os_unfair_lock_lock(&start_lock);
    got = entry(start, end, incr, chunk, istart, iend);
    os_unfair_lock_unlock(&start_lock);
    return got;
}

#define LOOP_START(name, entry)                                                       \
bool name(long start, long end, long incr, long chunk, long *istart, long *iend);     \
bool name(long start, long end, long incr, long chunk, long *istart, long *iend)      \
{                                                                                     \
    return start_loop(entry, #name, start, end, incr, chunk, istart, iend);           \
}

/* the entries gfortran calls for schedule(dynamic), schedule(guided) and ordered loops */
LOOP_START(GOMP_loop_nonmonotonic_dynamic_start, dynamic_entry)
LOOP_START(GOMP_loop_nonmonotonic_guided_start, guided_entry)
LOOP_START(GOMP_loop_ordered_static_start, ordered_entry)
#endif
