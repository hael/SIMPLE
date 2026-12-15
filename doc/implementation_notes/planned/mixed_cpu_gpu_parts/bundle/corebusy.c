/* corebusy: busy seconds per core kind on macOS.
 *   corebusy snap <file>        write a snapshot: wall time and each processor's ticks
 *   corebusy diff <a> <b>       busy core-seconds per kind between two snapshots
 *   corebusy map                each processor's index, cluster type and performance level
 * Processors are grouped by performance level (hw.perflevel<i>.name): the IODeviceTree's cpu nodes give each
 * logical cpu id its cluster type, and the cluster type whose core count equals hw.perflevel<i>.logicalcpu is
 * level i. Ticks are converted to seconds with the tick rate measured over the interval (all ticks of a
 * processor / wall seconds), reported beside the result.
 * Build: clang -O2 -o corebusy corebusy.c -framework IOKit -framework CoreFoundation */
#include <mach/mach.h>
#include <mach/processor_info.h>
#include <mach/mach_host.h>
#include <sys/sysctl.h>
#include <sys/time.h>
#include <IOKit/IOKitLib.h>
#include <CoreFoundation/CoreFoundation.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAXCPU 256
static char ctype[MAXCPU];   /* cluster type letter per logical cpu */
static int  level[MAXCPU];   /* performance level per logical cpu, -1 unknown */
static char lname[8][64];
static int  nlevels = 0;

static void build_map(int ncpu) {
    for (int i = 0; i < MAXCPU; i++) { ctype[i] = '?'; level[i] = -1; }
    io_registry_entry_t cpus = IORegistryEntryFromPath(kIOMainPortDefault, "IODeviceTree:/cpus");
    if (cpus) {
        io_iterator_t it;
        if (IORegistryEntryGetChildIterator(cpus, kIODeviceTreePlane, &it) == KERN_SUCCESS) {
            io_registry_entry_t c;
            while ((c = IOIteratorNext(it))) {
                CFTypeRef id = IORegistryEntryCreateCFProperty(c, CFSTR("logical-cpu-id"), kCFAllocatorDefault, 0);
                CFTypeRef ct = IORegistryEntryCreateCFProperty(c, CFSTR("cluster-type"), kCFAllocatorDefault, 0);
                long lid = -1;
                if (id && CFGetTypeID(id) == CFNumberGetTypeID()) CFNumberGetValue(id, kCFNumberLongType, &lid);
                else if (id && CFGetTypeID(id) == CFDataGetTypeID() && CFDataGetLength(id) >= 4) {
                    unsigned int v; memcpy(&v, CFDataGetBytePtr(id), 4); lid = v; }
                if (lid >= 0 && lid < MAXCPU && ct && CFGetTypeID(ct) == CFDataGetTypeID() && CFDataGetLength(ct) > 0)
                    ctype[lid] = (char)CFDataGetBytePtr(ct)[0];
                if (id) CFRelease(id);
                if (ct) CFRelease(ct);
                IOObjectRelease(c);
            }
            IOObjectRelease(it);
        }
        IOObjectRelease(cpus);
    }
    size_t sz = sizeof(int);
    sysctlbyname("hw.nperflevels", &nlevels, &sz, NULL, 0);
    for (int l = 0; l < nlevels && l < 8; l++) {
        char key[64]; int n = 0; sz = sizeof(int);
        snprintf(key, sizeof key, "hw.perflevel%d.logicalcpu", l); sysctlbyname(key, &n, &sz, NULL, 0);
        snprintf(key, sizeof key, "hw.perflevel%d.name", l); sz = sizeof lname[l];
        if (sysctlbyname(key, lname[l], &sz, NULL, 0) != 0) snprintf(lname[l], sizeof lname[l], "level%d", l);
        /* the cluster type with exactly n cpus is this level */
        for (char t = 'A'; t <= 'Z'; t++) {
            int cnt = 0; for (int i = 0; i < ncpu; i++) if (ctype[i] == t) cnt++;
            if (cnt == n && cnt > 0) { for (int i = 0; i < ncpu; i++) if (ctype[i] == t) level[i] = l; break; }
        }
    }
}

static int snap(const char *fn) {
    natural_t ncpu; processor_info_array_t info; mach_msg_type_number_t ninfo;
    if (host_processor_info(mach_host_self(), PROCESSOR_CPU_LOAD_INFO, &ncpu, &info, &ninfo) != KERN_SUCCESS) {
        fprintf(stderr, "host_processor_info failed\n"); return 1; }
    struct timeval tv; gettimeofday(&tv, NULL);
    FILE *f = fopen(fn, "w"); if (!f) { perror(fn); return 1; }
    fprintf(f, "wall %.6f ncpu %u\n", tv.tv_sec + 1e-6 * tv.tv_usec, ncpu);
    processor_cpu_load_info_t l = (processor_cpu_load_info_t)info;
    for (natural_t i = 0; i < ncpu; i++)
        fprintf(f, "%u %u %u %u %u\n", i, l[i].cpu_ticks[CPU_STATE_USER], l[i].cpu_ticks[CPU_STATE_SYSTEM],
                l[i].cpu_ticks[CPU_STATE_NICE], l[i].cpu_ticks[CPU_STATE_IDLE]);
    fclose(f);
    vm_deallocate(mach_task_self(), (vm_address_t)info, ninfo * sizeof(integer_t));
    return 0;
}

typedef struct { double wall; unsigned n; unsigned long long t[MAXCPU][4]; } snap_t;
static int readsnap(const char *fn, snap_t *s) {
    FILE *f = fopen(fn, "r"); if (!f) { perror(fn); return 1; }
    if (fscanf(f, "wall %lf ncpu %u", &s->wall, &s->n) != 2) { fclose(f); return 1; }
    for (unsigned i = 0; i < s->n; i++) {
        unsigned idx; unsigned a, b, c, d;
        if (fscanf(f, "%u %u %u %u %u", &idx, &a, &b, &c, &d) != 5) { fclose(f); return 1; }
        s->t[idx][0] = a; s->t[idx][1] = b; s->t[idx][2] = c; s->t[idx][3] = d;
    }
    fclose(f); return 0;
}

static int diff(const char *fa, const char *fb) {
    static snap_t a, b;
    if (readsnap(fa, &a) || readsnap(fb, &b) || a.n != b.n) { fprintf(stderr, "bad snapshots\n"); return 1; }
    build_map(a.n);
    double dt = b.wall - a.wall, alltk = 0;
    double busy[9] = {0}, cap[9] = {0};
    for (unsigned i = 0; i < a.n; i++) {
        double d[4]; for (int k = 0; k < 4; k++) d[k] = (double)(unsigned)(b.t[i][k] - a.t[i][k]);
        alltk += d[0] + d[1] + d[2] + d[3];
    }
    double rate = alltk / a.n / dt;  /* ticks per second per processor */
    for (unsigned i = 0; i < a.n; i++) {
        double bz = 0; for (int k = 0; k < 3; k++) bz += (double)(unsigned)(b.t[i][k] - a.t[i][k]);
        int l = level[i] >= 0 ? level[i] : 8;
        busy[l] += bz / rate; cap[l] += dt;
    }
    printf("interval %.3f s  tick rate %.2f /s\n", dt, rate);
    for (int l = 0; l <= 8; l++) {
        if (cap[l] == 0) continue;
        printf("kind %-12s cores %2.0f  busy %10.2f core-s  mean busy cores %6.2f  util %5.1f %%\n",
               l < 8 ? lname[l] : "unknown", cap[l] / dt, busy[l], busy[l] / dt, 100 * busy[l] / cap[l]);
    }
    return 0;
}

int main(int argc, char **argv) {
    if (argc == 3 && !strcmp(argv[1], "snap")) return snap(argv[2]);
    if (argc == 4 && !strcmp(argv[1], "diff")) return diff(argv[2], argv[3]);
    if (argc == 2 && !strcmp(argv[1], "map")) {
        int n = 0; size_t sz = sizeof n; sysctlbyname("hw.ncpu", &n, &sz, NULL, 0);
        build_map(n);
        for (int i = 0; i < n; i++) printf("%d %c %s\n", i, ctype[i], level[i] >= 0 ? lname[level[i]] : "unknown");
        return 0;
    }
    fprintf(stderr, "usage: corebusy snap <file> | diff <a> <b> | map\n");
    return 2;
}
