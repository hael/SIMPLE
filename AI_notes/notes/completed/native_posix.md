# Native POSIX interfaces and 64-bit Unix time

Base `e1da6c577`. The bundled Unix module needed a FreeBSD define to pick
pthread sizes on Darwin. On macOS its two successful cancellation calls left
the thread disabled and deferred. A cancelled script also bypassed the
Fortran completion flag used to decide when to join.

1. Replace the bundle for all 39 importing files. Keep native layouts, flags,
   signal handlers and cancellation points in `src/fileio/simple_posix.c`.
   Expose the calls SIMPLE uses through `simple_posix.f90`. Reuse the existing
   descriptor and child helpers in `simple_syslib`. Remove the platform
   override and run the three guarded listener suites on both platforms.
2. Keep cancellation outside runtime I/O and mutex ownership. Start bash
   with a single path argument and reap the script on cancellation. Preserve
   the ten-second shutdown bound, observing thread exit independently of
   whether a result was published.
3. Route all 19 remaining narrow reads through `simple_gettime`. Carry
   64-bit seconds through process status, GUI metadata and the heartbeat
   including server cooldowns. Both peers must use the same message layout.

Check the source list and archive for old bindings. Require a build, the
static and fast gates, listener and fork tests, a post-2038 round trip and
cancellation of a running task without a timeout. Record platform limits.

## Implementation and review

All 39 callers now use the SIMPLE interfaces, the timer, or the intrinsic
interoperability module. The system headers supply pthread storage, poll
and signal values, socket addresses and options. The listener advertises
active IPv4 interfaces. The server sends its own requests over loopback.
Enabling the macOS tests exposed a stack overflow from three task queues
and a shutdown race when the sender closed the sentinel socket before
the listener read it. Allocate the queues on the heap and keep that socket
open until the join. An optimized C test also exposed a false success
from `touch` on a missing parent directory. The file suite covers it.

Run each worker script in its own process group. Enable deferred cancellation
only while waiting for the child. Cleanup stops the group, reaps the child
and publishes thread exit even when no normal result reaches the slot.
The original cancellation constants silently disabled cancellation on Darwin.

Process and GUI times now pass through 64-bit fields. JSON-Fortran has
32-bit integers here, so its double precision number interface carries exact
Unix seconds through the GUI round trip. The heartbeat layout changes.
Stop workers and deploy both peers together. The server rejects a heartbeat
of the wrong length. The separate task layout is unchanged.

The build review restored the cluster option through `--exclude-archopt`.
Without CMake the static gate runs every independent check before returning
2 (NOT RUN). A rule that fails still returns 1. Fresh builds choose a
Python on PATH and incremental builds prefer the cached interpreter.
Five of eight script tests failed before the fixes and all eight passed
afterwards. An untuned Release configuration produced 742 compile commands
without native tuning. Elapsed reals use `dp`, file statistics use `int64`.
The compiler probe renamed `simple_timer:now` and all seven programs linked,
including the test driver. Removed that routine alone.

## Controller portability review

The dispatcher uses the resident lane's parent watchdog, the executable
path and node memory queries in `simple_syslib` and a native process sampler.
The sampler skips older processes and other users. Linux supplies the
clock and page units through `sysconf`. On macOS the CPU totals from
`libproc` need the Mach timebase, and `KERN_PROCARGS2` may omit a protected
program's environment. An execution marker includes a run identifier.
Check session membership while the leader is still waitable and rely on
markers alone for cleanup after reaping. The final reconstruction benchmark
uses the existing portable load average.

The pthread launcher uses 8 MiB for Fortran callbacks unless the soft stack
limit is finite and at most 64 MiB and the caller reports a stack between
8 and 64 MiB. In that range it keeps the caller's size. A failed larger
request gets one retry at 8 MiB. With an unlimited stack glibc can report
the main thread's free address range, while its default worker stack can
be too small for Fortran locals. Empty thread and mutex handles return
errors. Script and lane launches share signal setup, and
the script wait uses the existing child reaper. A monotonic deadline bounds
each worker connect. Darwin sockets suppress SIGPIPE at creation and
acceptance. The C compiler checks the process ID, poll descriptor, sleep
argument and I/O count layouts. Removed the fixed Fortran interface to
variadic `sscanf`. Seven stage testers now share the pipe tester's loopback.

The dispatcher and the FLEX plane store share `get_node_mem_available_bytes`.
The store budgets a quarter of available bytes, converting to decimal GB
like the planes it counts. It used to read Linux KiB as decimal kB and
found no memory on macOS. The cropped phantom now sets `cache_dir` in its
fixture. The dispatcher's session probes use `forked_process` and re-execute
the test binary so the marker appears in the process snapshot on both hosts.

The platform run also exposed a separate Metal compilation error. The
clipping helper now returns both coefficient components together, avoiding
output pointers without an address space. The insertion tester stops at
the first failed stage and releases only the resources it acquired.
With the old shader this reported two failing assertions and the compiler
diagnostic, without a segmentation fault. The host evaluations of clipping
before and after were byte-identical for Metal and CUDA. All 31 translated
kernels passed the CUDA front end, and a planted bad kernel failed.

The newly enabled startup test hit the invalid-operation trap while
constructing its malformed Euler angle. Write NaN to the stored `e1` slot
so the validator receives it without a matrix conversion. The rest of the
same suite exposed comparisons with NaN in the Cartesian noise spectrum
and the shift prior. Check finiteness before an ordered comparison. An
invalid shell matters only inside the active band. The prior must report
invalid input with exit 1. Before the guard both the shift increment and
low-pass NaN probes terminated by signal 4 on macOS.

## Verification

On macOS arm64 with GNU 16.2, the headless Debug build with traps passed
`unit_core`, `unit_ui`, `unit_ipc`, `unit_stream` and `forked_process`.
The tests cover cancellation, child reaping and timestamps beyond 2038.
The listener test sends the former 280-byte heartbeat. Without the size
check the server returned idle and counted an active worker. With it the
listener returned TERMINATE and left the registry empty (329 IPC checks).
Both GCC and Apple Clang compiled the C interface with warnings as errors.
The documentation checks and strict MkDocs build passed.

An isolated GNU Release build with tests, GTK, NICE and MLX passed the
20 static checks and all 15 fast suites. The fast gate took 88.3 s during
a concurrent build, above its 60 s budget. All seven installed signatures
verified. The archive contained the two SIMPLE POSIX objects and no Unix
binding objects. The installed core, parallel, IPC, UI and stream suites
passed in reverse order. Over a loopback connection the installed worker
reported a script exit code of 17 and stopped a running 15 s task in
0.108 s, with the child reaped.

The Release integration tests `lib_stream`, `stream_preproc` and
`forked_process` passed. The checkout's GNU Release build passed the fast
gate in 59.92 s and installed all seven programs. Their signatures verified
and the installed IPC suite passed all 329 checks.

After the controller review on macOS arm64, all 20 static checks passed.
With CMake hidden the same checks ran before status 2. All 15 fast suites
passed in 61.56 s, above the 60 s budget. The 22 local refinement rejection
cases ran all 370 checks. The IPC suite passed 342 assertions, including
two writes after peer shutdown. All seven installed signatures verified.
The installed worker returned 17 and stopped a running script in 0.106 s.
NICE's timestamp filter gave the same dates for integer and exponential
representations, including two values in 2040.

Repeated non-reaping waits preserved exit 17. A thread launched from the
main thread received about 8 MiB of stack. A full loopback queue produced
a timeout in 1.001 s and the socket returned to blocking mode. Both socket
ends had `SO_NOSIGPIPE`. A script received SIGTERM despite its parent
blocking and ignoring it. The watchdog stopped a test child in 0.114 s.
The sampler rejected lookalike arguments, extra suffixes and another run's
marker. A busy child used 303 ms of CPU in a 300 ms sample. Both compilers
accepted the C code with warnings as errors. Each of the four deliberately
mismatched type assumptions failed compilation.

The platform suite passed all three entries, including all 35 dispatcher
checks and 2,175 MLX assertions. Both stream integration tests passed.
After the NaN fixes, Debug with traps passed IPC, stream, forked process
and Cartesian alignment, including all 1,805 Cartesian assertions.
Release passed all 48 checks of the 1JYX Cartesian recovery test.
The final fast gate passed all 15 suites in 56.71 s (29,642 assertions).
All seven installed signatures verified again after the library path edits.

Three files with Linux branches passed Fortran syntax checks with those
branches selected on macOS. Synthetic Linux process files exercised
CPU and RSS units, names containing a newline or a closing parenthesis,
zombies, start times and exact environment matching. Native Linux, CUDA
hardware, a heterogeneous cluster and the full nightly suite remain untested.

### Stack and memory follow-up

The maintainer reported that distributed 2D ran successfully on the Mac
before this follow-up. With an unlimited limit and a simulated 80 TiB
Linux caller, the old launcher requested 80 TiB. The corrected launcher
requested 8 MiB and passed ten simulated cases, including both attempts
failing. Native macOS nested callers confirmed the floor, inheritance and
fallback for an oversized report. The Linux build workflow now reruns
`unit_ipc` under `ulimit -s unlimited`. Native glibc verification is pending.

Without Python on PATH, eight of the 35 dispatcher assertions failed before
the probe change and all 35 passed afterward. Release passed all 203
`forked_process` and 46 `lib_heterogeneity` assertions. On macOS the cropped
phantom retained 2,000 rows, served 20 batches from memory and removed its
disk cache. The full-size arm kept retention disabled.

### Executable test directories

The Linux build stopped before configuration with 15 permission errors
running copies of the build scripts under `/tmp`. Denying execution in a
temporary directory on macOS reproduced all 15 errors and also broke all
three compiler search tests. Both suites now create their disposable
executables in the writable checkout. Read-only checkouts keep Python's
temporary directory selection. The full static gate passed with the same
execution restriction in place.

### File metadata on GNU Fortran 15

The Ubuntu push build of `08637af4a` stopped at the two calls to the
Fortran `stat` intrinsic in `simple_syslib`. GNU Fortran 15.2 required a
32-bit array. GNU 15.3 reproduced the error on macOS and GNU 16.2 had
accepted the 64-bit array. The wrapper now uses POSIX `stat` through
`simple_posix.c`, retaining the 13 GNU fields in order as 64-bit integers.
This keeps the stream watcher's three times, the device ID and the
modification times used by the plane and pose caches intact.

On macOS the GNU 15.3 wrapper and tester linked into the test driver and
passed all 144 syslib assertions. Truncating the modification time in a
temporary copy failed both 2040 checks. All 13 fields matched the host
on a 4,294,967,423-byte sparse file, its symlink and a directory. The C
source cross-compiled for x86-64 Linux. The Ubuntu 26.04 push build of
`d998c2f91` passed all 15 fast entries with GNU Fortran 15.2.

On RHEL 8 an XFS volume accepted the 2040 request but stored 2147483647.
The access time also changed independently after the file closed. The test
reads both fields with the host's `stat` and requires a modification time
of 2208988800 or exactly the 2038 limit. Both Fortran paths must return the
stored value. All 146 syslib checks passed on RHEL 8 and macOS. A temporary
32-bit conversion on macOS failed both modification time checks again.
