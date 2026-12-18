---
name: simple-utils
description: Use when locating or changing shared utilities under src/utils, including mathematical helpers, work partitioning, process management, timers, job progress, queue and worker services, and test support.
---

# SIMPLE utilities

Choose the folder that owns the operation. The [library owners table](../simple-modern-fortran/references/library_owners.md) lists existing helpers by task.

| Folder under `src/utils/` | What it owns |
| --- | --- |
| `math/` | Numerical predicates and array checks (`simple_is_check_assert`), FFT-friendly box sizing (`simple_magic_boxes`), linear algebra, statistics, random numbers and sorting. |
| `clustering/` | Clustering algorithms, initialization and mixture models. |
| `filter/` | Filtering, smoothing, dose curves and Fourier shell correlation. |
| `text/` | The string type, conversions and quoting. |
| `structs/` | Hash tables, lists and trees. |
| `parallel/` | Contiguous work partitions and the even division of cores over lanes (`simple_map_reduce`), and the guard of dynamic OpenMP loop starts. |
| `qsys/` | Queue backends, job submission and execution environments, which consume the partitions from `parallel/`; the POSIX child-process lifecycle (`simple_forked_process`), a part's allocation record and the process memory monitor (`simple_memory_monitor`). |
| `comm/` | TCP sockets, HTTP and stream communication. |
| `persistent_worker/` | The server that assigns tasks to workers. Its `message/` folder defines the task, heartbeat, status and termination messages. |
| `gui/` | Assembling and communicating GUI updates. `metadata/` owns the data types, with stream-stage payloads under `metadata/stream/`. |
| `runtime/` | Timers and job progress. `simple_jiffys` supplies console progress, program completion and the shared `swap` generic. |
| `testing/` | The `simple_test_utils` assertions, suite reports, fixed seeds and fixture directories. Each module's `*_tester.f90` lives beside the module it exercises. |

The fast gate exercises utilities through `unit_core`, `unit_numerics`, `unit_parallel` and
other area suites. The platform test `simple_test_exec test=forked_process` exercises child
lifecycles and memory monitoring across a fork.
