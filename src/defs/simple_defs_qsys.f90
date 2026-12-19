!@descr: bounds and codes of the resident lanes of the local queue: frames, lane descriptors, shutdown timing
module simple_defs_qsys
implicit none

integer,          parameter :: RESIDENT_MAX_FRAME_BYTES      = 65536 ! a frame's payload, whatever the operating system's pipe capacity
integer,          parameter :: RESIDENT_MAX_COMMAND_CHARS    = 8192  ! a private command: the private parser's line length
integer,          parameter :: RESIDENT_MAX_COMMAND_ARGS     = 100   ! a private command: the private parser's argument count
integer,          parameter :: RESIDENT_MAX_LOG_CHARS        = 4096  ! a part's log path
integer,          parameter :: RESIDENT_MAX_ALLOC_CHARS      = 4096  ! a part's allocation record as text
integer,          parameter :: RESIDENT_LANE_FD_IN           = 3     ! the descriptor a lane reads its JOB and STOP frames from
integer,          parameter :: RESIDENT_LANE_FD_OUT          = 4     ! the descriptor a lane writes its READY and DONE frames to
integer,          parameter :: RESIDENT_PARENT_CHECK_MS      = 250   ! how often a lane checks that its master is still its parent
integer,          parameter :: RESIDENT_TERM_GRACE_MS        = 2000  ! SIGTERM to SIGKILL for a lane the master stops
integer,          parameter :: RESIDENT_READY_TIMEOUT_MS     = 60000 ! the longest a master waits for its lanes' READY
integer,          parameter :: RESIDENT_SEND_TIMEOUT_MS      = 10000 ! the longest a master waits to finish writing a frame
integer,          parameter :: RESIDENT_POLL_MS              = 250   ! the scheduler's longest wait between two looks at its lanes
integer,          parameter :: RESIDENT_ORPHAN_EXIT_CODE     = 75    ! a lane whose master is gone exits with this status
integer,          parameter :: RESIDENT_SHUTDOWN_DEADLINE_MS = 10000 ! the supervised shutdown tests: every lane gone this long after the cause
character(len=*), parameter :: RESIDENT_PART_LOG_FBODY       = 'RESIDENT_PART_' ! a part's log on a lane: <body><part>.log
character(len=*), parameter :: RESIDENT_BENCH_FAMILY         = 'QSYS_RESIDENT'  ! the bench report family of the resident passes
! the frames
integer,          parameter :: RESIDENT_FRAME_READY = 1, RESIDENT_FRAME_JOB = 2, RESIDENT_FRAME_DONE = 3, RESIDENT_FRAME_STOP = 4
! a DONE's status: the part ran and declared itself finished, its command was refused unrun, or it returned
! without declaring itself finished
integer,          parameter :: RESIDENT_JOB_OK = 0, RESIDENT_JOB_REJECTED = 1, RESIDENT_JOB_UNDECLARED = 2

end module simple_defs_qsys
