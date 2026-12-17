# production/CMakeLists.txt
#
# Build production executables and (optionally) tests.

# ------------------------------------------------------------------------------
# Main executables
# ------------------------------------------------------------------------------
set(SIMPLE_EXE          simple_exec)
set(SIMPLE_TEST_EXE     simple_test_exec)
set(SINGLE_EXE          single_exec)
set(STREAM_EXE          simple_stream)
set(SIMPLE_PRIVATE_EXE  simple_private_exec)
set(SIMPLE_WORKER_EXE   simple_persistent_worker)
set(SIMPLE_VIEWER_EXE   simple_viewer)

add_executable(${SIMPLE_EXE}
    "${CMAKE_CURRENT_SOURCE_DIR}/simple_exec.f90")
add_executable(${SINGLE_EXE}
    "${CMAKE_CURRENT_SOURCE_DIR}/single_exec.f90")
add_executable(${STREAM_EXE}
    "${CMAKE_CURRENT_SOURCE_DIR}/simple_stream.f90")
add_executable(${SIMPLE_PRIVATE_EXE}
    "${CMAKE_CURRENT_SOURCE_DIR}/simple_private_exec.f90"
    "${CMAKE_CURRENT_SOURCE_DIR}/simple_private_exec_driver.f90")
add_executable(${SIMPLE_WORKER_EXE}
    "${CMAKE_CURRENT_SOURCE_DIR}/simple_persistent_worker.f90")

set(SIMPLE_EXECUTABLES
    ${SIMPLE_EXE}
    ${SINGLE_EXE}
    ${STREAM_EXE}
    ${SIMPLE_PRIVATE_EXE}
    ${SIMPLE_WORKER_EXE}
)

# simple_viewer runs SIMPLE's GTK windows: built only with USE_GTK=ON (its library sources are
# filtered out in src/ otherwise)
if(USE_GTK)
    add_executable(${SIMPLE_VIEWER_EXE}
        "${CMAKE_CURRENT_SOURCE_DIR}/simple_viewer.f90")
    list(APPEND SIMPLE_EXECUTABLES ${SIMPLE_VIEWER_EXE})
endif()

# simple_test_exec is the one test executable: built only with BUILD_TESTS=ON
# (its library sources are filtered out in src/ otherwise).
if(BUILD_TESTS)
    add_executable(${SIMPLE_TEST_EXE}
        "${CMAKE_CURRENT_SOURCE_DIR}/simple_test_exec.f90")
    list(APPEND SIMPLE_EXECUTABLES ${SIMPLE_TEST_EXE})
endif()

foreach(exe IN LISTS SIMPLE_EXECUTABLES)
    set_target_properties(${exe} PROPERTIES
        LINKER_LANGUAGE Fortran
    )
    if(USE_COARRAYS AND exe STREQUAL SIMPLE_PRIVATE_EXE)
        set_target_properties(${exe} PROPERTIES
            Fortran_MODULE_DIRECTORY "${SIMPLE_COARRAY_MODULE_DIRECTORY}"
        )
        target_link_libraries(${exe}
            PRIVATE
                ${SIMPLE_COARRAYLIB}
                ${SIMPLE_LIBRARIES}
        )
    else()
        target_link_libraries(${exe}
            PRIVATE
                ${SIMPLELIB}
                ${SIMPLE_LIBRARIES}
        )
    endif()
    if( USE_OPENMP )
      target_link_options(${exe} PUBLIC -fopenmp)
    endif()
endforeach()

# GTK code in the library is reached from simple_viewer (select2D, pick_positions) and the GTK tester:
# the two executables that link GTK, and only with USE_GTK=ON
if(USE_GTK)
    target_link_libraries(${SIMPLE_VIEWER_EXE} PRIVATE ${SIMPLE_GTK_LIBRARIES})
    if(BUILD_TESTS)
        target_link_libraries(${SIMPLE_TEST_EXE} PRIVATE ${SIMPLE_GTK_LIBRARIES})
    endif()
endif()

install(TARGETS ${SIMPLE_EXECUTABLES}
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
)

# ------------------------------------------------------------------------------
# Complete UI JSON validation
# ------------------------------------------------------------------------------
# The UI descriptor is a client contract.  Regenerate and validate the complete
# emitted registry, and the stream launcher of simple_private_exec against it,
# whenever simple_exec or simple_private_exec is rebuilt, independently of the
# optional CTest suite. Use the serial front end so metadata validation does not
# initialize an optional coarray/MPI runtime.
set(UI_JSON_VALIDATION_OUTPUT "${CMAKE_CURRENT_BINARY_DIR}/simple_ui.json")
set(UI_JSON_VALIDATION_STAMP "${CMAKE_CURRENT_BINARY_DIR}/simple_ui.json.valid")
add_custom_command(
  OUTPUT "${UI_JSON_VALIDATION_STAMP}"
  COMMAND "${Python3_EXECUTABLE}"
    "${CMAKE_CURRENT_SOURCE_DIR}/validate_complete_ui_json.py"
    --executable "$<TARGET_FILE:${SIMPLE_EXE}>"
    --launcher-executable "$<TARGET_FILE:${SIMPLE_PRIVATE_EXE}>"
    --output "${UI_JSON_VALIDATION_OUTPUT}"
    --stamp "${UI_JSON_VALIDATION_STAMP}"
  DEPENDS
    ${SIMPLE_EXE}
    ${SIMPLE_PRIVATE_EXE}
    "${CMAKE_CURRENT_SOURCE_DIR}/validate_complete_ui_json.py"
  BYPRODUCTS "${UI_JSON_VALIDATION_OUTPUT}"
  COMMENT "Generating and validating the complete UI JSON registry"
  VERBATIM
)
add_custom_target(validate_complete_ui_json ALL
  DEPENDS "${UI_JSON_VALIDATION_STAMP}"
)

# The stream interface is a reviewed acquisition-facing screen: the stream
# programs' descriptors (stream_ui_contract.json) and the launcher written by
# hand for prg=print_ui_stream (stream_launcher_contract.json), which every
# build checks against the descriptors. Its exact snapshot is deliberately opt-in: ordinary builds verify valid JSON without
# blocking routine wording or layout work on a separate approval step.
set(STREAM_UI_CONTRACT_OUTPUT "${CMAKE_CURRENT_BINARY_DIR}/simple_stream_ui_contract.json")
set(STREAM_UI_CONTRACT_STAMP "${CMAKE_CURRENT_BINARY_DIR}/simple_stream_ui_contract.valid")
set(STREAM_UI_CONTRACT_UPDATE_STAMP "${CMAKE_CURRENT_BINARY_DIR}/simple_stream_ui_contract.updated")
set(STREAM_UI_CONTRACT_REFERENCE "${CMAKE_CURRENT_SOURCE_DIR}/stream_ui_contract.json")
add_custom_command(
  OUTPUT "${STREAM_UI_CONTRACT_STAMP}"
  COMMAND "${Python3_EXECUTABLE}"
    "${CMAKE_CURRENT_SOURCE_DIR}/validate_complete_ui_json.py"
    --executable "$<TARGET_FILE:${SIMPLE_PRIVATE_EXE}>"
    --output "${STREAM_UI_CONTRACT_OUTPUT}"
    --stamp "${STREAM_UI_CONTRACT_STAMP}"
    --check-stream-contract
  DEPENDS
    ${SIMPLE_PRIVATE_EXE}
    "${CMAKE_CURRENT_SOURCE_DIR}/validate_complete_ui_json.py"
    "${STREAM_UI_CONTRACT_REFERENCE}"
    "${CMAKE_CURRENT_SOURCE_DIR}/stream_launcher_contract.json"
  BYPRODUCTS "${STREAM_UI_CONTRACT_OUTPUT}"
  COMMENT "Reviewing the stream UI snapshot"
  VERBATIM
)
add_custom_target(validate_stream_ui_contract
  DEPENDS "${STREAM_UI_CONTRACT_STAMP}"
)
add_custom_target(update_stream_ui_contract
  COMMAND "${Python3_EXECUTABLE}"
    "${CMAKE_CURRENT_SOURCE_DIR}/validate_complete_ui_json.py"
    --executable "$<TARGET_FILE:${SIMPLE_PRIVATE_EXE}>"
    --output "${STREAM_UI_CONTRACT_OUTPUT}"
    --stamp "${STREAM_UI_CONTRACT_UPDATE_STAMP}"
    --update-stream-contract
  DEPENDS
    ${SIMPLE_PRIVATE_EXE}
    "${CMAKE_CURRENT_SOURCE_DIR}/validate_complete_ui_json.py"
  COMMENT "Updating the reviewed stream UI JSON reference"
  VERBATIM
)

# ------------------------------------------------------------------------------
# UI display-default audit
# ------------------------------------------------------------------------------
# This is intentionally opt-in: it is review evidence, not a runtime artifact,
# and it reports ambiguities for human resolution without failing normal builds.
set(UI_DEFAULT_AUDIT_JSON "${CMAKE_CURRENT_BINARY_DIR}/simple_ui_default_audit.json")
set(UI_DEFAULT_AUDIT_MARKDOWN "${CMAKE_CURRENT_BINARY_DIR}/simple_ui_default_audit.md")
add_custom_command(
  OUTPUT "${UI_DEFAULT_AUDIT_JSON}" "${UI_DEFAULT_AUDIT_MARKDOWN}"
  COMMAND "${Python3_EXECUTABLE}"
    "${CMAKE_SOURCE_DIR}/scripts/default_audit.py"
    --source-root "${CMAKE_SOURCE_DIR}"
    --ui-executable "$<TARGET_FILE:${SIMPLE_PRIVATE_EXE}>"
    --output-json "${UI_DEFAULT_AUDIT_JSON}"
    --output-markdown "${UI_DEFAULT_AUDIT_MARKDOWN}"
  DEPENDS
    ${SIMPLE_PRIVATE_EXE}
    "${CMAKE_SOURCE_DIR}/scripts/default_audit.py"
    "${CMAKE_SOURCE_DIR}/scripts/house/fsrc.py"
  COMMENT "Generating UI display-default audit report"
  VERBATIM
)
add_custom_target(audit_ui_defaults
  DEPENDS "${UI_DEFAULT_AUDIT_JSON}" "${UI_DEFAULT_AUDIT_MARKDOWN}"
)

# ------------------------------------------------------------------------------
# Tests  (doc/refactoring_notes/completed/uniform_test_environment_refactoring.md)
# ------------------------------------------------------------------------------
# Two gates behind one front door, simple_test_exec:
#   fast         runs on every compile_*.sh build under a 60 s budget
#   library      nightly, one process per coherent part of the library
#   highlevel    only by explicit CTest command; long simulated workflows
#   platform     coarray/MPI/socket/child-process cases, own launcher
# Every registration has a label, a timeout, its own working directory under
# build/test_runs/<name>, an explicit OMP_NUM_THREADS and the environment the
# SIMPLE runtime reads (SIMPLE_PATH, SIMPLE_QSYS, SIMPLE_EMAIL, PATH to the
# installed bin/). A CTest entry is an isolation unit, not an assertion:
# checks grow inside existing suites, and a new process needs a reason here
# and a raised SIMPLE_CTEST_BUDGET. The fast label as a whole must stay
# under 60 s of real time (scripts/run_fast_gate.sh, scripts/simple_check.py ctest_budget); there is no per-entry
# time rule.
if(BUILD_TESTS)
  enable_testing()

  # ---- registration helper -------------------------------------------------
  # simple_add_test(<name> <label> <timeout> <omp_threads> [RUN_SERIAL] [PROCESSORS <n>] COMMAND <args...>)
  # registers `simple_test_exec <args...>` (or the given launcher) with the
  # properties every entry must carry.
  set(SIMPLE_TEST_RUNS_DIR "${CMAKE_BINARY_DIR}/test_runs")
  # The seed is not part of the environment: simple_test_exec fixes SIMPLE_SEED
  # for its own process (fix_test_seed in simple_test_utils), so a run by hand
  # draws what a CTest run draws.
  set(SIMPLE_TEST_ENV
    "SIMPLE_PATH=${CMAKE_INSTALL_PREFIX}"
    "SIMPLE_QSYS=local"
    "SIMPLE_EMAIL=test@localhost"
    "GFORTRAN_UNBUFFERED_ALL=y"
  )
  # RUN_SERIAL: the entry runs alone; PROCESSORS <n>: it reserves n of the -j slots, so
  # ctest -L highlevel -j 24 packs the entries by their peak CPU reservations (the test registry's
  # ncpu, which scripts/simple_check.py test_registry holds them to)
  function(simple_add_test name label timeout nthr)
    cmake_parse_arguments(ARG "RUN_SERIAL" "PROCESSORS" "COMMAND" ${ARGN})
    file(MAKE_DIRECTORY "${SIMPLE_TEST_RUNS_DIR}/${name}")
    add_test(NAME ${name}
      COMMAND ${ARG_COMMAND}
      WORKING_DIRECTORY "${SIMPLE_TEST_RUNS_DIR}/${name}"
    )
    set_tests_properties(${name} PROPERTIES
      LABELS "${label}"
      TIMEOUT ${timeout}
      ENVIRONMENT "OMP_NUM_THREADS=${nthr};${SIMPLE_TEST_ENV}"
      ENVIRONMENT_MODIFICATION "PATH=path_list_prepend:${CMAKE_INSTALL_PREFIX}/${CMAKE_INSTALL_BINDIR};PATH=path_list_prepend:${CMAKE_INSTALL_PREFIX}/scripts"
    )
    if(ARG_RUN_SERIAL)
      set_tests_properties(${name} PROPERTIES RUN_SERIAL TRUE)
    endif()
    if(ARG_PROCESSORS)
      set_tests_properties(${name} PROPERTIES PROCESSORS ${ARG_PROCESSORS})
    endif()
  endfunction()

  # ---- the fast gate ------------------------------------------------------
  # Fifteen area suites over the unit tests, one process each, label `fast`;
  # every sub-suite asserts through simple_test_utils, is localhost-only and
  # runs on one thread (plan, section 5.1). `units` runs all of them in one
  # process as a developer convenience and is not registered: the entries
  # below are the gate. Measured 2026-10-19 on the 24-core test machine (Debug, 1 thread each,
  # twelve at a time): the fifteen together 11.6 s; the longest, unit_pftc_align2D3D, 11.6 s.
  foreach(_area IN ITEMS core ori image numerics project motion ui ipc reconstruction pftc_align2D3D cart_align3D heterogeneity parallel single stream)
    # An explicit TIMEOUT overrides ctest --timeout; keep this in sync with
    # run_fast_gate.sh so slower/shared hosts get the intended 600 s deadline.
    simple_add_test(unit_${_area} fast 600 1
      COMMAND $<TARGET_FILE:${SIMPLE_TEST_EXE}> test=unit_${_area})
    # Thread-consistency tests override the default team size. Bound their teams
    # so parallel suites fit shared-host thread quotas; the BLAS follows the
    # OpenMP thread count and needs no variable of its own.
    set_property(TEST unit_${_area} APPEND PROPERTY ENVIRONMENT
      "OMP_WAIT_POLICY=PASSIVE"
      "OMP_THREAD_LIMIT=4"
    )
  endforeach()

  # ---- library suites (nightly) --------------------------------------------
  # One process per coherent part of the library, label `library`, the same
  # runner and assertions as the fast gate without its 60 s budget (plan,
  # section 5.2.1). lib_reconstruction: half-set PCG solves against gridding
  # at box 24, minutes on one thread. Review verdict 2026-09-23 (plan,
  # section 9.7, reconstruction).
  simple_add_test(lib_reconstruction library 3600 8 RUN_SERIAL
    COMMAND $<TARGET_FILE:${SIMPLE_TEST_EXE}> test=lib_reconstruction)
  # lib_cart_align3D: 1 000 simulated 1JYX particles at box 144 refined by
  # the Cartesian pose refiner under both objectives at 8 and 4 A, and
  # reconstructed; the fixture files are removed. Review verdict 2026-09-23
  # (plan, section 9.7, pose).
  simple_add_test(lib_cart_align3D library 7200 8 RUN_SERIAL
    COMMAND $<TARGET_FILE:${SIMPLE_TEST_EXE}> test=lib_cart_align3D)
  # lib_polar_matching: the dense table's fill on the matching device's stand-in
  # against its block fill (one to three states), the double-precision reference
  # against the host, and with a usable GPU the device's stages against the
  # reference over crops, states, transfer functions and rotation counts; too
  # heavy for the fast gate, which keeps one case of each.
  simple_add_test(lib_polar_matching library 3600 8 RUN_SERIAL
    COMMAND $<TARGET_FILE:${SIMPLE_TEST_EXE}> test=lib_polar_matching)
  # lib_heterogeneity: project-backed two-state flex_pca application phantom,
  # deconvolution of 20 000 particles at realistic noise, the PCG M-step operator
  # at box 64 against the exact Gram, and the twelve-setting PCG solve sweep.
  # Review verdict 2026-09-23 (plan, section 9.7, heterogeneity).
  simple_add_test(lib_heterogeneity library 3600 8 RUN_SERIAL
    COMMAND $<TARGET_FILE:${SIMPLE_TEST_EXE}> test=lib_heterogeneity)
  # lib_single: molecular pdb2mrc coverage and full-particle atomic density fits.
  # The longer nanoparticle atom-statistics pipeline is an explicit highlevel entry.
  simple_add_test(lib_single library 7200 8 RUN_SERIAL
    COMMAND $<TARGET_FILE:${SIMPLE_TEST_EXE}> test=lib_single)
  # lib_stream: in-process stream tests only. Worker-backed chain workflows
  # are the separate high-level stream_chains entry below.
  simple_add_test(lib_stream library 7200 1 RUN_SERIAL
    COMMAND $<TARGET_FILE:${SIMPLE_TEST_EXE}> test=lib_stream)
  # rec3D_solve: the gated stages of the PCG reconstruction operator on a phantom (operator identities,
  # kernels, streamed and raw accumulation, envelope, symmetry, mass, crop, ML prior, observation
  # parity, support): a library suite of seconds, relabelled from highlevel by the test-suite truth
  # plan (2026-10-18), not a workflow.
  simple_add_test(rec3D_solve library 3600 8 RUN_SERIAL
    COMMAND $<TARGET_FILE:${SIMPLE_TEST_EXE}> test=rec3D_solve)
  # rec3D_frac_update: the PCG fractional-update gates (additivity of the reconstruction sums, the
  # continuation weighting, full-mass preservation, replay) on a project of known inputs the
  # multi-state fixture builds; it needed a user's project before the test-suite truth plan
  # (2026-10-18) made it hermetic.
  simple_add_test(rec3D_frac_update library 3600 8 RUN_SERIAL
    COMMAND $<TARGET_FILE:${SIMPLE_TEST_EXE}> test=rec3D_frac_update nthr=8)

  # ---- high-level gates (explicit CTest runs only) --------------------------
  # These workflows use generated data and quantitative output gates. The
  # simulated suites and single workflow register the final map to known truth
  # and check dimensions, sampling, whole-volume correlation, and masked FSC.
  # Each owns the machine: RUN_SERIAL, an OpenMP team, and it may start
  # simple_exec / simple_private_exec workers, hence PATH and SIMPLE_PATH above.
  # These entries are deliberately excluded from scripts/run_fast_gate.sh,
  # which selects only the `fast` label during compilation/installation. Run
  # them explicitly with: ctest -L highlevel --output-on-failure
  # Each is a row of the test registry (src/main/commanders/test/
  # simple_test_registry.f90), which simple_test_exec test=nightly and
  # test=profile run; scripts/simple_check.py test_registry keeps the name, command
  # line, timeout and thread count of the two equal.
  simple_add_test(mini_stream_6vxx highlevel 7200 8 PROCESSORS 2
    COMMAND $<TARGET_FILE:${SIMPLE_TEST_EXE}> test=mini_stream suite=6vxx)
  simple_add_test(mini_stream_1jxy highlevel 7200 8 PROCESSORS 3
    COMMAND $<TARGET_FILE:${SIMPLE_TEST_EXE}> test=mini_stream suite=1jxy)
  simple_add_test(simulated_workflow_6vxx highlevel 7200 1 PROCESSORS 2
    COMMAND $<TARGET_FILE:${SIMPLE_TEST_EXE}> test=simulated_workflow suite=6vxx)
  # The FCC Pt, random-site FCC Pt/Ni and wurtzite CdSe fixtures are independent
  # workflows and therefore receive isolated working directories and verdicts.
  # fcc runs trajectory_solve3D and checks that its gates lose at most 5% of the
  # frames; alloy and wurtzite run the stages by hand with
  # the atomicity-prior refinement, so both forms stay covered.
  simple_add_test(single_workflow_fcc highlevel 7200 1 PROCESSORS 2
    COMMAND $<TARGET_FILE:${SIMPLE_TEST_EXE}> test=single_workflow suite=fcc smpd=0.358)
  simple_add_test(single_workflow_alloy highlevel 7200 1 PROCESSORS 2
    COMMAND $<TARGET_FILE:${SIMPLE_TEST_EXE}> test=single_workflow suite=alloy smpd=0.358)
  simple_add_test(single_workflow_wurtzite highlevel 7200 1 PROCESSORS 2
    COMMAND $<TARGET_FILE:${SIMPLE_TEST_EXE}> test=single_workflow suite=wurtzite smpd=0.358)
  # reproject + simulate_particles on the embedded 6VXX volume; the only
  # explicit high-level run of either commander (simulated_workflow uses simulate_movie).
  # Review verdict 2026-09-23 (plan, section 9.7, highlevel).
  simple_add_test(simulate_particles highlevel 3600 8 PROCESSORS 8
    COMMAND $<TARGET_FILE:${SIMPLE_TEST_EXE}> test=simulate_particles nthr=8)
  # solve3D_addon end to end on its own simulated particles of a
  # symmetry-broken 6VXX map: solve3D on a seeded subset (the frozen
  # solution), then the add-on on all of them, checked against the simulation
  # truth and the base run. Its own entry by owner decision (2026-09-26): an
  # independent workflow, not an extension of simulate_particles.
  simple_add_test(solve3D_addon highlevel 7200 8 PROCESSORS 11
    COMMAND $<TARGET_FILE:${SIMPLE_TEST_EXE}> test=solve3D_addon nthr=8)
  # continuous Cartesian pose refinement end to end (refine3D refine=cont under both
  # objectives and distributed, the refine3D_auto local modes from perturbed poses and as the
  # continuation of a polar refine3D_auto) on simulated 1JYX particles, gated on the simulation
  # truth. Its own entry by owner decision (contract C18 of the pose_cont refactoring,
  # 2026-09-30): a refinement mode independent of the polar workflows the other entries run.
  simple_add_test(cont_refine3D_1jxy highlevel 7200 8 PROCESSORS 10
    COMMAND $<TARGET_FILE:${SIMPLE_TEST_EXE}> test=cont_refine3D_1jxy nthr=8)
  # the pose student (learn_pose_student, predict_poses, the per-particle cone of refine3D
  # refine=prob_neigh prob_neigh_mode=geom) on 2 000 blob-phantom particles of the multi-state fixture:
  # the split-half protocol in miniature, gated on the machinery's contracts and the fallback's identity,
  # the reads against the truth reported. Its own entry by the owner's plan (learned_pose_state_assignment.md,
  # section 16.2 phase 4 and its file table): a route of its own programs, independent of the entries above.
  simple_add_test(pose_student highlevel 2400 8 PROCESSORS 8
    COMMAND $<TARGET_FILE:${SIMPLE_TEST_EXE}> test=pose_student nthr=8)
  # center_ptcls (a sample's few low-resolution class averages, one wide-prior pass over every particle) on
  # 2 000 simulated beta-galactosidase particles with planted shifts, gated on the program's contract,
  # the residual against the planted shifts reported (center_ptcls.md)
  simple_add_test(center_ptcls highlevel 1800 8 PROCESSORS 8
    COMMAND $<TARGET_FILE:${SIMPLE_TEST_EXE}> test=center_ptcls nthr=8)
  # validate_class_student (a solve2D teacher, the class student, center_ptcls, prediction and one dense pass) on
  # 2 000 simulated beta-galactosidase particles with planted shifts: the programs' contract gated, the reads
  # reported (completed/class_student_2D.md)
  simple_add_test(class_student highlevel 2400 8 PROCESSORS 8
    COMMAND $<TARGET_FILE:${SIMPLE_TEST_EXE}> test=class_student nthr=8)
  # particle_sieving_2 (a seed solve2D, the CNN fixture's labels, the class student in batches, greedy rounds) on
  # the same particles cut into 20 stacks: its batches, rounds and accepted particles gated, its reads reported
  # (completed/particle_sieving_2.md)
  simple_add_test(particle_sieving_2_mini highlevel 1200 8 PROCESSORS 8
    COMMAND $<TARGET_FILE:${SIMPLE_TEST_EXE}> test=particle_sieving_2_mini nthr=8)
  # the multi-state fixture (its modes, its cache, the point groups of its truths). Its own entry by
  # the ruling of 2026-10-17: these checks are not simulate_particles', whose claim and cost they changed.
  simple_add_test(state_fixture highlevel 1800 8 PROCESSORS 8
    COMMAND $<TARGET_FILE:${SIMPLE_TEST_EXE}> test=state_fixture nthr=8)
  # One deterministic multi-state assignment block from planted poses, labels and reconstructed
  # state references.  It gates the path, assignments, populations, maps, poses and negative map
  # controls, then requires the same assignments from two local workers.
  simple_add_test(multistate_assignment highlevel 1200 4 PROCESSORS 5
    COMMAND $<TARGET_FILE:${SIMPLE_TEST_EXE}> test=multistate_workflows suite=assignment nthr=4)
  simple_add_test(single_atoms_stats highlevel 3600 8 PROCESSORS 3
    COMMAND $<TARGET_FILE:${SIMPLE_TEST_EXE}> test=single_atoms_stats smpd=0.358 element=Pt)
  # the same test on the CdSe wurtzite, zincblende and rocksalt lattices of the compound selectors, whose
  # lattice lookups took the cut symbol Cd (fcc) before the repair of the species-discovery plan (section 9):
  # interior coordination and fitted lattice constant asserted; detect_atoms runs without the element (its
  # contact ceiling from the data), atoms_stats with it
  simple_add_test(single_atoms_stats_cdsew highlevel 3600 8 PROCESSORS 4
    COMMAND $<TARGET_FILE:${SIMPLE_TEST_EXE}> test=single_atoms_stats smpd=0.358 element=CdSeW)
  simple_add_test(single_atoms_stats_cdsez highlevel 3600 8 PROCESSORS 3
    COMMAND $<TARGET_FILE:${SIMPLE_TEST_EXE}> test=single_atoms_stats smpd=0.358 element=CdSeZ)
  simple_add_test(single_atoms_stats_cdser highlevel 3600 8 PROCESSORS 3
    COMMAND $<TARGET_FILE:${SIMPLE_TEST_EXE}> test=single_atoms_stats smpd=0.358 element=CdSeR)
  # species discovery (detect_atoms, then detect_atomic_species with a species list or the class count
  # free) on Pt, Pt/Ni and Pt/Al
  # particles rendered with the element kernels, judged against the generating models; its own entry by
  # the plan doc/implementation_notes/completed/species_discovery_completed.md (sections 10.4 and 10.6);
  # also the density model of detect_atoms on a Pt particle rendered by the model (atomic_density_model.md)
  simple_add_test(species_discovery highlevel 3600 8 PROCESSORS 8
    COMMAND $<TARGET_FILE:${SIMPLE_TEST_EXE}> test=species_discovery nthr=8)
  # stream preprocessing: five simulated movies through the stream's
  # preprocessing stage, which submits its jobs to the local queue; the other
  # stream stage tests moved to lib_stream, unit_project and forked_process,
  # abinitio2D_stream was retired (plan, section 9.7, stream).
  simple_add_test(stream_preproc highlevel 3600 8 PROCESSORS 2
    COMMAND $<TARGET_FILE:${SIMPLE_TEST_EXE}> test=stream_preproc)
  # Two worker-backed stream pipelines on planted two-state phantoms. The
  # movies route covers p01-p07, including initial analysis; both routes dock
  # their recovered state maps against both truths. One four-thread worker can
  # overlap the one-thread stage driver, hence five reserved processors.
  simple_add_test(stream_chains highlevel 10800 1 PROCESSORS 5
    COMMAND $<TARGET_FILE:${SIMPLE_TEST_EXE}> test=stream_chains)
  # FLEX PCA end to end on one deterministic two-state phantom: shared memory
  # versus two real local workers. Two workers times four threads fill the
  # eight processors reserved by this serial CTest entry (D1 in
  # doc/refactoring_notes/flex_refactoring_plan_2026_10_06.md). Then the
  # per-state refinement of the shared run's truth-matched states
  # (refine3D_auto state=X with the frozen FLEX weights against the hard labels,
  # flex_on_simple plan, sections 6 and 9) on eight threads: checks added to
  # this suite rather than a new process. Last, the class-average state
  # refinement on its own three-state phantom of 3 600 particles in 60 exact
  # views: cls_expansion, then refine3D_states_cavgs, gated on the planted
  # states and directions; also checks in this suite rather than a new process.
  simple_add_test(flex_pca_blobs highlevel 7200 8 PROCESSORS 9
    COMMAND $<TARGET_FILE:${SIMPLE_TEST_EXE}> test=flex_pca_blobs nthr=4)

  # ---- platform cases -------------------------------------------------------
  # Own process, own launcher; not part of the build gate.
  # forked process: real child processes polled on a clock (12.9 s of it),
  # excluded from the fast gate by decision (plan, section 4.6); its second
  # sub-suite, stream heartbeat, forks one child and reads its status as the GUI does,
  # and its third, test dispatcher, the suite runner's failing, hanging and passing children.
  simple_add_test(forked_process platform 300 1 RUN_SERIAL
    COMMAND $<TARGET_FILE:${SIMPLE_TEST_EXE}> test=forked_process)
  # Registered only when CMake has the capability and the launcher.
  if(USE_GTK)
    # GTK 3 through gtk-fortran: the cairo tile offscreen and a window that closes itself after
    # 1.5 s, skipped without a display; its own process for the GTK main loop
    simple_add_test(gtk platform 120 1 RUN_SERIAL
      COMMAND $<TARGET_FILE:${SIMPLE_TEST_EXE}> test=gtk)
  endif()
  if(USE_MLX)
    # The GPU route through MLX on this node, in a process that owns the GPU while it runs: the route, the
    # traffic, the look at the node and the polar calculator's device. Without a usable GPU it checks that
    # mlx=auto takes the CPU route and says why; `test=gpu_route mlx=yes` is the mode that fails there.
    simple_add_test(mlx platform 300 1 RUN_SERIAL
      COMMAND $<TARGET_FILE:${SIMPLE_TEST_EXE}> test=gpu_route)
  endif()
  if(USE_COARRAYS AND Coarray_CAFRUN_EXECUTABLE)
    # Capability-gated launcher suite: the coarray-enabled private executable
    # starts two images and synchronizes without exercising an MPI RMA window.
    simple_add_test(coarrays platform 60 1 RUN_SERIAL
      COMMAND "${Coarray_CAFRUN_EXECUTABLE}" -np 2 $<TARGET_FILE:${SIMPLE_PRIVATE_EXE}> --coarray-smoke)
  endif()

  # ---- process budget -------------------------------------------------------
  # A CTest entry is an isolation unit, not an assertion: checks grow inside
  # existing suites, a new process needs a stated reason, and this number only
  # goes down. Raising it is an owner decision recorded in the plan. Entries
  # that depend on a capability (gtk, mlx, coarrays) are counted only
  # when registered.
  # particle_sieving_2: a program of its own whose children are whole programs; no existing entry runs it
  # gtk: the GTK main loop and its window in a process of their own; USE_GTK only
  # (doc/implementation_notes/planned/optional_gtk_build.md, decision 8)
  set(SIMPLE_CTEST_BUDGET 47)   # 15 fast + 1 platform + 23 highlevel + 8 library
  set(_simple_expected ${SIMPLE_CTEST_BUDGET})
  if(TEST gtk)
    math(EXPR _simple_expected "${_simple_expected} + 1")
  endif()
  if(TEST mlx)
    math(EXPR _simple_expected "${_simple_expected} + 1")
  endif()
  if(TEST coarrays)
    math(EXPR _simple_expected "${_simple_expected} + 1")
  endif()
  get_property(_simple_tests DIRECTORY PROPERTY TESTS)
  list(LENGTH _simple_tests _simple_ntests)
  if(NOT _simple_ntests EQUAL _simple_expected)
    message(FATAL_ERROR "${_simple_ntests} CTest entries do not match SIMPLE_CTEST_BUDGET (${_simple_expected}): "
      "add checks to an existing suite, justify a new process in production/CMakeLists.txt, "
      "or lower the budget after an intentional consolidation")
  endif()
  message(STATUS "CTest entries:        ${_simple_ntests} (budget ${_simple_expected})")

endif()
