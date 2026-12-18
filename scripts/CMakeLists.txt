
find_package(Perl REQUIRED)

# Two generated records, rebuilt whenever their inputs change and not committed (.gitignore):
# the code map (scripts/generate_codeoverview.pl) and the test inventory
# (scripts/test_review_dossier.py, from the sources and the hand-written, committed review record
# AI_notes/notes/completed/test_review_record.md, the closed record of the test review).
#  - Each is written in the build tree and copied into AI_notes/specification/ only when its content differs, so an
#    unchanged record keeps its timestamp and nothing downstream reruns; a stamp in the build tree
#    marks the run.
#  - Each is also made at configure time when it is missing (a fresh clone): the inventory's inputs
#    are a CONFIGURE_DEPENDS glob over AI_notes/, and a file that first appears there during the build
#    makes the next make (the install after the fast gate) report a GLOB mismatch, reconfigure and
#    rescan the whole tree.
#  - The inventory reads the documentation, the code map among it, so it waits for the map.
set(SIMPLE_CODE_MAP       "${CMAKE_SOURCE_DIR}/AI_notes/specification/code_base_map.md")
set(SIMPLE_TEST_INVENTORY "${CMAKE_SOURCE_DIR}/AI_notes/specification/test_inventory.md")
set(SIMPLE_TEST_RECORD    "${CMAKE_SOURCE_DIR}/AI_notes/notes/completed/test_review_record.md")
set(SIMPLE_CODE_MAP_CMD "${PERL_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/scripts/generate_codeoverview.pl"
  --quiet --root "${CMAKE_SOURCE_DIR}" --out)
set(SIMPLE_TEST_INVENTORY_CMD "${Python3_EXECUTABLE}" "${CMAKE_SOURCE_DIR}/scripts/test_review_dossier.py"
  --inventory-only --quiet --record "${SIMPLE_TEST_RECORD}" --inventory)
if(NOT EXISTS "${SIMPLE_CODE_MAP}")
  execute_process(COMMAND ${SIMPLE_CODE_MAP_CMD} "${SIMPLE_CODE_MAP}" OUTPUT_QUIET)
endif()
if(NOT EXISTS "${SIMPLE_TEST_INVENTORY}")
  execute_process(COMMAND ${SIMPLE_TEST_INVENTORY_CMD} "${SIMPLE_TEST_INVENTORY}" OUTPUT_QUIET)
endif()

file(GLOB_RECURSE SIMPLE_CODE_MAP_INPUTS CONFIGURE_DEPENDS
  LIST_DIRECTORIES false
  "${CMAKE_SOURCE_DIR}/src/*.f90"
  "${CMAKE_SOURCE_DIR}/src/*.F90"
  "${CMAKE_SOURCE_DIR}/src/*.inf"
  "${CMAKE_SOURCE_DIR}/production/*.f90"
  "${CMAKE_SOURCE_DIR}/production/*.F90"
  "${CMAKE_SOURCE_DIR}/production/*.inf"
  "${CMAKE_SOURCE_DIR}/scripts/*.f90"
  "${CMAKE_SOURCE_DIR}/scripts/*.F90"
  "${CMAKE_SOURCE_DIR}/scripts/*.inf"
)
set(SIMPLE_CODE_MAP_BUILD "${CMAKE_CURRENT_BINARY_DIR}/code_base_map.md")
set(SIMPLE_CODE_MAP_STAMP "${CMAKE_CURRENT_BINARY_DIR}/code_base_map.stamp")
add_custom_command(
  OUTPUT "${SIMPLE_CODE_MAP_STAMP}"
  COMMAND ${SIMPLE_CODE_MAP_CMD} "${SIMPLE_CODE_MAP_BUILD}"
  COMMAND "${CMAKE_COMMAND}" -E copy_if_different "${SIMPLE_CODE_MAP_BUILD}" "${SIMPLE_CODE_MAP}"
  COMMAND "${CMAKE_COMMAND}" -E touch "${SIMPLE_CODE_MAP_STAMP}"
  DEPENDS
    "${CMAKE_SOURCE_DIR}/scripts/generate_codeoverview.pl"
    ${SIMPLE_CODE_MAP_INPUTS}
  COMMENT "Regenerating the SIMPLE codebase map"
  VERBATIM
)
add_custom_target(generate_codebase_map ALL DEPENDS "${SIMPLE_CODE_MAP_STAMP}")

file(GLOB_RECURSE SIMPLE_TEST_INVENTORY_INPUTS CONFIGURE_DEPENDS
  LIST_DIRECTORIES false
  "${CMAKE_SOURCE_DIR}/src/*.f90"
  "${CMAKE_SOURCE_DIR}/production/*.f90"
  "${CMAKE_SOURCE_DIR}/scripts/*.py"
  "${CMAKE_SOURCE_DIR}/scripts/*.pl"
  "${CMAKE_SOURCE_DIR}/scripts/*.sh"
  "${CMAKE_SOURCE_DIR}/AI_notes/*.md"
  "${CMAKE_SOURCE_DIR}/AI_notes/*.txt"
  "${CMAKE_SOURCE_DIR}/docs/*.md"
  "${CMAKE_SOURCE_DIR}/docs/*.txt"
  "${CMAKE_SOURCE_DIR}/.github/*.yml"
  "${CMAKE_SOURCE_DIR}/.github/*.yaml"
  "${CMAKE_SOURCE_DIR}/.github/*.md"
  "${CMAKE_SOURCE_DIR}/nice/*.md"
  "${CMAKE_SOURCE_DIR}/nice/*.txt"
  "${CMAKE_SOURCE_DIR}/nice/*.yml"
  "${CMAKE_SOURCE_DIR}/nice/*.yaml"
)
list(REMOVE_ITEM SIMPLE_TEST_INVENTORY_INPUTS "${SIMPLE_TEST_INVENTORY}")
set(SIMPLE_TEST_INVENTORY_BUILD "${CMAKE_CURRENT_BINARY_DIR}/test_inventory.md")
set(SIMPLE_TEST_INVENTORY_STAMP "${CMAKE_CURRENT_BINARY_DIR}/test_inventory.stamp")
add_custom_command(
  OUTPUT "${SIMPLE_TEST_INVENTORY_STAMP}"
  COMMAND ${SIMPLE_TEST_INVENTORY_CMD} "${SIMPLE_TEST_INVENTORY_BUILD}"
  COMMAND "${CMAKE_COMMAND}" -E copy_if_different "${SIMPLE_TEST_INVENTORY_BUILD}" "${SIMPLE_TEST_INVENTORY}"
  COMMAND "${CMAKE_COMMAND}" -E touch "${SIMPLE_TEST_INVENTORY_STAMP}"
  DEPENDS
    "${CMAKE_SOURCE_DIR}/scripts/test_review_dossier.py"
    "${CMAKE_SOURCE_DIR}/production/CMakeLists.txt"
    "${SIMPLE_TEST_RECORD}"
    ${SIMPLE_TEST_INVENTORY_INPUTS}
  COMMENT "Regenerating the SIMPLE test inventory"
  VERBATIM
)
add_custom_target(generate_test_inventory ALL DEPENDS "${SIMPLE_TEST_INVENTORY_STAMP}")
add_dependencies(generate_test_inventory generate_codebase_map)

# The user utilities of scripts/tools/ install flat into <prefix>/scripts, which add2.*rc already put on
# PATH, so moving them in the source tree changes nothing for an installed tree.
install(DIRECTORY  ${CMAKE_CURRENT_SOURCE_DIR}
  DESTINATION  ${CMAKE_INSTALL_PREFIX}
  CONFIGURATIONS DEBUG|RELEASE
  PATTERN "*.txt"     EXCLUDE
  PATTERN "*.env"     EXCLUDE
  PATTERN "tools"     EXCLUDE
  PATTERN "*.pl"
    PERMISSIONS OWNER_EXECUTE OWNER_WRITE OWNER_READ GROUP_EXECUTE GROUP_READ WORLD_EXECUTE WORLD_READ
  PATTERN "*.py"
    PERMISSIONS OWNER_EXECUTE OWNER_WRITE OWNER_READ GROUP_EXECUTE GROUP_READ WORLD_EXECUTE WORLD_READ
  PATTERN "*.sh"
    PERMISSIONS OWNER_EXECUTE OWNER_WRITE OWNER_READ GROUP_EXECUTE GROUP_READ WORLD_EXECUTE WORLD_READ
  )
install(DIRECTORY  ${CMAKE_CURRENT_SOURCE_DIR}/tools/
  DESTINATION  ${CMAKE_INSTALL_PREFIX}/scripts
  CONFIGURATIONS DEBUG|RELEASE
  PATTERN "*.pl"
    PERMISSIONS OWNER_EXECUTE OWNER_WRITE OWNER_READ GROUP_EXECUTE GROUP_READ WORLD_EXECUTE WORLD_READ
  PATTERN "*.py"
    PERMISSIONS OWNER_EXECUTE OWNER_WRITE OWNER_READ GROUP_EXECUTE GROUP_READ WORLD_EXECUTE WORLD_READ
  PATTERN "*.sh"
    PERMISSIONS OWNER_EXECUTE OWNER_WRITE OWNER_READ GROUP_EXECUTE GROUP_READ WORLD_EXECUTE WORLD_READ
  )

# The Fortran language server for Claude Code: fortls in a virtual environment of the build tree, its
# configuration and a one-plugin marketplace (fortls-lsp@simple-build) written here with this tree's
# paths, and the plugin registered for the checkout by cmake/InstallFortls.cmake (target fortls).
if(FORTLS)
  set(FORTLS_VENV        "${CMAKE_BINARY_DIR}/tools/fortls")
  set(FORTLS_MARKETPLACE "${CMAKE_BINARY_DIR}/claude-plugins")
  set(FORTLS_PLUGIN      "${FORTLS_MARKETPLACE}/fortls-lsp")
  file(WRITE "${CMAKE_BINARY_DIR}/fortls.json" "{
  \"source_dirs\": [\"${CMAKE_SOURCE_DIR}/src/**\", \"${CMAKE_SOURCE_DIR}/production\", \"${CMAKE_BINARY_DIR}/lib/simple\"],
  \"excl_paths\": [\"${CMAKE_BINARY_DIR}/**/CMakeFiles/**\"],
  \"include_dirs\": [\"${CMAKE_SOURCE_DIR}/src/inc\"],
  \"pp_suffixes\": [\".f90\"],
  \"incl_suffixes\": [\".inc\"],
  \"pp_defs\": {},
  \"lowercase_intrinsics\": true,
  \"hover_signature\": true,
  \"use_signature_help\": true,
  \"disable_autoupdate\": true,
  \"nthreads\": 8
}
")
  file(WRITE "${FORTLS_MARKETPLACE}/.claude-plugin/marketplace.json" "{
  \"name\": \"simple-build\",
  \"owner\": { \"name\": \"SIMPLE\" },
  \"plugins\": [ { \"name\": \"fortls-lsp\", \"source\": \"./fortls-lsp\",
                 \"description\": \"Fortran code intelligence for SIMPLE through fortls\" } ]
}
")
  file(WRITE "${FORTLS_PLUGIN}/.claude-plugin/plugin.json" "{
  \"name\": \"fortls-lsp\",
  \"version\": \"1.0.0\",
  \"description\": \"Fortran code intelligence for SIMPLE through fortls: diagnostics after edits, definitions and references by symbol\"
}
")
  file(WRITE "${FORTLS_PLUGIN}/.lsp.json" "{
  \"fortls\": {
    \"command\": \"${FORTLS_VENV}/bin/fortls\",
    \"args\": [\"--config\", \"${CMAKE_BINARY_DIR}/fortls.json\", \"--disable_autoupdate\"],
    \"extensionToLanguage\": { \".f90\": \"fortran\", \".F90\": \"fortran\", \".inc\": \"fortran\" }
  }
}
")
  add_custom_target(fortls ALL
    COMMAND "${CMAKE_COMMAND}" -DPYTHON=${Python3_EXECUTABLE} -DVENV=${FORTLS_VENV}
            -DMARKETPLACE=${FORTLS_MARKETPLACE} -DSOURCE_DIR=${CMAKE_SOURCE_DIR}
            -P "${CMAKE_SOURCE_DIR}/cmake/InstallFortls.cmake"
    COMMENT "Fortran language server (fortls) for Claude Code"
    VERBATIM
  )
endif()
