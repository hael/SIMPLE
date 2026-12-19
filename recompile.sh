#!/bin/bash
# Incremental build. Keep the existing CMake configuration and installed dependencies.
source "$(dirname "$0")/scripts/simple_build.sh" || exit $?
simple_build incremental "$@"
