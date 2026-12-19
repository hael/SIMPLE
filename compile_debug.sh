#!/bin/bash
# Clean Debug build with optional floating-point traps.
source "$(dirname "$0")/scripts/simple_build.sh" || exit $?
simple_build debug "$@"
