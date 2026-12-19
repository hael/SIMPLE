#!/bin/bash
# Clean Release build. Use recompile.sh to keep the existing build directory.
source "$(dirname "$0")/scripts/simple_build.sh" || exit $?
simple_build clean "$@"
