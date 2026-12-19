#!/bin/bash
# Clean Release build with the NICE web interface.
source "$(dirname "$0")/scripts/simple_build.sh" || exit $?
simple_build gui "$@"
