#!/usr/bin/env python3
"""simple_check.py -- the static checks of the source tree; the same as scripts/house/check.py, whose help it prints.

    scripts/simple_check.py [--root ROOT] [--verbose] <check> [check arguments]
    scripts/simple_check.py [--root ROOT] [--verbose] all
    scripts/simple_check.py --list

The checks SIMPLE shares with XEMA and mlx-fortran are in scripts/house/; those of SIMPLE alone are modules of
scripts/checks/, listed in LOCAL of scripts/house_profile.py.
"""
import sys

from house import check

if __name__ == '__main__':
    sys.exit(check.main(sys.argv[1:]))
