#!/usr/bin/env python3
"""
Wrapper for check_execution_chain.py in Jaxley-implementation.
"""
import os
import sys

script_dir = os.path.dirname(os.path.abspath(__file__))
parent_dir = os.path.dirname(script_dir)
optim_dir = os.path.join(parent_dir, 'optimization')

if optim_dir not in sys.path:
    sys.path.insert(0, optim_dir)

from check_execution_chain import parse_args, check_execution_chain

if __name__ == '__main__':
    args = parse_args()
    is_small = not args.full
    check_execution_chain(
        duration_ms=args.duration,
        seed=args.seed,
        is_small=is_small,
        chunk_size_ms=args.chunk_size
    )
