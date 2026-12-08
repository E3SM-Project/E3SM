#!/usr/bin/env python3
"""Summarize sampled scheduled CPU time without a viewer installation."""

import sqlite3
from trace_merge import Capture, arguments, output_file
from trace_cpu_analysis import write_summary


def main():
    parser = arguments(__doc__, export=True)
    args = parser.parse_args()
    try:
        with Capture(args.directory, args.run_id, args.driver_instance, args.temp_dir) as capture:
            with output_file(args.output) as stream:
                write_summary(capture, stream)
            capture.report()
    except (OSError, ValueError, sqlite3.Error) as error:
        parser.exit(2, f"error: {error}\n")


if __name__ == "__main__":
    main()
