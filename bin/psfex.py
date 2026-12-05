#!/usr/bin/env python3
"""Run PSFEx in a directory containing the input catalog and configuration."""

import argparse
import subprocess

from sltools.io.rundir import Rundir


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("catalog", help="Input catalog")
    parser.add_argument("-c", dest="config", help="PSFEx configuration file")
    parser.add_argument("-nproc", type=int, help="Number of processing threads")
    args = parser.parse_args()

    try:
        rd = Rundir("psfex")
        catalog = rd.link(args.catalog)
        command = ["psfex", catalog]
        if args.config:
            command.extend(["-c", rd.copy(args.config)])
        if args.nproc is not None:
            command.extend(["-NTHREADS", str(args.nproc)])
        subprocess.run(command, cwd=rd.path, check=True)
    except OSError as error:
        parser.exit(1, f"error: {error}\n")
    except subprocess.CalledProcessError as error:
        parser.exit(error.returncode, f"PSFEx failed in {rd.path}\n")
    print(f"Rundir: {rd.path}")


if __name__ == "__main__":
    main()
