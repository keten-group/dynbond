#!/usr/bin/env python3
"""Keep the first block of each distinct state in an eqdump.

A long run writes one block per reaction window, so a file is mostly
repeats of a handful of states.  `dbcheck.py` already verifies that repeat
visits agree, so once it has passed on the full file the first block of
each state carries all the information and the rest is bulk.  Run the check
on the full file first; compact only for storage.

Usage:  python compact_eqd.py IN.eqd OUT.eqd
"""
import sys


def main(src, dst):
    seen, keep, cur, header = set(), [], None, []
    for raw in open(src):
        if raw.startswith("#"):
            header.append(raw)
            continue
        f = raw.split()
        if not f:
            continue
        if f[0] == "S":
            cur = f[4] not in seen
            if cur:
                seen.add(f[4])
                keep.append(raw)
        elif f[0] == "H" and cur:
            keep.append(raw)
    with open(dst, "w", newline="\n") as fh:
        fh.writelines(header)
        fh.write(f"# compacted from {src}: first block of each of "
                 f"{len(seen)} distinct state(s)\n")
        fh.writelines(keep)
    print(f"{src} -> {dst}: {len(seen)} states, {len(keep)} lines")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
