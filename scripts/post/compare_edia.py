#!/usr/bin/env python3
"""Retired misleading EDIA-like comparator. Use the explicit EDIA CLI."""
import sys

def main():
    sys.exit("compare_edia.py is retired: it calculated an EDIA-like correlation, not EDIAm. Use `edia MAP.ccp4 RESOLUTION MODEL.pdb --selection CHAIN,RESIDUE -d OUTPUT` and record the implementation and map provenance. Historical paper values have not been independently validated with this CLI.")

if __name__ == "__main__":
    main()
