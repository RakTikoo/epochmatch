#!/usr/bin/env python3
"""Regenerate the VOTable demo from the committed synthetic FITS table."""

from pathlib import Path

from astropy.table import Table


def main():
    examples = Path(__file__).resolve().parent
    table = Table.read(examples / "cat_b.fits", format="fits")
    table.write(examples / "cat_b.vot", format="votable", overwrite=True)


if __name__ == "__main__":
    main()
