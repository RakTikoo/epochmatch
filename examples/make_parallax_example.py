#!/usr/bin/env python3
"""Add synthetic parallaxes to the demo catalogues, leaving B's S2 blank."""

from pathlib import Path

from astropy.table import MaskedColumn, Table


def main():
    examples = Path(__file__).resolve().parent
    # Give the same synthetic star the same distance in both catalogues.
    parallax = {"S1": 12.5, "S2": 8.0, "S3": 23.0, "S4": 4.5,
                "S5": 16.0, "S6": 7.5, "D1": 2.5, "D2": 6.0, "X1": 9.0}
    for name in ("cat_a.csv", "cat_b.fits"):
        table = Table.read(examples / name)
        ids = table["id"]
        table["parallax_mas"] = MaskedColumn(
            [parallax[star] for star in ids],
            mask=[name == "cat_b.fits" and star == "S2" for star in ids],
        )
        table.write(examples / (Path(name).stem + "_parallax.csv"),
                    format="ascii.csv", overwrite=True)


if __name__ == "__main__":
    main()
