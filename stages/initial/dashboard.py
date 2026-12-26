"""Build an offline explorer for the initial search using exact rational coordinates."""
import csv
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def rows(name):
    with (ROOT / "data" / name).open(encoding="utf-8", newline="") as f:
        yield from csv.DictReader(f)


def build():
    curves = [dict(t=t, c=20*t*t-1, points=[]) for t in range(1, 501)]
    for row in rows("primes.csv"):
        curves[int(row["t"])-1].update(
            top=int(row["upper"]), primes=row["primes_1_mod_4"].split()
        )
    for row in rows("points.csv"):
        if int(row["selected"]):
            t, c, b, m, v = (int(row[k]) for k in ("t", "c", "b", "m", "v"))
            U, V = Fraction(m, b*b), Fraction(v, b**3)
            x, z = (V/U-1)/2, abs((4*c/U-U)/4)
            curves[t-1]["points"].append(
                [b, str(U), str(V), str(x), str(z), row["class_m_plus_b2"]]
            )
    template = (ROOT / "template.html").read_text(encoding="utf-8")
    data = json.dumps(curves, separators=(",", ":"))
    (ROOT / "explorer.html").write_text(
        template.replace("/*DATA*/", data), encoding="utf-8", newline="\n"
    )


if __name__ == "__main__":
    build()
