"""Check file integrity, reproduce the tables, and compare them with the manuscript.

Run python3 verify.py [--details]. Only the Python standard library is needed.
Each program runs in a temporary copy. These checks do not repeat the extended
searches, generate figures, or establish the validity of the general proofs.
"""
import argparse
import csv
import hashlib
import re
import shutil
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent
INITIAL = Path("stages/initial/data")
INTERMEDIATE = Path("stages/intermediate/data")
FINAL = Path("data")
SOURCE = Path("manuscript/main.tex")
FIGURES = ("progress.pdf", "doublings.pdf", "residues.pdf", "exponents.pdf")

# Each entry names a script, its output directory and the tables it must regenerate.
TESTS = (
    ("stages/initial/check.py", INITIAL, ("primes", "denominators", "pell", "doublings")),
    ("stages/intermediate/check.py", INTERMEDIATE, ("ranks", "rank3", "pell", "doublings")),
    ("stages/intermediate/spectra.py", INTERMEDIATE, ("spectra", "classes")),
    ("code/check.py", FINAL, ("tangent_bounds", "results", "independent", "combinations")),
    ("code/pell.py", FINAL, ("pell_examples",)),
    ("code/rational.py", FINAL, ("rational",)),
)
OUTPUTS = {folder / (name + ".csv") for _, folder, names in TESTS for name in names}
LINKS = (
    (INITIAL / "primes.csv", INTERMEDIATE / "previous.csv"),
    (INTERMEDIATE / "witnesses.csv", FINAL / "witnesses.csv"),
    (INTERMEDIATE / "ranks.csv", FINAL / "ranks.csv"),
    (INTERMEDIATE / "spectra.csv", FINAL / "spectra.csv"),
)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def verify_manifest():
    checked = set()
    lines = (ROOT / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
    for i, line in enumerate(lines, 1):
        entry = re.fullmatch(r"([0-9a-fA-F]{64}) [ *](.+)", line)
        require(entry, f"Invalid SHA256SUMS entry on line {i}.")
        expected, name = entry.groups()
        relative = Path(name)
        path = ROOT / relative
        require(not relative.is_absolute() and ".." not in relative.parts
                and ROOT in path.resolve().parents, f"Invalid manifest path — {name}")
        require(relative not in checked, f"Duplicate manifest entry — {name}")
        require(path.is_file(), f"Missing file — {name}")
        digest = hashlib.sha256()
        with path.open("rb") as stream:
            for chunk in iter(lambda: stream.read(1024 * 1024), b""):
                digest.update(chunk)
        require(digest.hexdigest() == expected.lower(), f"SHA-256 mismatch — {name}")
        checked.add(relative)
    required = {Path("verify.py"), SOURCE} | OUTPUTS
    required.update(Path(script) for script, _, _ in TESTS)
    required.update(path for link in LINKS for path in link)
    required.update(SOURCE.parent / name for name in FIGURES)
    for path in sorted(required - checked):
        raise ValueError(f"File missing from the manifest — {path}")
    print(f"Verified all {len(checked)} files listed in SHA256SUMS.")
    return checked


def compare(generated, expected):
    require(generated.is_file(), f"Missing output — {generated.name}")
    require(generated.read_bytes() == expected.read_bytes(),
            f"Table mismatch — {expected.relative_to(ROOT)}")


def reproduce(work, checked, details):
    # Copy only verified inputs. Leave all expected outputs absent until regenerated.
    for relative in checked:
        if (relative.parts[0] in {"stages", "code", "data"}
                and relative.suffix in {".py", ".csv"} and relative not in OUTPUTS):
            (work / relative).parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(ROOT / relative, work / relative)
    for i, (script, folder, names) in enumerate(TESTS, 1):
        print(f"[{i}/{len(TESTS)}] {script}", flush=True)
        (work / folder).mkdir(parents=True, exist_ok=True)
        path = work / script
        command = [sys.executable, "-E", "-s", "-B", "-X", "utf8", path.name]
        result = subprocess.run(command, cwd=path.parent, stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, encoding="utf-8", errors="replace")
        if details or result.returncode:
            print(result.stdout, end="")
        require(result.returncode == 0, f"Script failed — {script}")
        for name in names:
            relative = folder / (name + ".csv")
            compare(work / relative, ROOT / relative)
    for source, target in LINKS:
        compare(work / source, ROOT / target)
    print(f"Reproduced {len(OUTPUTS)} tables byte for byte and verified "
          f"{len(LINKS)} links between stages.")


def read_table(work, name):
    with (work / FINAL / (name + ".csv")).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def check_totals(rows):
    require(len(rows) == len({int(row["t"]) for row in rows}) == 164,
            "Expected 164 distinct parameters.")
    ranks, spectra = Counter(), Counter()
    for row in rows:
        lo, hi, first, last = (int(row[key]) for key in ("r_min", "r_max", "e_min", "e_max"))
        require(1 <= lo <= hi and 3 <= first <= last,
                f"Inconsistent bounds for t = {row['t']}.")
        require(int(row["rank_exact"]) == (lo == hi)
                and int(row["spectrum_exact"]) == (first == last),
                f"Inconsistent flags for t = {row['t']}.")
        if lo == hi:
            ranks[lo] += 1
        if first == last:
            spectra[first] += 1
    require(ranks == {1: 73, 2: 42, 3: 8}, "Unexpected rank distribution.")
    require(spectra == {3: 98, 4: 28, 5: 9, 6: 6, 7: 2, 8: 1, 9: 1, 10: 1},
            "Unexpected distribution of second exponents.")
    print(f"Curves checked — {len(rows)}")
    print(f"Exact ranks — {sum(ranks.values())} (73 of rank 1, 42 of rank 2 and 8 of rank 3)")
    print(f"Exact exponent sets — {sum(spectra.values())}")


def prime_divisors(n):
    divisor = 2
    while divisor * divisor <= n:
        if n % divisor == 0:
            yield divisor
            while n % divisor == 0:
                n //= divisor
        divisor += 1
    if n > 1:
        yield n


def check_appendix(tex, rows, points):
    cases = [int(row["t"]) for row in rows if row["r_min"] == row["r_max"] == "3"]
    require(len(cases) == 8, "Expected eight curves of rank 3.")
    marker = r"\label{p:certificados}"
    require(tex.count(marker) == 1, "Missing or duplicate appendix label.")
    appendix = tex.split(marker, 1)[1].split(r"\bottomrule", 1)[0]
    printed = [line.strip() for line in appendix.splitlines()
               if re.match(r"^\d+&|^&&", line.strip())]
    calculated = []
    for t in cases:
        c = 20*t*t - 1
        require(list(prime_divisors(c)) == [c], f"Composite constant for t = {t}.")
        primes = [p for p in prime_divisors(4*c - 1) if p % 4 == 1]
        require(len(primes) == 3 and primes[0] == 5, f"Unexpected rank bound for t = {t}.")
        triple = [point for point in points if int(point["t"]) == t]
        require(len(triple) == 3, f"Expected three points for t = {t}.")
        vectors = []
        for j, point in enumerate(triple):
            values = [int(point[key]) for key in ("m", "b", "d", "h", "k")]
            m, b, d, h, k = values
            require(m*m + b*b == d*h*h and m*m + 4*c*b*b == d*k*k,
                    f"Failed quadratic identity for t = {t}.")
            if j == 0:
                require(values == [2, 1, 5, 1, 4*t], f"Unexpected initial point for t = {t}.")
                continue
            require(d > 0 and set(prime_divisors(d)) <= set(primes)
                    and all(d % (p*p) for p in primes), f"Invalid square class for t = {t}.")
            vectors.append(tuple(d % p == 0 for p in primes[1:]))
            prefix = [str(t), r"$\{" + ",".join(map(str, primes)) + r"\}$"] if j == 1 else ["", ""]
            calculated.append("&".join(prefix + list(map(str, values))) + r"\\")
        require(all(map(any, vectors)) and vectors[0] != vectors[1],
                f"Dependent square classes for t = {t}.")
    require(printed == calculated, "The appendix certificates differ from the regenerated CSV.")


def check_manuscript(work, rows):
    tex = (ROOT / SOURCE).read_text(encoding="utf-8")
    tangents = read_table(work, "tangent_bounds")
    points = read_table(work, "independent")

    def check_row(label, values):
        literal = "&".join([label, *map(str, values)]) + r"\\"
        require(tex.splitlines().count(literal) == 1, f"Unexpected TeX row — {label.strip()}")

    for label, table, lower, upper in [
        ("Intermediate stage ", rows, "r0_min", "r0_max"),
        ("After the obstruction ", tangents, "lower", "upper"),
        ("After the extended search ", rows, "r_min", "r_max")]:
        counts = Counter(int(r[lower]) if r[lower] == r[upper] else 0 for r in table)
        check_row(label, [counts[j] for j in (1, 2, 3, 0)])
    counts = Counter(int(r["e_min"]) if r["e_min"] == r["e_max"] else 0 for r in rows)
    check_row("Curves", [counts[j] for j in (*range(3, 11), 0)])
    check_appendix(tex, rows, points)
    figures = re.findall(r"\\includegraphics(?:\[[^\]]*\])?\s*\{([^{}]+)\}", tex)
    for name in FIGURES:
        require(name in figures, f"Missing figure reference in the manuscript — {name}")
    print("TeX checked — rank and exponent distributions, 8 certificates and 4 figure references.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true", help="Show the output of all six scripts.")
    args = parser.parse_args()
    checked = verify_manifest()
    with tempfile.TemporaryDirectory(prefix="preprint-review-") as folder:
        work = Path(folder)
        reproduce(work, checked, args.details)
        rows = read_table(work, "results")
        check_manuscript(work, rows)
        check_totals(rows)
    print("Verification complete. The general proofs still require independent mathematical review.")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError, csv.Error) as error:
        print(f"Verification failed — {error}", file=sys.stderr)
        sys.exit(1)
