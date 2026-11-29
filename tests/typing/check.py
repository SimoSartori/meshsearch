"""Checks the type stub of the installed meshsearch with mypy.

    python tests/typing/check.py

run with the interpreter meshsearch and mypy are installed for. Five checks,
all of which must pass:

 0. mypy --strict accepts the installed package itself, its Python files
    and the stub, since py.typed speaks for all of them;
 1. mypy's stubtest: the stub agrees with the module it describes, apart from
    the entries of stubtest_allowlist.txt, each of which gives its reason;
 2. mypy --strict accepts usage.py, which calls every public name in every
    form and asserts the type of each result;
 3. usage.py runs, so the calls the stub accepts are calls the module accepts;
 4. mypy --strict reports each mistake of mistakes.py, and nothing else in it.

mypy is needed by this script alone, not by the package or its tests. The
error codes marked in mistakes.py are those of the mypy version CI installs
(.github/workflows/ci.yml); another version may name a mistake differently,
which fails check 4 without the stub being wrong.
"""

import pathlib
import re
import subprocess
import sys
import tempfile

HERE = pathlib.Path(__file__).resolve().parent
MARK = re.compile(r"#\s*E:\s*([a-z-]+)\s*$")
REPORT = re.compile(r"^(.*):(\d+): error: .*\[([a-z-]+)\]$")


def run(arguments, cwd):
    done = subprocess.run([sys.executable, *arguments], cwd=cwd, capture_output=True, text=True)
    return done.returncode, done.stdout + done.stderr


def mypy(path, cwd):
    return run(["-m", "mypy", "--strict", "--no-error-summary", "--show-error-codes",
                "--cache-dir", str(pathlib.Path(cwd) / "cache"), str(path)], cwd)


def package(cwd):
    code, output = run(["-m", "mypy", "--strict", "--no-error-summary",
                        "--cache-dir", str(pathlib.Path(cwd) / "cache"), "-p", "meshsearch"], cwd)
    return [] if code == 0 and not output.strip() else ["mypy --strict -p meshsearch:\n" + output]


def stubtest(cwd):
    code, output = run(["-m", "mypy.stubtest", "meshsearch",
                        "--allowlist", str(HERE / "stubtest_allowlist.txt")], cwd)
    return [] if code == 0 else [output]


def usage(cwd):
    failures = []
    code, output = mypy(HERE / "usage.py", cwd)
    if code != 0 or output.strip():
        failures.append("mypy --strict usage.py:\n" + output)
    code, output = run([str(HERE / "usage.py")], cwd)
    if code != 0:
        failures.append("running usage.py:\n" + output)
    return failures


def mistakes(cwd):
    path = HERE / "mistakes.py"
    expected = {}
    for number, line in enumerate(path.read_text().splitlines(), 1):
        mark = MARK.search(line)
        if mark:
            expected[number] = mark.group(1)
    _, output = mypy(path, cwd)
    reported = {}
    unread = []
    for line in output.splitlines():
        report = REPORT.match(line)
        if report and pathlib.Path(report.group(1)).name == path.name:
            reported.setdefault(int(report.group(2)), report.group(3))
        elif ": note:" not in line and line.strip():
            unread.append(line)

    failures = [f"mistakes.py: unexpected mypy output: {line}" for line in unread]
    if not expected:
        failures.append("mistakes.py marks no mistake")
    for number, code in sorted(expected.items()):
        if number not in reported:
            failures.append(f"mistakes.py:{number}: mypy accepts a mistake marked [{code}]")
        elif reported[number] != code:
            failures.append(f"mistakes.py:{number}: marked [{code}], mypy reports [{reported[number]}]")
    for number, code in sorted(reported.items()):
        if number not in expected:
            failures.append(f"mistakes.py:{number}: mypy reports [{code}] on an unmarked line")
    return failures, len(expected)


def main():
    # mypy runs outside the source tree, so that the meshsearch it reads is
    # the installed one, and keeps its cache out of the tree.
    with tempfile.TemporaryDirectory() as cwd:
        failures = package(cwd)
        print("mypy --strict on the package:", "ok" if not failures else "FAILED")
        found = stubtest(cwd)
        print("stubtest:", "ok" if not found else "FAILED")
        failures += found
        found = usage(cwd)
        print("usage.py, mypy --strict and run:", "ok" if not found else "FAILED")
        failures += found
        found, marked = mistakes(cwd)
        print(f"mistakes.py, {marked} marked mistakes:", "ok" if not found else "FAILED")
        failures += found
    for failure in failures:
        print(failure)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
