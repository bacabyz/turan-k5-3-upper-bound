"""Check the frozen inputs, constants and residual transfer. Python 3.10+, no dependencies.

Without a fresh scan, success here is conditional on the coverage of the archived main scan.
"""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
BASE = ROOT / "cert"
POST = ROOT / "audit"
PINS = {
    "cert": "256f193262f42759faf6dfbbd157a4b90deb677f55d10823ee3f7fa27a3294f9",
    "audit": "3bf976d5c5c91901024b421f7bf4963fac89904575c9137c54a3791b1e609f64",
}


def require(test, message):
    if not test:
        raise ArithmeticError(message)


def integrity():
    for folder in (BASE, POST):
        manifest = (folder / "SHA256SUMS").read_bytes()
        require(sha256(manifest).hexdigest() == PINS[folder.name], folder)
        rows = manifest.decode("utf8").splitlines()
        for line in rows:
            digest, name = line.split(maxsplit=1)
            path = folder / name
            require(path.resolve().is_relative_to(folder), name)
            require(sha256(path.read_bytes()).hexdigest() == digest, name)
        print(f"{folder.name}: {len(rows)} entries match the frozen manifest.", flush=True)


def constants():
    q = F(7553100, 10**7)
    d = F(1513873, 10**12)
    q1 = q-d
    require(q1 == F(755308486127, 10**12), "shift")
    require(0 < d < F(23000000, 10**12), "cutoff")
    require(3*F(1, 4)**2*(1+F(1, 12)) == F(13, 64), "tilt bound")
    require(1-F(1, 4)-F(13, 64)-F(1, 5) == F(111, 320) > 0, "slope")
    require(F(5,12)*q <= F(8,25) and F(15,12)*(1-q) <= F(8,25), "envelope")
    return q1


def transfer(folder=None):
    wide = (folder / "replay.log") if folder else (POST / "wide.log")
    near = (folder or POST) / "near.bin"
    run = subprocess.run([sys.executable, "-I", "-B", str(POST / "verify5.py"),
                          str(BASE), str(wide), str(near)], check=True,
                         capture_output=True, text=True)
    print(run.stdout, end="")
    if run.stderr:
        print(run.stderr, file=sys.stderr)
    require(run.stdout.strip() == (POST / "transfer.log").read_text(encoding="utf8").strip(),
            "transfer output differs from the frozen record")
    require("exact upper " + str(constants()) + " " in run.stdout, "unexpected final fraction")


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Run with assertions enabled.")
    integrity()
    constants()
    print("Checking the archived near records and the transfer, without a new eight-position scan.",
          flush=True)
    transfer()
    print("Archived-input transfer PASS. See README.md for the full replay.")
