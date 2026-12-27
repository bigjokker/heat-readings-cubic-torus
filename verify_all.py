"""Check a self-contained package folder. Use Python 3.11 without -O or -OO."""
from hashlib import sha256
from pathlib import Path
import argparse
import os
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
SMALL = ("six_pairs", "six_slopes", "seven_pair", "seven_rational", "bounds")
EARLY = ("cube_integer", "cube_strips", "cube6_middle", "cube6_strips")
COMPACT = ("six_integer",)
EXTRA = ("seven",)
MAIN = SMALL + EARLY + COMPACT
BANDS = ("0","1","2")

def files():
    seen = set()
    for text in (ROOT/"SHA256SUMS").read_text(encoding="ascii").splitlines():
        digest, name = text.split("  ", 1)
        path = (ROOT/name).resolve(strict=True)
        if not path.is_relative_to(ROOT) or name in seen:
            raise ValueError("Invalid name in SHA256SUMS")
        if sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError("Checksum mismatch for " + name)
        seen.add(name)
    needed = {"verify/"+name+".py" for name in MAIN + EXTRA + ("eight_integer",)}
    if not needed.union({"verify_all.py","paper.pdf","HEAT_EXPLORER.html"}).issubset(seen):
        raise ValueError("Missing item in SHA256SUMS")
    print("Verified", len(seen), "files using SHA256SUMS", flush=True)

def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    parser = argparse.ArgumentParser(description=__doc__)
    cli = parser.add_mutually_exclusive_group()
    cli.add_argument("--files",action="store_true",help="check file hashes only")
    cli.add_argument("--quick",action="store_true",help="five exact checks using the standard library")
    cli.add_argument("--other",action="store_true",help="all tests except the three angular bands")
    cli.add_argument("--band",choices=BANDS,help="one angular band only, including margins")
    cli.add_argument("--all",action="store_true",help="all checks in sequence, also the default")
    args = parser.parse_args()
    files()
    if args.files:
        return
    if args.band is not None:
        jobs = [("eight_integer",args.band)]
    else:
        jobs = [(x,) for x in (SMALL if args.quick else MAIN + EXTRA)]
        if not args.quick and not args.other:
            jobs.extend(("eight_integer",b) for b in BANDS)
    for cmd in jobs:
        name = "verify/" + cmd[0] + ".py"
        print("\nChecking",name,*cmd[1:],flush=True)
        opts = {"creationflags":subprocess.CREATE_NO_WINDOW} if os.name=="nt" else {}
        subprocess.run([sys.executable,"-I","-B",str(ROOT/name),*cmd[1:]],
                       cwd=ROOT, check=True, **opts)
    print("\nPASS all",len(jobs),"requested arithmetic checks.",flush=True)

if __name__=="__main__":
    main()
