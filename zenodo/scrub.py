#!/usr/bin/env python3
"""Replace a user name wherever it occurs in result files, e.g. in the absolute
paths that IQ-TREE and kpower record in reports, logs and survey objects.

    zenodo/scrub.py NAME PATH [PATH ...]       rewrite files in place
    zenodo/scrub.py --check NAME PATH [...]    only count occurrences

A PATH is a file or a folder. The search looks inside gzip-compressed files
(.rds, .gz) and tar archives, nested to any depth, and rewrites only what
contains NAME. NAME is replaced by a string of the same length ("anonymous",
repeated or cut to fit), so that binary formats with length-prefixed strings,
such as R's .rds, stay valid.

Used by zenodo/pack.sh and empirical/collect_results.sh when SCRUB_NAME is set.
"""
import gzip, io, os, sys, tarfile
from multiprocessing import Pool


def is_tar(b):
    return len(b) > 262 and b[257:262] == b"ustar"


def scrub(b, old, new, check):
    """Return (bytes, occurrences). In check mode the bytes are returned as is."""
    if b[:2] == b"\x1f\x8b":
        try:
            raw = gzip.decompress(b)
        except Exception:
            raw = None
        if raw is not None:
            out, n = scrub(raw, old, new, check)
            if n == 0 or check:
                return b, n
            return gzip.compress(out, 6, mtime=0), n
    if is_tar(b):
        total = 0
        buf = io.BytesIO()
        with tarfile.open(fileobj=io.BytesIO(b), mode="r:") as src, \
                tarfile.open(fileobj=buf, mode="w:", format=tarfile.PAX_FORMAT) as dst:
            for m in src:
                k = m.name.encode().count(old)
                if k:
                    m.name = m.name.encode().replace(old, new).decode()
                total += k
                if m.isreg():
                    data, k = scrub(src.extractfile(m).read(), old, new, check)
                    total += k
                    m.size = len(data)
                    if not check:
                        dst.addfile(m, io.BytesIO(data))
                elif not check:
                    dst.addfile(m)
        if total == 0 or check:
            return b, total
        return buf.getvalue(), total
    n = b.count(old)
    return (b.replace(old, new) if n and not check else b), n


def one(args):
    path, old, new, check = args
    with open(path, "rb") as fh:
        b = fh.read()
    out, n = scrub(b, old, new, check)
    if n and not check:
        tmp = path + ".scrub"
        with open(tmp, "wb") as fh:
            fh.write(out)
        os.replace(tmp, path)
    return path, n


def main():
    argv = sys.argv[1:]
    check = argv[:1] == ["--check"]
    if check:
        argv = argv[1:]
    if len(argv) < 2:
        sys.exit(__doc__)
    old = argv[0].encode()
    new = (b"anonymous" * (len(old) // 9 + 1))[:len(old)]
    files = []
    for p in argv[1:]:
        if os.path.isdir(p):
            files += [os.path.join(d, f) for d, _, fs in os.walk(p) for f in fs
                      if not os.path.islink(os.path.join(d, f))]
        else:
            files.append(p)
    total = hit = 0
    with Pool(min(16, max(1, len(files)))) as pool:
        for path, n in pool.imap_unordered(one, [(f, old, new, check) for f in files]):
            if n:
                hit += 1
                total += n
    print(f"{'found' if check else 'replaced'} {total} occurrence(s) in {hit} of {len(files)} file(s)")
    if check and total:
        sys.exit(1)


if __name__ == "__main__":
    main()
