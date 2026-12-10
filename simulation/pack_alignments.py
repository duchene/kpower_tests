#!/usr/bin/env python3
"""Pack the simulated alignments into data/simulation/alignments/.

    python3 simulation/pack_alignments.py
    SCRUB_NAME=<user> python3 simulation/pack_alignments.py

Only needed by the authors: it reads the raw results in simulation/results/
(or $KPOWER_SIM_RESULTS), which are not in this repository.

Writes one archive per scenario, <scenario>.tar.gz, holding for each of the six
lengths and 100 replicates

    <scenario>_L<length>/rep_NN/sim.phy             the simulated alignment
    <scenario>_L<length>/rep_NN/sim_params.txt      its parameters and seeds
    <scenario>_L<length>/rep_NN/class_<k>_tree.nwk  the true class trees (+H, +T)

sim_params.txt records the path of the guide tree on the cluster; with
SCRUB_NAME set, that user name in the path is replaced by "anonymous".

The archives are written with sorted members and fixed time stamps and owners,
so packing the same files again gives the same bytes.
"""
import gzip
import io
import os
import re
import sys
import tarfile
from multiprocessing import Pool

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SIM = os.path.realpath(os.environ.get("KPOWER_SIM_RESULTS",
                                      os.path.join(ROOT, "simulation", "results")))
OUT = os.path.join(ROOT, "data", "simulation", "alignments")
NAME = os.environ.get("SCRUB_NAME", "").encode()
SCENARIOS = [f"{f}_K{k}_{t}" for f in "RHT" for k in (2, 3) for t in ("sep", "close")]
LENGTHS = (100, 300, 1000, 3000, 6000, 9000)
KEEP = re.compile(r"^(sim\.phy|sim_params\.txt|class_\d+_tree\.nwk)$")


def pack(scenario):
    n_aln = n_rep = 0
    path = os.path.join(OUT, scenario + ".tar.gz")
    with open(path, "wb") as fh, \
            gzip.GzipFile(filename="", mode="wb", compresslevel=9, fileobj=fh, mtime=0) as gz, \
            tarfile.open(fileobj=gz, mode="w", format=tarfile.PAX_FORMAT) as tar:
        for length in LENGTHS:
            cell = f"{scenario}_L{length}"
            for rep in range(1, 101):
                rep_dir = os.path.join(SIM, cell, f"rep_{rep:02d}")
                if not os.path.isfile(os.path.join(rep_dir, "sim_params.txt")):
                    sys.exit(f"{rep_dir}: no sim_params.txt")
                n_rep += 1
                for name in sorted(f for f in os.listdir(rep_dir) if KEEP.match(f)):
                    with open(os.path.join(rep_dir, name), "rb") as f:
                        data = f.read()
                    if NAME:
                        data = data.replace(NAME, b"anonymous")
                    info = tarfile.TarInfo(f"{cell}/rep_{rep:02d}/{name}")
                    info.size = len(data)
                    info.mode = 0o644
                    tar.addfile(info, io.BytesIO(data))
                    n_aln += name == "sim.phy"
    return scenario, n_rep, n_aln, os.path.getsize(path)


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    total = 0
    with Pool(min(12, os.cpu_count() or 1)) as pool:
        for scenario, n_rep, n_aln, size in pool.imap(pack, SCENARIOS):
            total += n_aln
            print(f"{scenario}.tar.gz  {n_rep} replicates, {n_aln} alignments, {size / 1e6:.1f} MB")
    print(f"{total} of 7200 replicates have their alignment (sim.phy)")
