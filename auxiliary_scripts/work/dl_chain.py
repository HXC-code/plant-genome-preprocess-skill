# -*- coding: utf-8 -*-
"""Wait for the Sophora genome to finish, verify it, then start the Lemna genome."""
import os
import subprocess
import sys
import time

SFLA = r"D:\lab-task\work\dl\sfla\Sfla.genome.fa"
SFLA_URL = "https://zenodo.org/api/records/7750935/files/Sfla_v1.chromosomes.fa/content"
LM_URL = "https://zenodo.org/api/records/20684443/files/Lemna_minuta_assembly.fasta/content"
LM_DEST = r"D:\lab-task\work\dl\lmin\Lmin.genome.fa"
EXPECTED = 2101140374
SCRIPT = r"D:\lab-task\work\dl_segmented.py"
LOG = r"D:\lab-task\work\dl_chain.log"


def log(msg):
    line = "[%s] %s" % (time.strftime("%H:%M:%S"), msg)
    print(line, flush=True)
    with open(LOG, "a", encoding="utf-8") as handle:
        handle.write(line + "\n")


def main():
    log("chain started, waiting for Sophora genome")
    while True:
        if os.path.exists(SFLA):
            size = os.path.getsize(SFLA)
            if size >= EXPECTED:
                log("Sophora genome complete: %d bytes" % size)
                break
        time.sleep(120)

    log("starting Lemna genome (4 segments)")
    proc = subprocess.run([sys.executable, SCRIPT, LM_URL, LM_DEST, "4"],
                          capture_output=True, text=True)
    log("Lemna exit %d" % proc.returncode)
    log(proc.stdout[-2000:] if proc.stdout else "")


if __name__ == "__main__":
    main()
