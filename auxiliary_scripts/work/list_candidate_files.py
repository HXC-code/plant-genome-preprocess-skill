# -*- coding: utf-8 -*-
"""List genome files for candidate species."""
import os

BASE = r"D:\lab-task\DATA\data\downloads"
TARGETS = ("191_", "2718_", "5361_", "3304_")

for name in sorted(os.listdir(BASE)):
    if not name.startswith(TARGETS):
        continue
    folder = os.path.join(BASE, name)
    print("DIR", name)
    for root, dirs, files in os.walk(folder):
        for f in files:
            path = os.path.join(root, f)
            size = os.path.getsize(path)
            if size > 10 * 1024 * 1024 or f.lower().endswith((".gz", ".fa", ".fasta", ".gff", ".gff3")):
                print("   %-70s %8.1f MB" % (os.path.relpath(path, folder), size / 1048576))
