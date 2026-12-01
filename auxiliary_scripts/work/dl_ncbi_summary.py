# -*- coding: utf-8 -*-
"""Download NCBI assembly_summary files with resume."""
import os, sys, time
import requests

UA = {"User-Agent": "Mozilla/5.0 lab-task/1.0"}
FTP = "https://ftp.ncbi.nlm.nih.gov/genomes/ASSEMBLY_REPORTS"
OUT = r"D:\lab-task\work"
FILES = ["assembly_summary_refseq.txt", "assembly_summary_genbank.txt"]


def download(s, url, dest, retries=8):
    part = dest + ".part"
    attempt = 0
    while attempt < retries:
        attempt += 1
        have = os.path.getsize(part) if os.path.exists(part) else 0
        headers = {"Range": "bytes=%d-" % have} if have else {}
        try:
            r = s.get(url, headers=headers, stream=True, timeout=(30, 300), allow_redirects=True)
            if r.status_code not in (200, 206):
                raise RuntimeError("HTTP %s" % r.status_code)
            total = int(r.headers.get("content-length") or 0)
            total = total + have if r.status_code == 206 else total
            mode = "ab" if (r.status_code == 206 and have) else "wb"
            if mode == "wb":
                have = 0
            last = time.time()
            with open(part, mode) as f:
                for chunk in r.iter_content(4 * 1024 * 1024):
                    if chunk:
                        f.write(chunk)
                        have += len(chunk)
                        if time.time() - last > 5:
                            print("  %s %.1f%% (%d/%d)" % (os.path.basename(dest), 100.0 * have / total if total else 0, have, total), flush=True)
                            last = time.time()
            r.close()
            if total and have != total:
                raise RuntimeError("size mismatch %d/%d" % (have, total))
            os.replace(part, dest)
            return True
        except Exception as e:
            print("  FAIL attempt %d: %s" % (attempt, str(e)[:120]), flush=True)
            time.sleep(min(30, 2 ** attempt))
    return False


def main():
    os.makedirs(OUT, exist_ok=True)
    s = requests.Session()
    s.headers.update(UA)
    for name in FILES:
        dest = os.path.join(OUT, name)
        if os.path.exists(dest):
            print("exists", name, os.path.getsize(dest), flush=True)
            continue
        url = "%s/%s" % (FTP, name)
        print("download", url, flush=True)
        ok = download(s, url, dest)
        print("done" if ok else "FAILED", name, os.path.getsize(dest) if os.path.exists(dest) else 0, flush=True)


if __name__ == "__main__":
    main()
