# -*- coding: utf-8 -*-
"""Resumable fetch of a single member inside a remote ZIP (Range from the compressed member data)."""
import csv
import os
import struct
import sys
import time
import zlib

import requests

UA = "Mozilla/5.0 lab-task/1.0"
BLOCK = 256 * 1024


def log(msg):
    print(msg, flush=True)


def rng(url, start, end, tries=6):
    for attempt in range(1, tries + 1):
        try:
            r = requests.get(url, headers={"User-Agent": UA, "Range": "bytes=%d-%d" % (start, end)},
                             timeout=180, allow_redirects=True)
            r.raise_for_status()
            return r.content
        except Exception as exc:
            log("  range retry %d %d-%d: %s" % (attempt, start, end, str(exc)[:60]))
            time.sleep(3 * attempt)
    raise RuntimeError("range failed %d-%d" % (start, end))


def total_size(url):
    r = requests.head(url, headers={"User-Agent": UA}, timeout=60, allow_redirects=True)
    return int(r.headers.get("content-length") or 0)


def central_directory(url):
    total = total_size(url)
    tail = rng(url, max(0, total - 70000), total - 1, tries=10)
    eocd = tail.rfind(b"PK\x05\x06")
    if eocd < 0:
        raise RuntimeError("no EOCD")
    entries = struct.unpack("<H", tail[eocd + 10:eocd + 12])[0]
    cd_size = struct.unpack("<I", tail[eocd + 12:eocd + 16])[0]
    cd_offset = struct.unpack("<I", tail[eocd + 16:eocd + 20])[0]
    if cd_offset == 0xFFFFFFFF:
        loc = tail.rfind(b"PK\x06\x07")
        z64_off = struct.unpack("<Q", tail[loc + 8:loc + 16])[0]
        z64 = rng(url, z64_off, z64_off + 56)
        entries = struct.unpack("<Q", z64[32:40])[0]
        cd_size = struct.unpack("<Q", z64[40:48])[0]
        cd_offset = struct.unpack("<Q", z64[48:56])[0]
    cd = rng(url, cd_offset, cd_offset + cd_size - 1)
    items = []
    pos = 0
    for _ in range(entries):
        if cd[pos:pos + 4] != b"PK\x01\x02":
            break
        method = struct.unpack("<H", cd[pos + 10:pos + 12])[0]
        comp = struct.unpack("<I", cd[pos + 20:pos + 24])[0]
        uncomp = struct.unpack("<I", cd[pos + 24:pos + 28])[0]
        name_len = struct.unpack("<H", cd[pos + 28:pos + 30])[0]
        extra_len = struct.unpack("<H", cd[pos + 30:pos + 32])[0]
        comment_len = struct.unpack("<H", cd[pos + 32:pos + 34])[0]
        offset = struct.unpack("<I", cd[pos + 42:pos + 46])[0]
        name = cd[pos + 46:pos + 46 + name_len].decode("utf-8", "replace")
        items.append({"name": name.strip("/"), "method": method, "comp": comp,
                      "uncomp": uncomp, "offset": offset})
        pos += 46 + name_len + extra_len + comment_len
    return items


def member_offsets(url, name):
    for item in central_directory(url):
        if item["name"] == name.strip("/"):
            header = rng(url, item["offset"], item["offset"] + 29)
            if header[:4] != b"PK\x03\x04":
                raise RuntimeError("bad local header")
            name_len = struct.unpack("<H", header[26:28])[0]
            extra_len = struct.unpack("<H", header[28:30])[0]
            item["data_start"] = item["offset"] + 30 + name_len + extra_len
            return item
    raise RuntimeError("member not found: %s" % name)


def fetch(url, name, dest):
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    if os.path.exists(dest):
        log("skip exists %s %d" % (os.path.basename(dest), os.path.getsize(dest)))
        return True
    item = member_offsets(url, name)
    comp = item["comp"]
    method = item["method"]
    log("member %s comp %d MB method %d" % (name, comp // 1048576, method))
    part = dest + ".part"
    start_time = time.time()
    attempt = 0
    while True:
        have = os.path.getsize(part) if os.path.exists(part) else 0
        if have >= comp:
            break
        attempt += 1
        if attempt > 2000:
            log("too many attempts")
            break
        end = min(comp - 1, have + 4 * 1048576 - 1)
        try:
            chunk = rng(url, item["data_start"] + have, item["data_start"] + end)
            with open(part, "ab") as handle:
                handle.write(chunk)
            if attempt % 6 == 0:
                log("  %s %.1f%% %d/%d" % (os.path.basename(dest), 100.0 * (have + len(chunk)) / comp,
                                           have + len(chunk), comp))
        except Exception as exc:
            log("  member retry %d: %s" % (attempt, str(exc)[:70]))
            time.sleep(3)
            continue

    have = os.path.getsize(part)
    if have < comp:
        log("INCOMPLETE %s %d/%d" % (os.path.basename(dest), have, comp))
        return False
    log("inflating %s ..." % os.path.basename(dest))
    if method == 0:
        os.replace(part, dest)
    elif method == 8:
        out = []
        with open(part, "rb") as handle:
            decomp = zlib.decompressobj(-15)
            while True:
                block = handle.read(1 << 20)
                if not block:
                    break
                out.append(decomp.decompress(block))
            out.append(decomp.flush())
        payload = b"".join(out)
        with open(dest, "wb") as handle:
            handle.write(payload)
        os.remove(part)
    else:
        raise RuntimeError("unsupported method %d" % method)
    dt = time.time() - start_time
    log("OK %s %.1f MB in %.0fs" % (os.path.basename(dest), os.path.getsize(dest) / 1048576, dt))
    return True


def main():
    manifest = sys.argv[1]
    with open(manifest, encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if not row.get("url"):
                continue
            log("=== %s" % row["member"])
            fetch(row["url"].strip(), row["member"].strip(), row["dest"].strip())


if __name__ == "__main__":
    main()
