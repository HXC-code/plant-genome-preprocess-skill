# -*- coding: utf-8 -*-
"""Read the ZIP central directory over HTTP Range, without downloading the whole archive."""
import struct
import sys

import requests

UA = "Mozilla/5.0 lab-task/1.0"


def get_range(url, start, end):
    headers = {"User-Agent": UA, "Range": "bytes=%d-%d" % (start, end)}
    r = requests.get(url, headers=headers, timeout=120, allow_redirects=True)
    r.raise_for_status()
    return r.content


def total_size(url):
    r = requests.head(url, headers={"User-Agent": UA}, timeout=60, allow_redirects=True)
    return int(r.headers.get("content-length") or 0)


def main():
    url = sys.argv[1]
    total = total_size(url)
    print("size", total)
    tail_len = min(70000, total)
    tail = get_range(url, total - tail_len, total - 1)

    eocd = tail.rfind(b"PK\x05\x06")
    if eocd < 0:
        raise SystemExit("no EOCD found")
    entries = struct.unpack("<H", tail[eocd + 10:eocd + 12])[0]
    cd_size = struct.unpack("<I", tail[eocd + 12:eocd + 16])[0]
    cd_offset = struct.unpack("<I", tail[eocd + 16:eocd + 20])[0]
    print("entries", entries, "cd_size", cd_size, "cd_offset", cd_offset)

    if cd_offset == 0xFFFFFFFF or entries == 0xFFFF:
        print("zip64 — need locator parse")
        loc = tail.rfind(b"PK\x06\x07")
        if loc < 0:
            raise SystemExit("no zip64 locator")
        z64_off = struct.unpack("<Q", tail[loc + 8:loc + 16])[0]
        z64 = get_range(url, z64_off, z64_off + 56)
        entries = struct.unpack("<Q", z64[32:40])[0]
        cd_size = struct.unpack("<Q", z64[40:48])[0]
        cd_offset = struct.unpack("<Q", z64[48:56])[0]
        print("zip64 entries", entries, "cd_offset", cd_offset)

    cd = get_range(url, cd_offset, cd_offset + cd_size - 1)
    pos = 0
    names = []
    for _ in range(entries):
        if cd[pos:pos + 4] != b"PK\x01\x02":
            print("central dir parse stopped at", pos)
            break
        name_len = struct.unpack("<H", cd[pos + 28:pos + 30])[0]
        extra_len = struct.unpack("<H", cd[pos + 30:pos + 32])[0]
        comment_len = struct.unpack("<H", cd[pos + 32:pos + 34])[0]
        comp_size = struct.unpack("<I", cd[pos + 20:pos + 24])[0]
        uncomp_size = struct.unpack("<I", cd[pos + 24:pos + 28])[0]
        name = cd[pos + 46:pos + 46 + name_len].decode("utf-8", "replace")
        names.append((name, comp_size, uncomp_size))
        pos += 46 + name_len + extra_len + comment_len

    for name, comp, uncomp in names:
        print("%-60s %8.1f MB -> %8.1f MB" % (name, comp / 1048576, uncomp / 1048576))
    print("total entries listed:", len(names))


if __name__ == "__main__":
    main()
