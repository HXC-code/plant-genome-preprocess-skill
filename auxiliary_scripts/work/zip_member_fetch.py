# -*- coding: utf-8 -*-
"""Fetch single members out of a remote ZIP using HTTP Range + the central directory."""
import struct
import sys
import zlib

import requests

UA = "Mozilla/5.0 lab-task/1.0"


def rng(url, start, end):
    r = requests.get(url, headers={"User-Agent": UA, "Range": "bytes=%d-%d" % (start, end)},
                     timeout=180, allow_redirects=True)
    r.raise_for_status()
    return r.content


def total_size(url):
    r = requests.head(url, headers={"User-Agent": UA}, timeout=60, allow_redirects=True)
    return int(r.headers.get("content-length") or 0)


def central_directory(url):
    total = total_size(url)
    tail = rng(url, max(0, total - 70000), total - 1)
    eocd = tail.rfind(b"PK\x05\x06")
    if eocd < 0:
        raise SystemExit("no EOCD")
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
        items.append({"name": name, "method": method, "comp": comp, "uncomp": uncomp, "offset": offset})
        pos += 46 + name_len + extra_len + comment_len
    return items


def read_member(url, item, dest):
    header = rng(url, item["offset"], item["offset"] + 29)
    if header[:4] != b"PK\x03\x04":
        raise SystemExit("bad local header for %s" % item["name"])
    name_len = struct.unpack("<H", header[26:28])[0]
    extra_len = struct.unpack("<H", header[28:30])[0]
    data_start = item["offset"] + 30 + name_len + extra_len
    data = rng(url, data_start, data_start + item["comp"] - 1)
    if item["method"] == 0:
        payload = data
    elif item["method"] == 8:
        payload = zlib.decompress(data, -15)
    else:
        raise SystemExit("unsupported method %d" % item["method"])
    with open(dest, "wb") as handle:
        handle.write(payload)
    print("wrote %s (%d bytes, method %d)" % (dest, len(payload), item["method"]))
    return len(payload)


def main():
    url, member, dest = sys.argv[1], sys.argv[2], sys.argv[3]
    items = central_directory(url)
    for item in items:
        if item["name"].strip("/") == member.strip("/"):
            read_member(url, item, dest)
            return
    print("member not found. candidates:")
    for item in items:
        if member.split("/")[-1] in item["name"]:
            print("  ", item["name"])
    raise SystemExit(1)


if __name__ == "__main__":
    main()
