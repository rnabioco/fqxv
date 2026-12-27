#!/usr/bin/env python3
"""Compress the texts of programs.rs with zlib, gzip and pigz and print its table.

Run it to add a text or to check another version of these programs:

    python3 tests/programs.py > tests/programs.txt
"""

import subprocess
import zlib


class Random:
    def __init__(self):
        self.x = 1

    def below(self, n):
        self.x = (self.x * 6364136223846793005 + 1442695040888963407) % 2**64
        return (self.x >> 33) % n


def fastq(size):
    r, out = Random(), bytearray()
    while len(out) < size:
        out += b"@run:1:%d:%d\n" % (1000 + len(out) // 5000, r.below(20000))
        out += bytes(b"ACGT"[r.below(4)] for _ in range(100)) + b"\n+\n"
        out += bytes(b"FFFFFFFF:,#"[r.below(11)] for _ in range(100)) + b"\n"
    return bytes(out[:size])


def noise(size):
    r = Random()
    return bytes(r.below(256) for _ in range(size))


def runs(size):
    r, out = Random(), bytearray()
    while len(out) < size:
        out += bytes([65 + r.below(4)]) * r.below(300)
    return bytes(out[:size])


def copies(size):
    r, out = Random(), bytearray(b"start")
    while len(out) < size:
        at = len(out) - 1 - r.below(min(len(out), 40000))
        out += out[at : at + r.below(40)]
        out.append(r.below(256))
    return bytes(out[:size])


def run(text, *command):
    # Without a name and time the header has 10 bytes.
    return subprocess.run(command, input=text, stdout=subprocess.PIPE, check=True).stdout[10:-8]


def stream(text, level, mem):
    z = zlib.compressobj(level, zlib.DEFLATED, -15, mem)
    return z.compress(text) + z.flush()


texts = {
    "fastq": fastq(200_000),
    "noise": noise(100_000),
    "runs": runs(150_000),
    "copies": copies(150_000),
    "short": b"hello hello hello",
}
for name, text in texts.items():
    programs = {
        "zlib8": lambda level: stream(text, level, 8),
        "zlib9": lambda level: stream(text, level, 9),
        "gzip": lambda level: run(text, "gzip", "-nc", f"-{level}"),
        "pigz": lambda level: run(text, "pigz", "-nc", "-p4", f"-{level}"),
    }
    for program, compress in programs.items():
        sums = [f"{zlib.crc32(compress(level)):08x}" for level in range(1, 10)]
        print(name, program, *sums)
