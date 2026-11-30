#!/usr/bin/env python3
"""
Decoder for Rapiscan proprietary .RCF X-ray image archives (reverse-engineered).

Validated on ONE file from a Rapiscan 618XR (SCREENER archive, 2026-10-26).
Re-validate on new files before trusting results (see `check_decode`).

File layout (as observed):
  - The file is a sequence of chunks, each starting with the marker 11 11 FF FF.
  - Chunk header = 7 little-endian uint32:
        [marker, type, ?, ?, ?, first_record_index, records_in_chunk]
  - Chunks of type 3 hold the image. Their payload (after the 28-byte header)
    is a series of records. Records concatenated in file order give the scan.
  - Each pixel is one uint32 = two uint16 channels (presumably the two energy
    levels of the dual-energy detector):
        channel A = bits 0-15  (lower noise, higher contrast -> likely LOW energy)
        channel B = bits 16-31 (higher noise, lower contrast -> likely HIGH energy)
  - Within each uint16, the HIGH byte is bit-rotated (obfuscated):
        channel A high byte: rotate left by 5 to decode
        channel B high byte: rotate left by 7 to decode
    The LOW byte looks like noise at this signal level; its encoding could not
    be confirmed, so only the 8-bit high byte is used by default.
  - Image geometry: N detector pixels per line; scan length = number of lines.
    N is not stored in clear: it is detected from the data (seen so far: 944 and 686).

Values are transmitted intensities (air ~227/255, denser material -> lower).
Whether the scale is linear or log-compressed is NOT known: calibrate with a
step wedge of known thicknesses before doing quantitative physics.

Usage:
    python rcf_decode.py file.RCF [more.RCF ...] --out outdir
Writes, per file: <name>.npz (chan_a, chan_b, uint8, shape lines x detectors)
and <name>_preview.png (both channels side by side, rotated like the PNG export).
"""

import argparse
import re
import struct
from pathlib import Path

import numpy as np
from PIL import Image

MARKER = b"\x11\x11\xff\xff"
HEADER_SIZE = 28
IMAGE_CHUNK_TYPE = 3
MIN_DET, MAX_DET = 200, 1500  # search range for the detector count per line
ROT_A = 5                # decoding rotation for channel A high byte
ROT_B = 7                # decoding rotation for channel B high byte


def rol8(x: np.ndarray, s: int) -> np.ndarray:
    x = x.astype(np.uint16)
    return (((x << s) | (x >> (8 - s))) & 0xFF).astype(np.uint8)


def read_image_payload(path: Path) -> bytes:
    data = path.read_bytes()
    starts = [m.start() for m in re.finditer(re.escape(MARKER), data)] + [len(data)]
    payload = []
    for a, b in zip(starts[:-1], starts[1:]):
        chunk_type = struct.unpack_from("<I", data, a + 4)[0]
        if chunk_type == IMAGE_CHUNK_TYPE:
            payload.append(data[a + HEADER_SIZE:b])
    if not payload:
        raise ValueError(f"{path.name}: no image chunks (type {IMAGE_CHUNK_TYPE}) found")
    return b"".join(payload)


def detect_width(a: np.ndarray) -> int:
    """Detector count per line: pixel i and i+N are neighbours, so pick the N where
    they differ least, preferring an N that divides the pixel count exactly."""
    a = a.astype(np.int16)
    n = len(a)
    scores = {}
    for w in range(MIN_DET, min(MAX_DET, n - 1) + 1):
        k = min(60000, n - w)
        scores[w] = float(np.abs(a[w:w + k:2] - a[:k:2]).mean())
    best = min(scores, key=scores.get)
    divisors = [w for w in scores if n % w == 0]
    if divisors:
        best_div = min(divisors, key=scores.get)
        if scores[best_div] <= scores[best] * 1.15:
            return best_div
    return best


def decode(path: Path) -> tuple[np.ndarray, np.ndarray]:
    """Return (chan_a, chan_b) as uint8 arrays of shape (lines, detectors)."""
    raw = read_image_payload(path)
    words = np.frombuffer(raw[: len(raw) // 4 * 4], dtype="<u4")
    chan_a = rol8((words >> 8) & 0xFF, ROT_A)
    chan_b = rol8((words >> 24) & 0xFF, ROT_B)
    det = detect_width(chan_a)
    lines = len(words) // det
    return chan_a[: lines * det].reshape(lines, det), chan_b[: lines * det].reshape(lines, det)


def check_decode(img: np.ndarray) -> float:
    """Smoothness score: mean absolute neighbour difference. Correct decoding of
    the validated file gives ~2 (channel A) to ~5 (channel B); a wrong rotation
    gives > 40. A large value on a new file means the encoding changed."""
    f = img.astype(float)
    return float(np.abs(np.diff(f, axis=0)).mean() + np.abs(np.diff(f, axis=1)).mean()) / 2


def attenuation(img: np.ndarray, air_level: float | None = None) -> np.ndarray:
    """-ln(I / I_air). air_level defaults to the 99th percentile (empty tunnel)."""
    f = img.astype(float)
    if air_level is None:
        air_level = np.percentile(f, 99)
    return -np.log(np.clip(f, 1, None) / air_level)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("files", nargs="+", type=Path)
    ap.add_argument("--out", type=Path, default=Path("decoded"))
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    for path in args.files:
        a, b = decode(path)
        sa, sb = check_decode(a), check_decode(b)
        flag = "" if max(sa, sb) < 15 else "  <-- SUSPICIOUS, check encoding"
        print(f"{path.name}: {a.shape[0]} lines x {a.shape[1]} px, smoothness A={sa:.1f} B={sb:.1f}{flag}")
        np.savez_compressed(args.out / f"{path.stem}.npz", chan_a=a, chan_b=b)
        Image.fromarray(np.hstack([a.T, b.T])).save(args.out / f"{path.stem}_preview.png")


if __name__ == "__main__":
    main()
