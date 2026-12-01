#!/usr/bin/env python3
"""
Decoder for Rapiscan proprietary .RCF X-ray image archives (reverse-engineered).

Validated on Rapiscan 618XR (914 and 944 detectors) and 920CX (686 detectors)
archives. Re-validate on new machines or software versions (see `check_decode`).
Full format notes: FORMAT.md.

File layout (as observed):
  - An 8-byte prefix, then chunks. Each chunk starts with 12 bytes in clear:
        marker 11 11 FF FF, uint32 type, uint32 format version (a YYYYMMDD date)
  - Every byte after those 12 is scrambled: rotated by 3, 5, 2 or 7 bits
    depending on its absolute file offset mod 4 (see `unscramble`).
  - Type 2 = scan header: lines, detectors per line, bits per sample, scanner
    model, serial, tag, scan time, original path, detector geometry map.
  - Type 3 = image, 128 lines per chunk after a 16-byte sub-header
    (payload bytes, lines, chunk index, 1).
  - One pixel = two little-endian uint16 samples:
        channel A (lower noise, higher contrast -> likely LOW energy)
        channel B (higher noise, lower contrast -> likely HIGH energy)
    Detectors are stored from the bottom of the tunnel to the top.

The scanner normalises both channels so that air = 0xE370 (58224). Pixels
that are 0xFFFF in both channels carry no data. Whether the scale is linear
is NOT known: calibrate with a step wedge before doing quantitative physics.

Usage:
    python rcf_decode.py file.RCF [more.RCF ...] --out outdir
    python rcf_decode.py file.RCF --info
    python rcf_decode.py file.RCF --mode a attA ratio [--window full | --lo L --hi H] [--cmap inferno]
Writes, per file: <name>.npz (chan_a, chan_b as uint16, shape lines x rows,
row 0 = top of the tunnel, plus the header metadata) and <name>_preview.png
(high byte of both channels side by side, lines left to right). With --mode,
one <name>_<mode>.png per view instead of the preview, rendered like the
viewer: same views, Auto window, slider units and colour maps. Existing
outputs are skipped unless --force is given.
"""

from __future__ import annotations

import argparse
import re
import struct
import sys
from dataclasses import asdict, dataclass, field
from datetime import datetime
from pathlib import Path

import numpy as np
from PIL import Image

MARKER = b"\x11\x11\xff\xff"
CHUNK_HEADER = 12        # marker, type, version: in clear
IMAGE_SUBHEADER = 16     # payload bytes, lines, chunk index, 1
TYPE_HEADER, TYPE_IMAGE, TYPE_SOFTWARE = 2, 3, 32
KEY = (3, 5, 2, 7)       # rotate-left amount by absolute file offset mod 4
AIR = 0xE370             # air level both channels are normalised to
NO_DATA = 0xFFFF
LINES_PER_CHUNK = 128
MIN_DET, MAX_DET = 200, 1500  # plausible detector counts per line


# ------------------------------------------------------------------ chunks

def _rol8_table(s: int) -> np.ndarray:
    i = np.arange(256, dtype=np.uint16)
    return (((i << s) | (i >> (8 - s))) & 0xFF).astype(np.uint8)


ROL = [_rol8_table(k) for k in KEY]


def unscramble(buf: bytes, abs_offset: int) -> bytes:
    """Undo the byte rotation of `buf`, which starts at `abs_offset` in the file."""
    src = np.frombuffer(buf, dtype=np.uint8)
    out = np.empty_like(src)
    for k in range(4):
        start = (k - abs_offset) % 4  # first index whose file offset is k mod 4
        out[start::4] = ROL[k][src[start::4]]
    return out.tobytes()


@dataclass
class Chunk:
    offset: int
    type: int
    version: int
    body: bytes  # unscrambled, starts at chunk offset 12


def read_chunks(data: bytes) -> list[Chunk]:
    starts = [m.start() for m in re.finditer(re.escape(MARKER), data)
              if m.start() + CHUNK_HEADER <= len(data)
              and struct.unpack_from("<I", data, m.start() + 4)[0] < 256]
    bounds = starts + [len(data)]
    chunks = []
    for a, b in zip(starts, bounds[1:]):
        ctype, version = struct.unpack_from("<II", data, a + 4)
        chunks.append(Chunk(a, ctype, version, unscramble(data[a + CHUNK_HEADER:b], a + CHUNK_HEADER)))
    return chunks


# ------------------------------------------------------------------ scan header

@dataclass
class ScanInfo:
    lines: int | None = None
    detectors: int | None = None
    bits: int | None = None
    tag: str = ""
    user: str = ""
    model: str = ""
    serial: str = ""
    site: str = ""
    time: datetime | None = None
    path: str = ""
    software: str = ""
    geometry: tuple[list[int], list[int]] | None = None  # (detector, display) breakpoints
    header_version: int | None = None
    notes: list[str] = field(default_factory=list)


_UTF16 = re.compile(rb"(?:[\x20-\x7e]\x00){2,}")


def _strings(body: bytes) -> dict[int, str]:
    return {m.start(): m.group().decode("utf-16le") for m in _UTF16.finditer(body) if m.start() % 2 == 0}


def _breakpoints(text: str) -> list[int] | None:
    if not re.fullmatch(r"\d+(?:,\d+)+", text):
        return None
    values = [int(v) for v in text.split(",")]
    return values if all(a < b for a, b in zip(values, values[1:])) else None


def parse_header(chunk: Chunk, info: ScanInfo) -> None:
    body = chunk.body
    info.header_version = chunk.version
    words = struct.unpack_from(f"<{min(len(body), 64) // 4}I", body)
    # "4 bytes per pixel, 16 bits per sample, N detectors" sits at offset 32 in
    # the 2013 layout and 36 in the 2021 layout (one extra uint32 at offset 20).
    for k in range(2, len(words) - 2):
        if words[k] in (2, 4, 8) and words[k + 1] in (8, 12, 14, 16) and MIN_DET <= words[k + 2] <= MAX_DET:
            _, info.bits, info.detectors = words[k:k + 3]
            shift = 4 * k - 32
            break
    else:
        info.notes.append("scan header layout not recognised")
        return
    info.lines = words[1] or None
    strings = _strings(body)
    info.tag = strings.get(48 + shift, "")
    info.user = strings.get(90 + shift, "")
    info.serial = strings.get(568 + shift, "")
    info.site = strings.get(772 + shift, "")
    for text in strings.values():
        if not info.model and re.fullmatch(r"\d{3}[A-Z][A-Z0-9]*", text):
            info.model = text
        if not info.path and re.match(r"[A-Za-z]:\\", text):
            info.path = text
    bps = [b for b in (_breakpoints(t) for _, t in sorted(strings.items())) if b]
    if len(bps) >= 2:
        info.geometry = (bps[-2], bps[-1])
    ts = 348 + shift  # Windows SYSTEMTIME
    if len(body) >= ts + 16:
        y, mo, _dow, d, h, mi, s, ms = struct.unpack_from("<8H", body, ts)
        try:
            if 1990 <= y <= 2100:
                info.time = datetime(y, mo, d, h, mi, s, ms * 1000)
        except ValueError:
            pass


def parse_info(chunks: list[Chunk]) -> ScanInfo:
    info = ScanInfo()
    for c in chunks:
        if c.type == TYPE_HEADER and info.detectors is None:
            parse_header(c, info)
        elif c.type == TYPE_SOFTWARE and not info.software:
            text = next(iter(_strings(c.body).values()), "")  # "date logiciel: <build>"
            info.software = text.split(":", 1)[-1].strip()
    return info


# ------------------------------------------------------------------ image

def width_from_subheaders(images: list[Chunk]) -> int | None:
    widths = set()
    for c in images:
        nbytes, lines = struct.unpack_from("<II", c.body)
        if lines == 0 or nbytes != len(c.body) - IMAGE_SUBHEADER or nbytes % (4 * lines):
            return None
        widths.add(nbytes // 4 // lines)
    if len(widths) == 1 and MIN_DET <= (w := widths.pop()) <= MAX_DET:
        return w
    return None


def width_from_chunks(chunk_words: list[int]) -> int | None:
    """Every image chunk but the last holds LINES_PER_CHUNK lines."""
    if len(chunk_words) < 2:
        return None
    full = chunk_words[:-1]
    if len(set(full)) != 1 or full[0] % LINES_PER_CHUNK:
        return None
    w = full[0] // LINES_PER_CHUNK
    return w if MIN_DET <= w <= MAX_DET and chunk_words[-1] % w == 0 else None


def detect_width(a: np.ndarray) -> int:
    """Last resort: pixel i and i+N are neighbours, so pick the N where they
    differ least, preferring an N that divides the pixel count exactly."""
    a = (a >> 8).astype(np.int16)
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


def geometry_index(src: list[int], dst: list[int], detectors: int) -> np.ndarray | None:
    """Display row -> stored detector (nearest neighbour), or None for the identity."""
    if len(src) != len(dst) or src == dst or src[0] != 0 or dst[0] != 0 or src[-1] != detectors:
        return None
    pos = np.interp(np.arange(dst[-1]) + 0.5, dst, src)
    return np.clip(np.floor(pos).astype(np.int64), 0, detectors - 1)


@dataclass
class Scan:
    chan_a: np.ndarray  # uint16, (lines, rows), row 0 = top of the tunnel
    chan_b: np.ndarray
    info: ScanInfo
    detectors: int      # stored detectors per line
    how: str            # where the detector count came from
    geometry_applied: bool


def decode_scan(path: Path, geometry: bool = True) -> Scan:
    chunks = read_chunks(path.read_bytes())
    info = parse_info(chunks)
    images = [c for c in chunks if c.type == TYPE_IMAGE]
    if not images:
        raise ValueError(f"no image chunks (type {TYPE_IMAGE}) found; this may not be an RCF file")
    payload = b"".join(c.body[IMAGE_SUBHEADER:] for c in images)
    words = len(payload) // 4
    if words < MIN_DET * 2:
        raise ValueError(f"image data too small to decode ({words} px)")
    pixels = np.frombuffer(payload[: words * 4], dtype="<u2").reshape(-1, 2)
    a, b = pixels[:, 0], pixels[:, 1]
    if info.detectors:
        det, how = info.detectors, "scan header"
    elif (det := width_from_subheaders(images)) is not None:
        how = "image chunk headers"
    elif (det := width_from_chunks([(len(c.body) - IMAGE_SUBHEADER) // 4 for c in images])) is not None:
        how = "chunk layout"
    else:
        det, how = detect_width(a), "estimated from data"
    lines = words // det
    if lines == 0:
        raise ValueError(f"{det} detectors per line is more than the {words} px in the file")
    if words % det:
        how += f", {words % det} trailing px dropped"
    if info.lines and info.lines != lines:
        how += f", header says {info.lines} lines"
    a, b = a[: lines * det].reshape(lines, det), b[: lines * det].reshape(lines, det)
    applied = False
    if geometry and info.geometry and (index := geometry_index(*info.geometry, det)) is not None:
        a, b, applied = a[:, index], b[:, index], True
    # Stored bottom to top: flip so row 0 is the top of the tunnel.
    return Scan(np.ascontiguousarray(a[:, ::-1]), np.ascontiguousarray(b[:, ::-1]), info, det, how, applied)


def decode(path: Path) -> tuple[np.ndarray, np.ndarray]:
    """Return (chan_a, chan_b) as uint16 arrays of shape (lines, rows)."""
    scan = decode_scan(path)
    return scan.chan_a, scan.chan_b


# ------------------------------------------------------------------ values

def check_decode(img: np.ndarray) -> float:
    """Smoothness score on the high byte: mean absolute neighbour difference.
    Correct decoding gives ~2 (channel A) to ~5 (channel B); a wrong rotation
    gives > 40. A large value on a new file means the encoding changed."""
    f = (img >> 8).astype(float)
    return float(np.abs(np.diff(f, axis=0)).mean() + np.abs(np.diff(f, axis=1)).mean()) / 2


def air_level(img: np.ndarray) -> int:
    """0xE370 when the scan follows the scanner's normalisation, else the histogram peak."""
    hist = np.bincount((img >> 8).ravel(), minlength=256)
    hist[0] = hist[255] = 0
    peak = int(np.argmax(hist))
    return AIR if peak == AIR >> 8 else peak * 256 + 128


def no_data(chan_a: np.ndarray, chan_b: np.ndarray) -> np.ndarray:
    """Pixels without data: 0xFFFF in both channels (a single 0xFFFF is a valid bright sample)."""
    return (chan_a == NO_DATA) & (chan_b == NO_DATA)


def attenuation(img: np.ndarray, air: float | None = None, mask: np.ndarray | None = None) -> np.ndarray:
    """-ln(I / I_air). air defaults to `air_level`; pixels in `mask` (e.g.
    `no_data(chan_a, chan_b)`) are set to NaN, as in the viewer."""
    f = img.astype(float)
    if air is None:
        air = air_level(img)
    out = -np.log(np.clip(f, 1, None) / air)
    if mask is not None:
        out[mask] = np.nan
    return out


# ------------------------------------------------------------------ rendering
# Same maths as rcf-viewer.html, so --mode/--window/--lo/--hi/--cmap give the
# image the viewer shows with the same view, window sliders and colour map.

MODES = ("a", "b", "attA", "attB", "ratio")
MODE_LABEL = {"a": "channel A", "b": "channel B", "attA": "attenuation A",
              "attB": "attenuation B", "ratio": "ratio A/B"}
FULL_RANGE = {"a": (0.0, 65535.0), "b": (0.0, 65535.0), "attA": (-0.2, 3.0),
              "attB": (-0.2, 3.0), "ratio": (0.5, 2.0)}  # the viewer's slider ranges
MODE_SCALE = {"a": "channel", "b": "channel", "attA": "attenuation", "attB": "attenuation", "ratio": "ratio"}


def _ramp(stops: list[tuple[int, int, int]]) -> np.ndarray:
    lut = np.empty((256, 3), dtype=np.uint8)
    span = len(stops) - 1
    for i in range(256):
        t = i / 255 * span
        k = min(int(np.floor(t)), span - 1)
        f = t - k
        for c in range(3):
            lut[i, c] = int(np.floor(stops[k][c] + (stops[k + 1][c] - stops[k][c]) * f + 0.5))
    return lut


CMAPS = {
    "gray": _ramp([(0, 0, 0), (255, 255, 255)]),
    "grayInv": _ramp([(255, 255, 255), (0, 0, 0)]),
    "inferno": _ramp([(0, 0, 4), (66, 10, 104), (147, 38, 103), (221, 81, 58), (252, 165, 10), (252, 255, 164)]),
    "diverge": _ramp([(33, 102, 172), (146, 197, 222), (247, 247, 247), (244, 165, 130), (178, 24, 43)]),
}


def view_values(scan: Scan, mode: str) -> np.ndarray:
    """float32 (lines, rows) values of one view; NaN where the viewer leaves a pixel empty."""
    a, b = scan.chan_a, scan.chan_b
    if mode == "a":
        return a.astype(np.float32)
    if mode == "b":
        return b.astype(np.float32)
    mask = no_data(a, b)
    att = {}
    for name, img in (("attA", a), ("attB", b)):
        lut = (-np.log(np.maximum(np.arange(65536, dtype=np.float64), 1.0) / air_level(img))).astype(np.float32)
        att[name] = lut[img]
        att[name][mask] = np.nan
    if mode in att:
        return att[mode]
    if mode == "ratio":
        out = np.full(a.shape, np.nan, dtype=np.float32)
        np.divide(att["attA"], att["attB"], out=out, where=att["attB"] > 0.03)
        return out
    raise ValueError(f"unknown mode {mode}")


def auto_window(values: np.ndarray, mode: str) -> tuple[float, float]:
    """The viewer's Auto window: 0.5th-99.5th percentile (2nd-98th for the ratio)
    of every 5th pixel, empty pixels skipped."""
    sample = values.ravel()[::5]
    sample = np.sort(sample[np.isfinite(sample)])
    if sample.size == 0:
        return FULL_RANGE[mode]
    lo_p, hi_p = (0.02, 0.98) if mode == "ratio" else (0.005, 0.995)
    pick = lambda p: float(sample[min(sample.size - 1, int(np.floor(p * sample.size)))])
    lo, hi = pick(lo_p), pick(hi_p)
    return (lo, lo + 1.0) if hi - lo < 1e-6 else (lo, hi)


def render(values: np.ndarray, lo: float, hi: float, cmap: str) -> np.ndarray:
    """RGB image, lines left to right and row 0 at the top (the viewer at rotation 0).
    Empty pixels are mid grey."""
    view = values.T.astype(np.float64)
    finite = np.isfinite(view)
    index = np.zeros(view.shape, dtype=np.int64)
    index[finite] = np.clip(np.floor((view[finite] - lo) / max(hi - lo, 1e-9) * 255 + 0.5), 0, 255)
    rgb = CMAPS[cmap][index]
    rgb[~finite] = 128
    return rgb


# ------------------------------------------------------------------ CLI

def describe(scan: Scan) -> list[tuple[str, str]]:
    i = scan.info
    rows = [
        ("Scanner", " ".join(x for x in (i.model, f"#{i.serial}" if i.serial else "") if x)),
        ("Scan time", i.time.isoformat(sep=" ", timespec="milliseconds") if i.time else ""),
        ("Tag", i.tag), ("User", i.user), ("Site", i.site), ("Software", i.software),
        ("Original path", i.path),
        ("Decoded", f"{scan.chan_a.shape[0]} lines x {scan.detectors} detectors ({scan.how})"
                    + (f", geometry map -> {scan.chan_a.shape[1]} rows" if scan.geometry_applied else "")),
        ("Geometry", f"{','.join(map(str, i.geometry[0]))} -> {','.join(map(str, i.geometry[1]))}" if i.geometry else ""),
        ("Air level", f"A {air_level(scan.chan_a)}, B {air_level(scan.chan_b)}"),
    ]
    return [(k, v) for k, v in rows if v] + [("Note", n) for n in i.notes]


def export(path: Path, args: argparse.Namespace) -> None:
    if args.info:
        print(path.name)
        for key, value in describe(decode_scan(path, geometry=not args.no_geometry)):
            print(f"  {key:14} {value}")
        return
    npz = args.out / f"{path.stem}.npz"
    pngs = {m: args.out / f"{path.stem}_{m}.png" for m in args.mode} if args.mode \
        else {"preview": args.out / f"{path.stem}_preview.png"}
    todo = [p for p in (npz, *pngs.values()) if args.force or not p.exists()]
    if not todo:
        print(f"{path.name}: skipped, outputs exist (use --force to overwrite)")
        return
    scan = decode_scan(path, geometry=not args.no_geometry)
    a, b = scan.chan_a, scan.chan_b
    sa, sb = check_decode(a), check_decode(b)
    flag = "" if max(sa, sb) < 15 else "  <-- SUSPICIOUS, check encoding"
    i = scan.info
    who = ", ".join(x for x in (i.model, i.time.isoformat(sep=" ", timespec="seconds") if i.time else "") if x)
    print(f"{path.name}: {a.shape[0]} lines x {a.shape[1]} px ({scan.how}{', ' + who if who else ''}), "
          f"smoothness A={sa:.1f} B={sb:.1f}{flag}")
    if npz in todo:
        meta = {k: v for k, v in asdict(i).items() if v not in (None, "", [])}
        if i.time:
            meta["time"] = i.time.isoformat(timespec="milliseconds")
        if i.geometry:
            meta["geometry"] = f"{','.join(map(str, i.geometry[0]))} -> {','.join(map(str, i.geometry[1]))}"
        np.savez_compressed(npz, chan_a=a, chan_b=b,
                            detectors_stored=scan.detectors, geometry_applied=scan.geometry_applied,
                            **{f"meta_{k}": str(v) for k, v in meta.items()})
    for mode, png in pngs.items():
        if png not in todo:
            print(f"  {png.name}: skipped, exists (use --force to overwrite)")
            continue
        if mode == "preview":
            Image.fromarray(np.hstack([a.T >> 8, b.T >> 8]).astype(np.uint8)).save(png)
            continue
        values = view_values(scan, mode)
        if args.lo is not None:
            lo, hi = args.lo, args.hi
        elif args.window == "full":
            lo, hi = FULL_RANGE[mode]
        else:
            lo, hi = auto_window(values, mode)
        cmap = args.cmap or ("diverge" if mode == "ratio" else "gray")
        Image.fromarray(render(values, lo, hi, cmap), "RGB").save(png)
        digits = 0 if MODE_SCALE[mode] == "channel" else 3
        print(f"  {png.name}: {MODE_LABEL[mode]}, window {lo:.{digits}f} .. {hi:.{digits}f}, {cmap}")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("files", nargs="+", type=Path)
    ap.add_argument("--out", type=Path, default=Path("decoded"))
    ap.add_argument("--info", action="store_true", help="print the scan header and write nothing")
    ap.add_argument("--no-geometry", action="store_true",
                    help="do not apply the header's detector-to-display map (only changes 920CX scans)")
    ap.add_argument("--mode", nargs="+", choices=MODES, metavar="MODE",
                    help="write one rendered PNG per view, <name>_<mode>.png, instead of the preview: "
                         "a, b (channels), attA, attB (attenuation), ratio (attA/attB)")
    ap.add_argument("--cmap", choices=tuple(CMAPS),
                    help="colour map for --mode PNGs (default: gray, diverge for ratio)")
    ap.add_argument("--window", choices=("auto", "full"),
                    help="auto (default): the viewer's Auto window, per file; full: the whole slider "
                         "range (0-65535 for channels, -0.2-3 for attenuation, 0.5-2 for the ratio)")
    ap.add_argument("--lo", type=float, help="fixed window low, in the units of the viewer's sliders (with --hi)")
    ap.add_argument("--hi", type=float, help="fixed window high (with --lo)")
    ap.add_argument("--force", action="store_true", help="overwrite existing outputs (default: skip them)")
    args = ap.parse_args()
    if (args.lo is None) != (args.hi is None):
        ap.error("--lo and --hi must be given together")
    if args.lo is not None and args.hi < args.lo:
        ap.error("--hi must be greater than or equal to --lo")
    if args.lo is not None and args.window:
        ap.error("use either --window or --lo/--hi")
    if not args.mode and (args.cmap or args.window or args.lo is not None):
        ap.error("--cmap, --window and --lo/--hi apply to --mode PNGs; add --mode")
    if args.lo is not None and len({MODE_SCALE[m] for m in args.mode}) > 1:
        ap.error("--lo/--hi need modes on the same scale (a b, attA attB, or ratio)")
    if not args.info:
        args.out.mkdir(parents=True, exist_ok=True)

    failed = 0
    for path in args.files:
        try:
            export(path, args)
        except (OSError, ValueError) as exc:  # keep going with the other files
            failed += 1
            print(f"{path.name}: ERROR: {exc}", file=sys.stderr)
    if failed:
        print(f"{failed} of {len(args.files)} file(s) failed", file=sys.stderr)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
