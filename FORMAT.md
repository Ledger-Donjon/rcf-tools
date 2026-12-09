# Rapiscan .RCF format (reverse-engineered)

Observed on archives from a Rapiscan 618XR (software build 2018.321.4000.266, 914 and 944 detectors
per line) and a 920CX (build 2022.822.4000.670, 686 detectors). Re-check on other machines or
software versions.

## 1. Container

```
offset 0   8 bytes   file prefix 02 08 03 00 04 00 00 00   (meaning unknown, identical in all files)
offset 8   chunks, back to back, until EOF
```

Each chunk:

| off | size | field | notes |
|----:|-----:|-------|-------|
| 0   | 4 | marker `11 11 FF FF` | in clear |
| 4   | 4 | chunk type (u32 LE) | in clear |
| 8   | 4 | format version, decimal date YYYYMMDD (u32 LE) | in clear, e.g. `0x013217E2` = 20060130 |
| 12  | … | body | **scrambled** (see 2) |

There is no length field: a chunk runs to the next marker.

Chunk order seen: `6, 2, 3 × N, 32, 26, 27, 29`.

| type | version | content |
|-----:|---------|---------|
| 6  | 20060217 | job name: `u32 28` + UTF-16 "Auto Archive 0" |
| 2  | 20131002 (618XR) / 20210908 (920CX) | **scan header**: lines, detectors, bit depth, scanner model, serial, tag, user, LUTs, original path, scan time, geometry |
| 3  | 20060130 | image data, 128 lines per chunk |
| 32 | 20071228 | UTF-16 "date logiciel: <build>" (software build) |
| 26 | 20090812 | one flag byte per line |
| 27 | 20110124 | air-reference trace (512 or 612 u16 values) |
| 29 | 20111031 | small header + zero-filled buffer; unused in the files seen |

## 2. Scrambling

Every byte after the 12-byte chunk header is stored rotated. To unscramble, rotate it **left**
by an amount that depends on its **absolute file offset mod 4**:

| offset mod 4 | 0 | 1 | 2 | 3 |
|---|---|---|---|---|
| rotate left by | 3 | 5 | 2 | 7 |

Image chunks always start on a multiple of 4, which is why the first decoders, which rotated only
the high bytes of each sample by 5 and 7, worked. Type 27 chunks often start on an odd offset and
only decode with the absolute-offset rule.

## 3. Type 2: scan header (unscrambled)

Version 20131002 (618XR). Version 20210908 (920CX) inserts one extra u32 at offset 20, which
shifts the fields below by 4 bytes; its string slots are 120 bytes instead of 520, so it is
shorter (4 308 vs 9 432 bytes).

| off (2013) | type | example | meaning |
|---:|---|---|---|
| 0  | u32 | 1 | ? |
| 4  | u32 | 689 | **number of lines** |
| 20 | u32 | 1 | ? |
| 24 | u32 | 512 (612 on 920CX) | number of u16 values in the type 27 trace |
| 32 | u32 | 4 | **bytes per pixel** |
| 36 | u32 | 16 | **bits per sample** |
| 40 | u32 | 944 / 914 / 686 | **detectors per line** |
| 44 | u32 | 1 | ? |
| 48 | UTF-16 | SCREENER, SERVICE2 | tag (the suffix in the file name) |
| 90 | UTF-16 | Screener Screener | user name |
| 220 | UTF-16 | (Default) | profile |
| 324–344 | u32 × 6 | e.g. 5, 230, 1, 14822 | 336 increases over time across scans: probably a bag counter |
| 348 | SYSTEMTIME | 2026-11-13 Fri 16:42:58.672 | **scan time**: u16 year, month, weekday, day, hour, min, s, ms; matches the file name |
| 364 | UTF-16 | | serial |
| 526 | UTF-16 | 618XR / 920CX | **scanner model** (at 368 in the 2021 layout) |
| 568 | UTF-16 | | serial again |
| 610 | UTF-16 | Rapiscan | |
| 772 | UTF-16 | | site |
| 1096… | UTF-16 × 11 | `Lut/_P8_NEW.LUT`, `LUT\LR618XR.LUT`, … | colour / material lookup-table file names |
| 7872 | UTF-16 | `D:\Rapiscan Systems\Auto Archives\<YYYY-MM>\<YYYY-MM-DD>\<serial>_<timestamp>_<tag>` | original archive path |
| 8392 | UTF-16 | "0,944" / "0,37,93,139,203,649,686" | detector breakpoints, stored |
| 8912 | UTF-16 | "0,944" / "0,37,157,250,348,907,944" | detector breakpoints, display |

The two breakpoint lists are a **piecewise-linear map from detector index to display row**.
On the 618XR it is the identity. On the 920CX the 686 detectors are spread over 944 rows:
0–37 → 0–37, 37–93 → 37–157 (×2.1), 93–139 → 157–250, 139–203 → 250–348,
203–649 → 348–907, 649–686 → 907–944. This likely corrects for detector boards at different
distances and angles (L-shaped array). The tools apply it with nearest-neighbour sampling and
assume the breakpoints count detectors in stored order (0 = bottom of the tunnel); the data alone
does not prove that direction.

The 2021 header also ends with a block of float32 values (1.0, 1.0, 300.0, 200, −3, 24, −3, 0.1, …,
0.855, 0.805, 30.4), probably image-processing parameters.

## 4. Type 3: image chunk

Sub-header (16 bytes, unscrambled, from chunk offset 12):

| off | u32 | meaning |
|---:|---|---|
| 12 | payload bytes | e.g. 483 328 |
| 16 | lines in this chunk | 128, the last chunk fewer |
| 20 | chunk index | 0, 1, 2, … |
| 24 | 1 | ? |

The payload starts at chunk offset 28: `lines × detectors` pixels of 4 bytes, so
detectors = bytes / 4 / lines, which always matches the scan header.

A pixel is two little-endian **u16** samples:

```
bytes 0-1  channel A  (lower noise, higher contrast: likely low energy)
bytes 2-3  channel B  (likely high energy)
```

Detectors are stored from the bottom of the tunnel to the top.

Evidence that these are real 16-bit samples:

- the scan header says 16 bits per sample;
- 13–17 % of pixels are exactly `0xE370` in **both** channels, low byte included. That is the air
  level, written into areas without an object. The 8-bit "air ≈ 227" seen before is its high
  byte (`0xE3`). `0xFFFF` in both channels also appears in some scans, probably as a no-data marker;
- predicting a pixel from its neighbours is consistently more accurate with the low byte than with
  a random low byte. The gain is small: noise is mostly larger than one 8-bit step, so the low byte
  mainly helps in dark (high-attenuation) regions.

So the data is already normalised to air = `0xE370` = 58 224, and attenuation is
`-ln(I / 58224)`. Whether the scale is linear in intensity is not known: calibrate with a step
wedge before quantitative work.

## 5. Other chunks

- **Type 26**: u32 lines, u32 lines, u32 0, then one byte per line, 0 or 1. Lines with flag 1 hold
  more attenuating pixels than lines with flag 0 in every file, so it is probably an
  "object present" gate.
- **Type 27**: 7 × u32 header (the last is the byte count, 1024 or 1224), then 512 (612) u16 values
  all within ±150 of `0xE370`. Probably a running air-reference trace.
- **Type 29**: 5 × u32 header with varying values, then a zero-filled buffer.
- **Type 32**: software build string.
- **Type 6**: "Auto Archive 0".

## 6. Open questions

- File prefix `02 08 03 00 04 00 00 00`.
- Type 2 fields at offsets 0, 20, 44, 324–344, 7340 (= 200), 7864 (= 320).
- Type 27 header fields 0–5; type 29 header.
- Linearity of the 16-bit samples.
- Direction of the 920CX geometry breakpoints.
