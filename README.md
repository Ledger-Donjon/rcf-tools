# RCF tools

Tools to read Rapiscan proprietary `.RCF` X-ray scans (Rapiscan 618XR and 920CX) and compare devices.

| File | Purpose |
|------|---------|
| `rcf-viewer.html` | Self-contained browser viewer: folder explorer, dual-energy views, region measurements. Works offline. |
| `rcf_decode.py` | Batch decoder: exports both 16-bit energy channels and the scan header to `.npz` plus a preview PNG. |
| `FORMAT.md` | Reverse-engineered file format notes. |

## Viewer

Open `rcf-viewer.html` in a recent browser (Chrome, Edge, Firefox, Safari). No server and no network access are needed; files are decoded locally and never leave the machine.

- **Open folder** loads a folder tree. In Chrome and Edge only `.RCF` files are read; other browsers
  fall back to a folder upload dialog that lists every file, but only `.RCF` files are used.
- Files are grouped by folder or by acquisition date, parsed from the file name
  `<device>_<YYYYMMDDhhmmssSSS>_<tag>.RCF` (e.g. `6201219_20261028162201833_SCREENER.RCF` = 2026-10-28 16:22:01.833).
  Files renamed by hand keep their name in the list and are dated from the scan header.
- ↑ / ↓ step through scans; the next scans are decoded in advance.
- Zoom with **Fit / 1× / 2× / 4×**, or freely: pinch with two fingers (touch screen or trackpad) or Ctrl + mouse wheel; the point under the fingers or cursor stays in place. Two fingers also pan while pinching.
- Views: channel A, channel B (16-bit), attenuation −ln(I/I₀) of each with I₀ = 58224 (air), and the attenuation ratio A/B.
- **Auto window** sets the contrast window to the 0.5th–99.5th percentiles of the current view
  (2nd–98th for the ratio); the window is then kept when changing scans until pressed again.
- The **Scan** panel shows the header: scanner model and serial, scan time, tag, user, software build,
  original path, detector geometry and air level.
- Row 0 is the top of the tunnel, as in the decoder preview. 920CX scans are drawn with the scanner's
  detector geometry map (686 detectors over 944 rows).
- **Select region** measures mean and standard deviation in a rectangle; the region and the contrast window are kept across scans. Measurements can be copied as TSV.

Folder selection is not available on iOS and not always on Android; use **Open files** there.

## Decoder

```bash
pip install numpy pillow
python rcf_decode.py path/to/*.RCF --out decoded
```

Writes `<name>.npz` with `chan_a`, `chan_b` (`uint16`, lines × rows, row 0 = top of the tunnel) and the
header as `meta_*` strings, plus `<name>_preview.png` (high byte of both channels). Prints a smoothness
score per file; a high score means the encoding differs from the validated one.

```bash
python rcf_decode.py scan.RCF --info          # print the scan header only
python rcf_decode.py scan.RCF --no-geometry   # keep the 920CX detectors as stored
```

Rendered PNGs, identical to what the viewer shows for the same view and window:

```bash
python rcf_decode.py *.RCF --mode a attA ratio                 # Auto window per file
python rcf_decode.py *.RCF --mode attA attB --window full --cmap inferno
python rcf_decode.py *.RCF --mode a b --lo 20000 --hi 60000    # same window for every file
```

- `--mode a b attA attB ratio` writes one `<name>_<mode>.png` per view instead of the preview.
- `--window auto` (default) is the viewer's **Auto window**, computed per file; `--window full` is the
  whole slider range (0–65535 for channels, −0.2–3 for attenuation, 0.5–2 for the ratio).
- `--lo` / `--hi` set the window in the units of the viewer's **Window low / high** sliders; use them to
  compare files with one window. They need modes on the same scale.
- `--cmap gray|grayInv|inferno|diverge` (default gray, diverge for the ratio).
- Existing outputs are skipped; `--force` overwrites them.

Earlier versions exported `uint8` channels (the high byte only) in file order, bottom of the tunnel
first; use `chan_a[:, ::-1] >> 8` to compare with old exports of 618XR scans.

## RCF format (reverse-engineered)

Summary; details, offsets and open questions in [FORMAT.md](FORMAT.md).

- An 8-byte prefix, then chunks starting with `11 11 FF FF`, a `uint32` type and a `uint32` format version
  (a `YYYYMMDD` date), in clear.
- The rest of each chunk is scrambled: every byte is rotated by 3, 5, 2 or 7 bits depending on its absolute
  file offset mod 4.
- Type 2 is the scan header: lines, detectors per line (944, 914 and 686 seen so far), 16 bits per sample,
  scanner model, serial, tag, scan time to the millisecond, original archive path, and a
  detector-to-display geometry map (identity on the 618XR, piecewise on the 920CX).
- Type 3 chunks hold the image, 128 lines each. One pixel = two `uint16` channels:
  - channel A (lower noise, higher contrast, likely low energy),
  - channel B (likely high energy).
  Detectors are stored from the bottom of the tunnel to the top.
- Values are transmitted intensity normalised so that air = `0xE370` (58224) in both channels; `0xFFFF` in
  both channels marks no data. Linearity is unknown; calibrate with a step wedge before quantitative work.

## Data handling

Scans are excluded by `.gitignore`. Do not commit `.RCF` files, exports, or measurement tables that identify devices.
