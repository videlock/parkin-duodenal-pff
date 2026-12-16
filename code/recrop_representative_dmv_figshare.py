#!/usr/bin/env python3
"""Regenerate the Figure 1A/B brainstem micrographs from the deposited section images.

Reads the per-section TIFFs of the figshare image set (`brainstem_pS129_sections/`,
with its `image_manifest.csv`) and writes, for each representative DMV field:

  rep_<mouse>_<plate>_<group>_1250x350um_bar200um.png      raw pixels + scale bar
  rep_<mouse>_<plate>_<group>_1250x350um_bar200um_wb.png   white-balanced (Figure 1A)
  inset_6835-3_93_PKO_PFF_320x172um_bar50um.png            Figure 1B inset

It needs only numpy and Pillow. Nothing is read from the annotation database or the
original stitched canvases: the field positions below are fixed pixel coordinates in
the deposited section images.

    python3 code/recrop_representative_dmv_figshare.py [SECTIONS_DIR] [OUT_DIR]
        SECTIONS_DIR  default: brainstem_pS129_sections/ beside code/ or in the Figshare download
        OUT_DIR       default: images/figure_crops/ beside code/
        --ids 11228,11090   only those fields (white balance and inset are then skipped
                            unless all the fields they need are included)
        --raw-orientation   do not apply the per-section rotation / mirror

How the fields are defined
  Every field is the same physical size, FIELD_UM (1250 x 350 um), centered on a
  "snapshot box" the scorer drew at the dorsal motor nucleus of the vagus. `center_px`
  is that center in the pixel coordinates of the deposited section image (x right,
  y down, origin top-left, before any rotation). Pixel size comes from the manifest
  (`um_per_px`, 0.8 for all of these), so the field is 1562 x 438 px, taken at full
  resolution with no resampling. A part of the field falling outside the section
  image would be filled with white and reported; none does at the default size.
  Section 4691-3 XY05-01 was mounted upside down and is turned 180 degrees so that
  dorsal is up in all panels.

Scale bar: BAR_UM (200 um = 250 px), black, bottom right, no label.

White balance (the `_wb` files, as used in the figure)
  One gain per color channel, shared by the four compared panels, derived from their
  pooled background (mean RGB of the brightest 5 % of pixels in each field, averaged
  over the four). The gains make that pooled background neutral while keeping its
  mean brightness, so exposure is unchanged and differences between groups are kept.
  The fifth field (6835-3, source of the inset) gets the same gains but does not
  contribute to them. No contrast, gamma or curve changes.

Inset (Figure 1B)
  INSET["box_px"] is a 400 x 215 px (320 x 172 um) window of the white-balanced
  6835-3 field, written at 2x by Lanczos interpolation (800 x 430 px) with a 50 um
  bar. The 2x is interpolation for print size, not added resolution.
"""
import argparse
import csv
import os
import sys
from pathlib import Path

try:
    import numpy as np
    from PIL import Image
except ImportError as exc:
    sys.exit(f"{exc}. Install image dependencies with python3 -m pip install numpy Pillow.")

ROOT = Path(__file__).resolve().parents[1]
FIELD_UM = (1250.0, 350.0)             # common field, um (w, h)
BAR_UM = 200.0
BG_PCT = 95                            # background = pixels above this luminance percentile

# id = the scorer's snapshot-box id (used only as a label and for --ids).
# center_px = center of the field in the deposited section image, raw orientation.
FIELDS = {
    11088: dict(mouse="4723-2", section_id="XY09-01",  plate=96, group="WT_PBS",
                center_px=(3064.0, 812.0),  rotation=0,   mirror=0),
    11089: dict(mouse="4691-3", section_id="XY05-01",  plate=93, group="PKO_PBS",
                center_px=(3140.0, 2481.0), rotation=180, mirror=0),
    11090: dict(mouse="6825-2", section_id="XY13-05",  plate=93, group="PKO_PFF",
                center_px=(3308.0, 842.0),  rotation=0,   mirror=0),
    11091: dict(mouse="4719-1", section_id="XY01-09R", plate=96, group="WT_PFF",
                center_px=(3488.0, 829.0),  rotation=0,   mirror=0),
    11228: dict(mouse="6835-3", section_id="XY01-13R", plate=93, group="PKO_PFF",
                center_px=(3554.0, 913.0),  rotation=0,   mirror=0),
}
WB_FROM = (11088, 11089, 11090, 11091)     # the four compared panels define the gains
INSET = dict(parent=11228,
             box_px=(533, 115, 400, 215),  # x, y, w, h in the oriented 1562 x 438 field
             upsample=2, bar_um=50.0,
             name="inset_6835-3_93_PKO_PFF_320x172um_bar50um.png")


def read_manifest(sections_dir):
    with open(sections_dir / "image_manifest.csv", newline="") as f:
        return {(r["mouse"], r["section_id"]): r for r in csv.DictReader(f)}


def crop_field(sections_dir, row, spec, orient):
    """The FIELD_UM window around spec['center_px'], oriented, as an RGB uint8 array."""
    umpp = float(row["um_per_px"])
    fw, fh = round(FIELD_UM[0] / umpp), round(FIELD_UM[1] / umpp)
    arr = np.asarray(Image.open(sections_dir / row["image_file"]).convert("RGB"))
    H, W = arr.shape[:2]
    if (W, H) != (int(row["width_px"]), int(row["height_px"])):
        sys.exit(f"{row['image_file']}: {W}x{H} px, manifest says "
                 f"{row['width_px']}x{row['height_px']}")
    cx, cy = spec["center_px"]
    x0, y0 = int(round(cx - fw / 2)), int(round(cy - fh / 2))
    x1, y1 = x0 + fw, y0 + fh
    clipped = x0 < 0 or y0 < 0 or x1 > W or y1 > H
    xa, ya, xb, yb = max(0, x0), max(0, y0), min(W, x1), min(H, y1)
    out = np.full((fh, fw, 3), 255, np.uint8)
    out[ya - y0:yb - y0, xa - x0:xb - x0] = arr[ya:yb, xa:xb]
    im = Image.fromarray(out)
    if orient:
        if spec["mirror"]:
            im = im.transpose(Image.Transpose.FLIP_LEFT_RIGHT)
        if spec["rotation"]:
            im = im.rotate(-spec["rotation"], expand=True)
    return np.asarray(im).copy(), umpp, (x0, y0), clipped


def add_scale_bar(img, umpp, bar_um, pad=None, th=None, closed=True):
    """Black bar, bottom right; returns a copy. `pad` = gap to the edges and `th` =
    thickness, in px (defaults: 6 % and 2 % of the image height). `closed` includes the
    far edge row/column, as the original field export did (bar is then 1 px longer)."""
    h, w = img.shape[:2]
    bar_px = round(bar_um / umpp)
    pad = round(h * 0.06) if pad is None else pad
    th = max(4, round(h * 0.02)) if th is None else th
    e = 1 if closed else 0
    img = img.copy()
    img[h - pad - th:h - pad + e, w - pad - bar_px:w - pad + e] = 0
    return img


def background(img):
    """Mean RGB of the brightest (100 - BG_PCT) % of pixels."""
    lum = img.astype(np.float32).mean(2)
    return img[lum >= np.percentile(lum, BG_PCT)].reshape(-1, 3).mean(0)


def apply_gain(img, gain):
    return np.clip(img.astype(np.float32) * gain, 0, 255).astype(np.uint8)


def default_sections():
    candidates = [ROOT / "brainstem_pS129_sections",
                  ROOT / "data_FigShare" / "brainstem_pS129_sections",
                  ROOT.parent / "data_FigShare" / "brainstem_pS129_sections"]
    if os.environ.get("PKO_TABULAR_DIR"):
        candidates.insert(0, Path(os.environ["PKO_TABULAR_DIR"]).resolve().parent /
                          "brainstem_pS129_sections")
    return next((d for d in candidates if (d / "image_manifest.csv").is_file()), candidates[0])


def main():
    parser = argparse.ArgumentParser(description="Rebuild Figure 1A/B from Figshare section TIFFs.")
    parser.add_argument("sections_dir", nargs="?", type=Path, default=default_sections())
    parser.add_argument("out_dir", nargs="?", type=Path)
    parser.add_argument("--ids", help="Comma-separated snapshot IDs for inspection")
    parser.add_argument("--raw-orientation", action="store_true")
    args = parser.parse_args()
    ids = FIELDS
    if args.ids:
        want = set(map(int, args.ids.split(",")))
        if not want.issubset(FIELDS):
            parser.error(f"Unknown snapshot ID. Choose from {list(FIELDS)}")
        ids = {k: v for k, v in FIELDS.items() if k in want}
    orient = not args.raw_orientation
    sections_dir = args.sections_dir
    # Inspection outputs should never overwrite figure-ready images.
    out_dir = args.out_dir or ROOT / "images" / ("figure_crops" if orient else "raw_orientation")
    if not (sections_dir / "image_manifest.csv").is_file():
        sys.exit(f"Missing {sections_dir / 'image_manifest.csv'}. "
                 "Supply the Figshare section folder or run the R scripts without images.")
    manifest = read_manifest(sections_dir)
    absent = []
    for spec in ids.values():
        key = (spec["mouse"], spec["section_id"])
        row = manifest.get(key)
        if not row:
            absent.append("manifest entry " + "/".join(key))
        elif not (sections_dir / row["image_file"]).is_file():
            absent.append(row["image_file"])
        elif str(spec["plate"]) != row["plate"] or float(row["um_per_px"]) != 0.8:
            sys.exit(f"Unexpected plate or pixel calibration for {key}. Check the image set.")
    if absent:
        sys.exit("Missing section inputs: " + ", ".join(absent) +
                 ". The R analysis can still render a preview without these images.")
    out_dir.mkdir(parents=True, exist_ok=True)

    fields = {}
    for oid, spec in ids.items():
        row = manifest[(spec["mouse"], spec["section_id"])]
        img, umpp, origin, clipped = crop_field(sections_dir, row, spec, orient)
        img = add_scale_bar(img, umpp, BAR_UM)
        tag = f"{spec['mouse']}_{spec['plate']}_{spec['group']}"
        stem = f"rep_{tag}_{int(FIELD_UM[0])}x{int(FIELD_UM[1])}um_bar{int(BAR_UM)}um"
        Image.fromarray(img).save(out_dir / f"{stem}.png")
        fields[oid] = (img, umpp, stem)
        print(f"{oid} {tag:<18} {row['image_file']:<26} field {img.shape[1]}x{img.shape[0]} px "
              f"at ({origin[0]},{origin[1]})  rot/mir {spec['rotation']}/{spec['mirror']}"
              f"{'  CLIPPED: padded with white' if clipped else ''}")

    if not all(k in fields for k in WB_FROM):
        print("white balance skipped: needs all four compared panels", WB_FROM)
        return
    pooled = np.mean([background(fields[k][0]) for k in WB_FROM], axis=0)
    gain = pooled.mean() / pooled
    print(f"pooled background R {pooled[0]:.1f} G {pooled[1]:.1f} B {pooled[2]:.1f}   "
          f"shared gain {gain[0]:.3f} {gain[1]:.3f} {gain[2]:.3f}")
    balanced = {}
    for oid, (img, umpp, stem) in fields.items():
        balanced[oid] = apply_gain(img, gain)
        Image.fromarray(balanced[oid]).save(out_dir / f"{stem}_wb.png")

    if INSET["parent"] in balanced and orient:
        x, y, w, h = INSET["box_px"]
        k, umpp = INSET["upsample"], fields[INSET["parent"]][1]
        crop = Image.fromarray(balanced[INSET["parent"]][y:y + h, x:x + w])
        crop = np.asarray(crop.resize((w * k, h * k), Image.Resampling.LANCZOS))
        crop = add_scale_bar(crop, umpp / k, INSET["bar_um"], pad=25, th=10, closed=False)
        Image.fromarray(crop).save(out_dir / INSET["name"])
        print(f"inset {w}x{h} px at ({x},{y}) of field {INSET['parent']} = "
              f"{w * umpp:.0f} x {h * umpp:.0f} um, written at {k}x")
    print("wrote", out_dir)


if __name__ == "__main__":
    main()
