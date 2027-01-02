#!/usr/bin/env python3
"""Draw docs/assets/og-image.png (1200 x 630) for the social card.

Run with python3 -I tools/make_og_image.py. Needs Pillow and the DejaVu fonts.
"""
from __future__ import annotations

import sys
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

REPO = Path(__file__).resolve().parent.parent
OUT = REPO / "docs" / "assets" / "og-image.png"
FONT_DIR = Path("/usr/share/fonts/truetype/dejavu")

BG = (8, 12, 10)
ACCENT = (126, 231, 135)
INK = (240, 247, 243)
BODY = (200, 214, 206)
MUTED = (127, 144, 135)
LINK = (121, 192, 255)


def font(name: str, size: int) -> ImageFont.FreeTypeFont:
    return ImageFont.truetype(str(FONT_DIR / name), size)


def main() -> int:
    img = Image.new("RGB", (1200, 630), BG)
    draw = ImageDraw.Draw(img)

    draw.rectangle((80, 112, 110, 516), fill=ACCENT)

    draw.text((150, 150), "Open Questions and", font=font("DejaVuSansMono-Bold.ttf", 54), fill=INK)
    draw.text((150, 222), "Conjectures on", font=font("DejaVuSansMono-Bold.ttf", 54), fill=INK)
    draw.text((150, 294), "Derivations", font=font("DejaVuSansMono-Bold.ttf", 54), fill=INK)

    draw.text((150, 384), "a question register on derivations", font=font("DejaVuSansMono.ttf", 26), fill=ACCENT)
    draw.text((150, 424), "Abderrahim Adrabi", font=font("DejaVuSansMono.ttf", 24), fill=BODY)

    draw.text((150, 478),
              "96 questions · 15 settled · 53 partly settled · 12 refuted · 74 references",
              font=font("DejaVuSansMono.ttf", 21), fill=MUTED)
    draw.text((150, 514),
              "abderrahim-lectures.github.io/derivations-open-questions/",
              font=font("DejaVuSansMono.ttf", 22), fill=LINK)

    OUT.parent.mkdir(parents=True, exist_ok=True)
    img.save(OUT, "PNG")
    print(f"make_og_image: wrote {OUT} ({OUT.stat().st_size:,} bytes)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
