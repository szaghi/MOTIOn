#!/usr/bin/env python3
"""Render a terminal capture (text, ANSI SGR colours optional) as an SVG image of a terminal window.

Usage: ansi2svg.py [--theme light|dark] [--cols N] [--rows N] [--title TEXT] CAPTURE.txt [CAPTURE.txt ...] IMAGE.svg

The captures are shown one after the other in one window, as one terminal session. The window is --cols characters
wide (default: the longest line) and shows at least --rows lines; a line longer than the window wraps, as it does in a
terminal. A line that opens with "$ " is a command: the prompt is drawn in the accent. The SGR sequences (reset, bold,
italics, underline, the 8 colours and their bright variants) are interpreted; any other escape sequence is dropped.
The colours are the documentation's (docs/.vitepress/theme/custom.css, Kujaku): the pale jade paper by day, the deep
teal night by night; the font is the family's code face, IBM Plex Mono.

Used by scripts/gallery.sh: the images are generated, never edited by hand; the same captures give the same bytes.
"""

from __future__ import annotations

import argparse
import re
from html import escape

FONT = 14  # font size (px)
CHAR = 8.4  # width of a character (px): IBM Plex Mono advances 600/1000 em
LINE = 19  # line height (px)
PAD = 18  # padding around the text (px)
BAR = 32  # height of the title bar (px)
FAMILY = "'IBM Plex Mono',ui-monospace,SFMono-Regular,Menlo,Consolas,monospace"
THEMES = {  # custom.css: --vp-c-bg-elv, --vp-c-bg-alt, --vp-c-divider, --vp-c-text-1/2, --vp-c-brand-1, --vp-c-border
    "light": {
        "background": "#f8fcfb",
        "bar": "#e6efec",
        "border": "#d2e3df",
        "ink": "#0c1c1a",
        "dim": "#46605b",
        "accent": "#00796b",
        "dots": "#73908a",
        "sgr": ["#0c1c1a", "#a8322b", "#00796b", "#7a5c00", "#235d9c", "#7b3fd1", "#005f54", "#46605b"],
    },
    "dark": {
        "background": "#0a1d1a",
        "bar": "#020c0b",
        "border": "#163330",
        "ink": "#e3f7f3",
        "dim": "#9cc2bb",
        "accent": "#3ff0d4",
        "dots": "#5f9089",
        "sgr": ["#9cc2bb", "#ff8f87", "#3ff0d4", "#e8c77a", "#8cc8ff", "#b98aff", "#00e0c0", "#e3f7f3"],
    },
}
SGR = re.compile(r"\x1b\[([0-9;]*)m")
OTHER = re.compile(r"\x1b\[[0-9;?]*[A-Za-ln-z]")  # every escape sequence but SGR


def spans(line: str, theme: dict) -> list[tuple[str, dict[str, object]]]:
    """Split a line into (text, style) pieces."""
    style: dict[str, object] = {}
    pieces: list[tuple[str, dict[str, object]]] = []
    pos = 0
    for match in SGR.finditer(line):
        if match.start() > pos:
            pieces.append((line[pos : match.start()], dict(style)))
        for code in [int(c) for c in (match.group(1) or "0").split(";") if c]:
            if code == 0:
                style = {}
            elif code == 1:
                style["bold"] = True
            elif code == 3:
                style["italic"] = True
            elif code == 4:
                style["underline"] = True
            elif 30 <= code <= 37:
                style["fill"] = theme["sgr"][code - 30]
            elif 90 <= code <= 97:
                style["fill"] = theme["sgr"][code - 90]
        pos = match.end()
    if pos < len(line):
        pieces.append((line[pos:], dict(style)))
    return pieces


def wrap(line: str, cols: int) -> list[str]:
    """The rows a line takes in a window of cols characters (the SGR sequences carried over the breaks)."""
    rows, row, width, style = [], "", 0, ""
    for piece in re.split(f"({SGR.pattern})", line):
        if piece is None or piece == "":
            continue
        if SGR.fullmatch(piece):
            row += piece
            style = "" if piece in ("\x1b[m", "\x1b[0m") else style + piece
            continue
        for char in piece:
            if width == cols:
                rows.append(row)
                row, width = style, 0
            row += char
            width += 1
    return rows + [row]


def tspan(text: str, style: dict[str, object]) -> str:
    """One styled piece of text."""
    attributes = ""
    if "fill" in style:
        attributes += f' fill="{style["fill"]}"'
    if style.get("bold"):
        attributes += ' font-weight="600"'
    if style.get("italic"):
        attributes += ' font-style="italic"'
    if style.get("underline"):
        attributes += ' text-decoration="underline"'
    return f"<tspan{attributes}>{escape(text)}</tspan>" if attributes else escape(text)


def body(line: str, command: bool, theme: dict) -> str:
    """The SVG text of one row: a command's prompt in the accent."""
    plain = SGR.sub("", line)
    if command:
        return f'<tspan fill="{theme["accent"]}">$</tspan>{escape(plain[1:])}'
    return "".join(tspan(text, style) for text, style in spans(line, theme))


def render(captures: list[str], theme: dict, cols: int | None, rows: int, title: str) -> str:
    """The SVG of a terminal window showing the captures."""
    lines = [OTHER.sub("", line) for capture in captures for line in capture.rstrip("\n").split("\n")]
    cols = cols or max(len(SGR.sub("", line)) for line in lines)
    screen: list[tuple[str, bool]] = []  # (row, is the first row of a command)
    for line in lines:
        for n, row in enumerate(wrap(line, cols)):
            screen.append((row, n == 0 and line.startswith("$ ")))
    w = round(2 * PAD + cols * CHAR)
    h = round(BAR + 2 * PAD + max(rows, len(screen)) * LINE - (LINE - FONT))
    label = escape(title or SGR.sub("", lines[0]).lstrip("$ "))
    out = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}" role="img" '
        f'aria-label="{label}">',
        f"<title>{label}</title>",
        f'<rect x="0.5" y="0.5" width="{w - 1}" height="{h - 1}" rx="8" fill="{theme["background"]}" '
        f'stroke="{theme["border"]}"/>',
        f'<path d="M0.5 {BAR}V8.5a8 8 0 0 1 8-8h{w - 17}a8 8 0 0 1 8 8V{BAR}z" fill="{theme["bar"]}" '
        f'stroke="{theme["border"]}"/>',
        "".join(f'<circle cx="{x}" cy="16" r="6" fill="{theme["dots"]}"/>' for x in (18, 38, 58)),
    ]
    if title:
        out.append(
            f'<text x="{w / 2:.1f}" y="21" text-anchor="middle" font-family="{FAMILY}" font-size="12" '
            f'fill="{theme["dim"]}">{escape(title)}</text>'
        )
    out.append(f'<text font-family="{FAMILY}" font-size="{FONT}" fill="{theme["ink"]}" xml:space="preserve">')
    for n, (row, command) in enumerate(screen):
        y = BAR + PAD + FONT + n * LINE - (LINE - FONT)
        out.append(f'<tspan x="{PAD}" y="{y}">{body(row, command, theme)}</tspan>')
    out.append("</text></svg>")
    return "\n".join(out) + "\n"


def main() -> None:
    """Convert the captures named on the command line into one image."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--theme", choices=sorted(THEMES), default="light")
    parser.add_argument("--cols", type=int, default=None, help="width of the window, in characters")
    parser.add_argument("--rows", type=int, default=0, help="height of the window, in lines, at least")
    parser.add_argument("--title", default="", help="the title of the window")
    parser.add_argument("files", nargs="+", help="the captures, then the image")
    args = parser.parse_args()
    *captures, image = args.files
    texts = []
    for capture in captures:
        with open(capture, encoding="utf-8") as source:
            texts.append(source.read())
    svg = render(texts, THEMES[args.theme], args.cols, args.rows, args.title)
    with open(image, "w", encoding="utf-8") as target:
        target.write(svg)


if __name__ == "__main__":
    main()
