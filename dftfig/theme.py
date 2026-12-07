"""Colour theme and console helpers shared by the whole pipeline."""
from __future__ import annotations

import os

from rich import box
from rich.console import Console
from rich.theme import Theme

#: Low-glare, eye-friendly palettes legible on both dark and light terminals.
#: Override with DFTFIG_THEME=calm|high-contrast|mono.
PALETTES = {
    "calm": {
        "brand":     "bold #5E81AC",   # calm Nordic steel-blue
        "ok":        "bold #3D9970",   # soft sage green
        "warn":      "bold #C88A2E",   # warm ochre (readable on dark & light)
        "bad":       "bold #C95B5B",   # muted coral red
        "info":      "#6E9BC5",        # soft slate-sky
        "muted":     "#7B8894",        # soft cool grey
        "value":     "bold #4A9E9E",   # calm seafoam teal
        "paper":     "bold #9E7BB5",   # soft lavender
        "stage":     "bold #2E8B8B",   # deep teal for stage headings
        "suggested": "bold #3D9970",   # recommended choice
        "cheap":     "bold #C88A2E",   # fast / low-cost choice
        "border":    "#5C6A75",        # subtle panel border
    },
    "high-contrast": {
        "brand":     "bold #7C4DFF",
        "ok":        "bold #00C853",
        "warn":      "bold #FFAB00",
        "bad":       "bold #FF5252",
        "info":      "#4FC3F7",
        "muted":     "#90A4AE",
        "value":     "bold #FFD740",
        "paper":     "bold #FF80AB",
        "stage":     "bold #26C6DA",
        "suggested": "bold #00C853",
        "cheap":     "bold #FFAB00",
        "border":    "#607D8B",
    },
    "mono": {
        "brand":     "bold",
        "ok":        "bold",
        "warn":      "bold",
        "bad":       "bold reverse",
        "info":      "dim",
        "muted":     "dim",
        "value":     "bold",
        "paper":     "dim",
        "stage":     "bold",
        "suggested": "bold",
        "cheap":     "dim",
        "border":    "dim",
    },
}


def load_palette(name: str | None = None) -> dict[str, str]:
    """Return a copy of the named palette (defaults to DFTFIG_THEME or 'calm')."""
    key = (name or os.environ.get("DFTFIG_THEME") or "calm").strip().lower()
    return dict(PALETTES.get(key, PALETTES["calm"]))


#: Palette used for every panel, table and prompt in the wizard.
PALETTE = load_palette()

THEME = Theme(dict(PALETTE))

console = Console(theme=THEME, highlight=False)


def banner(text: str, subtitle: str = "") -> None:
    """Print a stage banner, e.g. at the start of the geometry-optimization stage."""
    from rich.panel import Panel
    body = f"[stage]{text}[/stage]"
    if subtitle:
        body += f"\n[muted]{subtitle}[/muted]"
    console.print(Panel(body, box=box.ROUNDED, border_style=PALETTE["border"], expand=False))


def ok(msg: str) -> None:
    console.print(f"  [ok]OK[/ok]  {msg}")


def warn(msg: str) -> None:
    console.print(f"  [warn]! [/warn]  {msg}")


def bad(msg: str) -> None:
    console.print(f"  [bad]X [/bad]  {msg}")


def step(msg: str) -> None:
    console.print(f"  [info]->[/info]  {msg}")


def note(msg: str) -> None:
    """A value the pipeline supplied for you. Not a problem, but you should know."""
    console.print(f"  [info]i [/info]  {msg}")
