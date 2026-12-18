"""Small, portable vector scene model shared by all figure exporters."""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Any

from matplotlib import font_manager
from PIL import ImageFont

FONT_FILE = font_manager.findfont(
    prop=font_manager.FontProperties(
        family=["Liberation Sans", "Arial", "DejaVu Sans"]
    )
)


def text_width(*, text: str, size: float) -> float:
    """Measure text width in scene pixels using the installed fallback font.

    Args:
        text: Text to measure.
        size: Positive font size in scene pixels.

    Returns:
        Measured width in pixels.
    """
    if size <= 0 or not math.isfinite(size):
        raise ValueError("Font size must be positive and finite.")
    font = ImageFont.truetype(font=FONT_FILE, size=round(size * 4))
    return float(font.getlength(text=text)) / 4


def wrap_text(*, text: str, width: float, size: float) -> str:
    """Wrap words to a measured width and preserve explicit line breaks.

    Args:
        text: Plain text with optional explicit newlines.
        width: Available width in pixels.
        size: Font size in pixels.

    Returns:
        Text containing explicit line breaks.

    Raises:
        ValueError: If a single word cannot fit.
    """
    if width <= 0:
        raise ValueError("Available text width must be positive.")
    result = []
    for paragraph in text.split("\n"):
        line = ""
        for word in paragraph.split():
            if text_width(text=word, size=size) > width:
                raise ValueError(f"Word does not fit its text box: {word}")
            trial = f"{line} {word}".strip()
            if text_width(text=trial, size=size) > width:
                result.append(line)
                line = word
            else:
                line = trial
        result.append(line)
    return "\n".join(result)


@dataclass
class Scene:
    """Editable shapes in pixel coordinates with an upper-left origin."""

    key: str
    title: str
    notes: str
    width: int = 1600
    height: int = 1120
    elements: list[dict[str, Any]] = field(default_factory=list)

    def add(self, *, kind: str, **properties: Any) -> None:
        """Append a named primitive, rejecting non-finite geometry.

        Args:
            kind: Primitive type.
            **properties: Geometry and styling fields.
        """
        for key in ("x", "y", "w", "h", "x2", "y2", "size", "stroke_width"):
            if key in properties and not math.isfinite(properties[key]):
                raise ValueError(f"Non-finite geometry: {key}")
        self.elements.append({"kind": kind, **properties})

    def text(
        self,
        *,
        x: float,
        y: float,
        w: float,
        h: float,
        text: str,
        size: float = 24,
        colour: str = "#20252C",
        bold: bool = False,
        italic: bool = False,
        align: str = "left",
        wrap: bool = True,
        name: str = "",
    ) -> None:
        """Place explicit wrapped text with sufficient line-height allowance.

        Args:
            x: Left coordinate.
            y: Top coordinate.
            w: Box width.
            h: Box height.
            text: Text content.
            size: Font size in pixels.
            colour: Hex colour.
            bold: Whether to use bold type.
            italic: Whether to use italic type.
            align: Horizontal alignment.
            wrap: Whether to wrap words before export.
            name: Stable descriptive shape name.

        Raises:
            ValueError: If the text exceeds its box.
        """
        content = (
            wrap_text(text=text, width=w - 8, size=size) if wrap else text
        )
        lines = content.split("\n")
        measured = max(text_width(text=line, size=size) for line in lines)
        if measured > w - 4 or len(lines) * size * 1.25 > h:
            raise ValueError(
                f"Text overflow in {self.key}/{name}: {content!r}"
            )
        self.add(
            kind="text",
            x=x,
            y=y,
            w=w,
            h=h,
            text=content,
            size=size,
            colour=colour,
            bold=bold,
            italic=italic,
            align=align,
            name=name,
        )

    def rect(
        self,
        *,
        x: float,
        y: float,
        w: float,
        h: float,
        fill: str = "#FFFFFF",
        stroke: str = "none",
        stroke_width: float = 1.0,
        name: str = "",
    ) -> None:
        """Add an editable rectangle.

        Args:
            x: Left coordinate.
            y: Top coordinate.
            w: Width.
            h: Height.
            fill: Fill colour or none.
            stroke: Border colour or none.
            stroke_width: Border width.
            name: Shape name.
        """
        if w < 0 or h < 0:
            raise ValueError("Rectangle dimensions cannot be negative.")
        self.add(
            kind="rect",
            x=x,
            y=y,
            w=w,
            h=h,
            fill=fill,
            stroke=stroke,
            stroke_width=stroke_width,
            name=name,
        )

    def line(
        self,
        *,
        x: float,
        y: float,
        x2: float,
        y2: float,
        colour: str = "#9CA5B2",
        width: float = 2,
        name: str = "",
    ) -> None:
        """Add a line segment.

        Args:
            x: Start x coordinate.
            y: Start y coordinate.
            x2: End x coordinate.
            y2: End y coordinate.
            colour: Stroke colour.
            width: Stroke width.
            name: Shape name.
        """
        self.add(
            kind="line",
            x=x,
            y=y,
            x2=x2,
            y2=y2,
            stroke=colour,
            stroke_width=width,
            name=name,
        )

    def polygon(
        self,
        *,
        points: list[list[float]],
        fill: str,
        stroke: str = "none",
        stroke_width: float = 0,
        name: str = "",
    ) -> None:
        """Add a closed, editable vector polygon.

        Args:
            points: At least three finite absolute pixel-coordinate pairs.
            fill: Fill colour.
            stroke: Stroke colour or none.
            stroke_width: Stroke width in pixels.
            name: Stable shape name.

        Raises:
            ValueError: If the polygon has invalid or degenerate geometry.
        """
        if len(points) < 3 or any(len(point) != 2 for point in points):
            raise ValueError(
                "A polygon needs at least three coordinate pairs."
            )
        if not all(
            math.isfinite(value) for point in points for value in point
        ):
            raise ValueError("Polygon coordinates must be finite.")
        xs, ys = [point[0] for point in points], [point[1] for point in points]
        if max(xs) == min(xs) or max(ys) == min(ys):
            raise ValueError("Polygon dimensions must be positive.")
        self.add(
            kind="polygon",
            x=min(xs),
            y=min(ys),
            w=max(xs) - min(xs),
            h=max(ys) - min(ys),
            points=points,
            fill=fill,
            stroke=stroke,
            stroke_width=stroke_width,
            name=name,
        )

    def arrow(
        self,
        *,
        x: float,
        y: float,
        x2: float,
        y2: float,
        colour: str = "#8B96A6",
    ) -> None:
        """Add a line arrow using three editable segments.

        Args:
            x: Start x coordinate.
            y: Start y coordinate.
            x2: Arrow tip x coordinate.
            y2: Arrow tip y coordinate.
            colour: Stroke colour.
        """
        self.line(x=x, y=y, x2=x2, y2=y2, colour=colour, width=3)
        angle = math.atan2(y2 - y, x2 - x)
        for turn in (-0.48, 0.48):
            self.line(
                x=x2,
                y=y2,
                x2=x2 - 15 * math.cos(angle + turn),
                y2=y2 - 15 * math.sin(angle + turn),
                colour=colour,
                width=3,
            )

    def to_dict(self) -> dict[str, Any]:
        """Return a JSON-serialisable representation.

        Returns:
            Scene dimensions, provenance, and editable elements.
        """
        return {
            "key": self.key,
            "title": self.title,
            "notes": self.notes,
            "width": self.width,
            "height": self.height,
            "elements": self.elements,
        }


def validate_scene(*, scene: Scene) -> None:
    """Check primitive bounds before any output is written.

    Args:
        scene: Scene to check.

    Raises:
        ValueError: If geometry extends beyond the page.
    """
    for element in scene.elements:
        if element["kind"] == "line":
            xs, ys = [element["x"], element["x2"]], [
                element["y"],
                element["y2"],
            ]
        else:
            xs = [element["x"], element["x"] + element["w"]]
            ys = [element["y"], element["y"] + element["h"]]
        if (
            min(xs) < 0
            or min(ys) < 0
            or max(xs) > scene.width
            or max(ys) > scene.height
        ):
            raise ValueError(
                f"Out-of-page shape in {scene.key}: {element.get('name')}"
            )
