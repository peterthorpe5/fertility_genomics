"""Separate editable versions of the plots combined into main figure panels."""

from copy import deepcopy

from figure_scene import Scene, validate_scene


def standalone_panels(*, scenes: list[Scene]) -> list[Scene]:
    """Extract the three original plots as independent native vector scenes.

    Args:
        scenes: Seven main figures followed by optional gene-detail scenes.

    Returns:
        Standalone CDS, peptide-match and candidate-ranking plots.
    """
    specifications = [
        (
            3,
            "panel_04A_CDS_comparison",
            "Figure 4A. Annotated CDS comparison",
            (45, 200, 725, 880),
        ),
        (
            3,
            "panel_04B_peptide_matches",
            "Figure 4B. Peptide sequence matches",
            (825, 200, 725, 880),
        ),
        (
            4,
            "panel_05A_candidate_ranking",
            "Figure 5A. Candidate ranking",
            (45, 200, 915, 825),
        ),
    ]
    result = []
    for index, key, title, bounds in specifications:
        original = scenes[index]
        scene = Scene(key=key, title=title, notes=original.notes, width=1100)
        scene.text(x=45, y=35, w=1010, h=95, text=title, size=36, bold=True)
        left, top, width, height = bounds
        available_height = 805 if index == 4 else 885
        scale = min(1000 / width, available_height / height)
        origin_x = (scene.width - width * scale) / 2
        for item in original.elements:
            if item["kind"] == "line":
                xs, ys = [item["x"], item["x2"]], [item["y"], item["y2"]]
            else:
                xs = [item["x"], item["x"] + item["w"]]
                ys = [item["y"], item["y"] + item["h"]]
            if (
                min(xs) < left
                or max(xs) > left + width
                or min(ys) < top
                or max(ys) > top + height
            ):
                continue
            element = deepcopy(item)
            element["x"] = origin_x + (element["x"] - left) * scale
            element["y"] = 190 + (element["y"] - top) * scale
            if item["kind"] == "line":
                element["x2"] = origin_x + (element["x2"] - left) * scale
                element["y2"] = 190 + (element["y2"] - top) * scale
            else:
                element["w"] *= scale
                element["h"] *= scale
            for field in ("size", "stroke_width"):
                if field in element:
                    element[field] *= scale
            scene.elements.append(element)
        if index == 4:
            scene.text(
                x=65,
                y=1020,
                w=970,
                h=90,
                size=22,
                text=(
                    "Blue: partial CDS overlap\nGreen: candidate CDS subset ·"
                    " Orange: candidate CDS superset"
                ),
            )
        validate_scene(scene=scene)
        result.append(scene)
    return result
