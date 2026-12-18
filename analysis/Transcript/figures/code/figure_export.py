"""Render vector scenes and export editable DrawingML slides."""

from __future__ import annotations

import logging
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

import matplotlib
from lxml import etree
from matplotlib import font_manager, patches

from figure_scene import FONT_FILE, Scene

matplotlib.use(backend="Agg")
import matplotlib.pyplot as plt  # noqa: E402

LOGGER = logging.getLogger(__name__)
NS = {
    "a": "http://schemas.openxmlformats.org/drawingml/2006/main",
    "p": "http://schemas.openxmlformats.org/presentationml/2006/main",
    "r": "http://schemas.openxmlformats.org/officeDocument/2006/relationships",
}
REL = "http://schemas.openxmlformats.org/package/2006/relationships"
CT = "http://schemas.openxmlformats.org/package/2006/content-types"
EMU = 9525


def render_scene(
    *, scene: Scene, output_directory: Path, dpi: int = 200
) -> None:
    """Render a vector scene to publication-sized PNG, SVG and PDF files.

    Args:
        scene: Canonical scene to render.
        output_directory: Destination directory.
        dpi: PNG raster resolution; page geometry uses 96 pixels per inch.
    """
    if dpi < 72:
        raise ValueError("Raster output must be at least 72 dpi.")
    output_directory.mkdir(parents=True, exist_ok=True)
    resolved_family = font_manager.FontProperties(fname=FONT_FILE).get_name()
    plt.rcParams.update(
        {
            "font.family": resolved_family,
            "svg.fonttype": "none",
            "pdf.fonttype": 42,
        }
    )
    figure = plt.figure(
        figsize=(scene.width / 96, scene.height / 96), facecolor="white"
    )
    axes = figure.add_axes(
        rect=(0, 0, 1, 1), xlim=(0, scene.width), ylim=(scene.height, 0)
    )
    axes.set_axis_off()
    for index, item in enumerate(scene.elements):
        kind = item["kind"]
        if kind == "text":
            offset = {"left": 0, "center": item["w"] / 2, "right": item["w"]}[
                item["align"]
            ]
            axes.text(
                x=item["x"] + offset,
                y=item["y"] + item["size"] * 0.06,
                s=item["text"],
                fontsize=item["size"] * 0.75,
                color=item["colour"],
                weight="bold" if item["bold"] else "normal",
                style="italic" if item["italic"] else "normal",
                ha=item["align"],
                va="top",
                linespacing=1.25,
                zorder=index + 1,
            )
        elif kind == "line":
            axes.plot(
                [item["x"], item["x2"]],
                [item["y"], item["y2"]],
                color=item["stroke"],
                linewidth=item["stroke_width"] * 0.75,
                solid_capstyle="butt",
                zorder=index + 1,
            )
        else:
            shared = {
                "facecolor": item["fill"],
                "edgecolor": item["stroke"],
                "linewidth": item["stroke_width"] * 0.75,
                "zorder": index + 1,
            }
            if kind == "rect":
                shape = patches.Rectangle(
                    xy=(item["x"], item["y"]),
                    width=item["w"],
                    height=item["h"],
                    **shared,
                )
            elif kind == "ellipse":
                shape = patches.Ellipse(
                    xy=(item["x"] + item["w"] / 2, item["y"] + item["h"] / 2),
                    width=item["w"],
                    height=item["h"],
                    **shared,
                )
            elif kind == "polygon":
                shape = patches.Polygon(
                    xy=item["points"], closed=True, **shared
                )
            else:
                raise ValueError(f"Unsupported scene primitive: {kind}")
            axes.add_patch(p=shape)
    for suffix in ("png", "svg", "pdf"):
        figure.savefig(
            fname=output_directory / f"{scene.key}.{suffix}",
            dpi=dpi,
            facecolor="white",
            transparent=False,
        )
    plt.close(fig=figure)
    LOGGER.info("Rendered %s at %s dpi", scene.key, dpi)


def subelement(
    *, parent: etree._Element, tag: str, **attributes: str
) -> etree._Element:
    """Add a namespace-qualified XML element.

    Args:
        parent: Parent node.
        tag: Namespace-prefixed tag.
        **attributes: XML attributes.

    Returns:
        Newly added element.
    """
    prefix, local = tag.split(":", maxsplit=1)
    return etree.SubElement(parent, f"{{{NS[prefix]}}}{local}", attributes)


def colour_fill(*, parent: etree._Element, colour: str) -> None:
    """Write an opaque RGB fill or an explicit no-fill node.

    Args:
        parent: DrawingML parent.
        colour: Hex colour or none.
    """
    if colour == "none":
        subelement(parent=parent, tag="a:noFill")
    else:
        node = subelement(parent=parent, tag="a:solidFill")
        subelement(parent=node, tag="a:srgbClr", val=colour.lstrip("#"))


def scene_slide_xml(*, scene: Scene) -> bytes:
    """Encode primitives as individually editable PowerPoint shapes.

    Args:
        scene: Canonical scene.

    Returns:
        PowerPoint slide XML, with no raster pictures.
    """
    root = etree.Element(f"{{{NS['p']}}}sld", nsmap=NS)
    common = subelement(parent=root, tag="p:cSld", name=scene.title)
    background = subelement(parent=common, tag="p:bg")
    properties = subelement(parent=background, tag="p:bgPr")
    colour_fill(parent=properties, colour="#FFFFFF")
    tree = subelement(parent=common, tag="p:spTree")
    group = subelement(parent=tree, tag="p:nvGrpSpPr")
    subelement(parent=group, tag="p:cNvPr", id="1", name="")
    subelement(parent=group, tag="p:cNvGrpSpPr")
    subelement(parent=group, tag="p:nvPr")
    transform = subelement(
        parent=subelement(parent=tree, tag="p:grpSpPr"), tag="a:xfrm"
    )
    for tag, attrs in (
        ("a:off", {"x": "0", "y": "0"}),
        ("a:ext", {"cx": "0", "cy": "0"}),
        ("a:chOff", {"x": "0", "y": "0"}),
        ("a:chExt", {"cx": "0", "cy": "0"}),
    ):
        subelement(parent=transform, tag=tag, **attrs)
    for index, item in enumerate(scene.elements, start=2):
        shape = subelement(parent=tree, tag="p:sp")
        nonvisual = subelement(parent=shape, tag="p:nvSpPr")
        subelement(
            parent=nonvisual,
            tag="p:cNvPr",
            id=str(index),
            name=item.get("name") or f"{item['kind']}_{index}",
        )
        attrs = {"txBox": "1"} if item["kind"] == "text" else {}
        subelement(parent=nonvisual, tag="p:cNvSpPr", **attrs)
        subelement(parent=nonvisual, tag="p:nvPr")
        prop = subelement(parent=shape, tag="p:spPr")
        x, y = item["x"], item["y"]
        w, h = item.get("w", 0), item.get("h", 0)
        transform_attrs = {}
        if item["kind"] == "line":
            x, y = min(x, item["x2"]), min(y, item["y2"])
            w, h = abs(item["x2"] - item["x"]), abs(item["y2"] - item["y"])
            if item["x2"] < item["x"]:
                transform_attrs["flipH"] = "1"
            if item["y2"] < item["y"]:
                transform_attrs["flipV"] = "1"
        xf = subelement(parent=prop, tag="a:xfrm", **transform_attrs)
        subelement(
            parent=xf,
            tag="a:off",
            x=str(round(x * EMU)),
            y=str(round(y * EMU)),
        )
        subelement(
            parent=xf,
            tag="a:ext",
            cx=str(round(w * EMU)),
            cy=str(round(h * EMU)),
        )
        if item["kind"] == "polygon":
            custom = subelement(parent=prop, tag="a:custGeom")
            for tag in ("a:avLst", "a:gdLst", "a:ahLst", "a:cxnLst"):
                subelement(parent=custom, tag=tag)
            subelement(parent=custom, tag="a:rect", l="0", t="0", r="r", b="b")
            paths = subelement(parent=custom, tag="a:pathLst")
            drawing = subelement(
                parent=paths,
                tag="a:path",
                w=str(round(w * EMU)),
                h=str(round(h * EMU)),
            )
            for point_index, point in enumerate(item["points"]):
                command = subelement(
                    parent=drawing,
                    tag="a:moveTo" if point_index == 0 else "a:lnTo",
                )
                subelement(
                    parent=command,
                    tag="a:pt",
                    x=str(round((point[0] - x) * EMU)),
                    y=str(round((point[1] - y) * EMU)),
                )
            subelement(parent=drawing, tag="a:close")
        else:
            geometry = {
                "text": "rect",
                "rect": "rect",
                "ellipse": "ellipse",
                "line": "line",
            }[item["kind"]]
            preset = subelement(parent=prop, tag="a:prstGeom", prst=geometry)
            subelement(parent=preset, tag="a:avLst")
        colour_fill(parent=prop, colour=item.get("fill", "none"))
        line = subelement(
            parent=prop,
            tag="a:ln",
            w=str(round(item.get("stroke_width", 0) * EMU)),
        )
        colour_fill(parent=line, colour=item.get("stroke", "none"))
        if item["kind"] == "text":
            body = subelement(parent=shape, tag="p:txBody")
            body_prop = subelement(
                parent=body,
                tag="a:bodyPr",
                wrap="none",
                lIns="0",
                rIns="0",
                tIns="0",
                bIns="0",
                anchor="t",
            )
            subelement(parent=body_prop, tag="a:noAutofit")
            subelement(parent=body, tag="a:lstStyle")
            for content in item["text"].split("\n"):
                paragraph = subelement(parent=body, tag="a:p")
                ppr = subelement(
                    parent=paragraph,
                    tag="a:pPr",
                    algn={"left": "l", "center": "ctr", "right": "r"}[
                        item["align"]
                    ],
                )
                spacing = subelement(parent=ppr, tag="a:lnSpc")
                subelement(
                    parent=spacing,
                    tag="a:spcPts",
                    val=str(round(item["size"] * 0.75 * 1.25 * 100)),
                )
                run = subelement(parent=paragraph, tag="a:r")
                rpr = subelement(
                    parent=run,
                    tag="a:rPr",
                    lang="en-GB",
                    sz=str(round(item["size"] * 75)),
                    b="1" if item["bold"] else "0",
                    i="1" if item["italic"] else "0",
                )
                colour_fill(parent=rpr, colour=item["colour"])
                subelement(parent=rpr, tag="a:latin", typeface="Arial")
                subelement(parent=rpr, tag="a:ea", typeface="Arial")
                subelement(parent=rpr, tag="a:cs", typeface="Arial")
                text = subelement(parent=run, tag="a:t")
                text.text = content
    mapping = subelement(parent=root, tag="p:clrMapOvr")
    subelement(parent=mapping, tag="a:masterClrMapping")
    return etree.tostring(
        root, xml_declaration=True, encoding="UTF-8", standalone=True
    )


def relationship_xml(*, relationships: list[dict[str, str]]) -> bytes:
    """Serialise an OpenXML relationship list.

    Args:
        relationships: Relationship attribute dictionaries.

    Returns:
        XML relationship document.
    """
    root = etree.Element(f"{{{REL}}}Relationships", nsmap={None: REL})
    for attrs in relationships:
        etree.SubElement(root, f"{{{REL}}}Relationship", attrs)
    return etree.tostring(
        root, xml_declaration=True, encoding="UTF-8", standalone=True
    )


def notes_xml(*, scene: Scene) -> bytes:
    """Create an editable speaker-notes part containing provenance and caveats.

    Args:
        scene: Source scene.

    Returns:
        Notes XML.
    """
    root = etree.Element(f"{{{NS['p']}}}notes", nsmap=NS)
    tree = subelement(
        parent=subelement(parent=root, tag="p:cSld"), tag="p:spTree"
    )
    group = subelement(parent=tree, tag="p:nvGrpSpPr")
    subelement(parent=group, tag="p:cNvPr", id="1", name="")
    subelement(parent=group, tag="p:cNvGrpSpPr")
    subelement(parent=group, tag="p:nvPr")
    subelement(parent=tree, tag="p:grpSpPr")
    shape = subelement(parent=tree, tag="p:sp")
    nv = subelement(parent=shape, tag="p:nvSpPr")
    subelement(parent=nv, tag="p:cNvPr", id="2", name="Figure provenance")
    subelement(parent=nv, tag="p:cNvSpPr", txBox="1")
    nvpr = subelement(parent=nv, tag="p:nvPr")
    subelement(parent=nvpr, tag="p:ph", type="body", idx="1")
    subelement(parent=shape, tag="p:spPr")
    body = subelement(parent=shape, tag="p:txBody")
    subelement(parent=body, tag="a:bodyPr")
    subelement(parent=body, tag="a:lstStyle")
    run = subelement(parent=subelement(parent=body, tag="a:p"), tag="a:r")
    subelement(parent=run, tag="a:t").text = scene.notes
    return etree.tostring(
        root, xml_declaration=True, encoding="UTF-8", standalone=True
    )


def export_editable_pptx(
    *, scenes: list[Scene], template: Path, output_path: Path
) -> None:
    """Create a portable native-shape deck using the original theme.

    Args:
        scenes: Ordered figure scenes.
        template: Data-free PowerPoint style template.
        output_path: Destination PowerPoint file.

    Raises:
        ValueError: If scenes are empty or use inconsistent page dimensions.
    """
    if not scenes or len({(item.width, item.height) for item in scenes}) != 1:
        raise ValueError(
            "Use at least one scene, all with the same dimensions."
        )
    if output_path.resolve() == template.resolve():
        raise ValueError("The source template must be preserved.")
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with ZipFile(template) as source:
        parts = {
            name: source.read(name)
            for name in source.namelist()
            if not name.startswith(
                ("ppt/slides/", "ppt/notesSlides/", "ppt/media/")
            )
        }
    presentation = etree.fromstring(parts["ppt/presentation.xml"])
    slide_ids = presentation.find("p:sldIdLst", namespaces=NS)
    if slide_ids is None:
        slide_ids = subelement(parent=presentation, tag="p:sldIdLst")
    for child in list(slide_ids):
        slide_ids.remove(child)
    size = presentation.find("p:sldSz", namespaces=NS)
    size.attrib.update(
        {"cx": str(scenes[0].width * EMU), "cy": str(scenes[0].height * EMU)}
    )
    size.attrib.pop("type", None)
    rel_root = etree.fromstring(parts["ppt/_rels/presentation.xml.rels"])
    relationships = [
        dict(item.attrib)
        for item in rel_root
        if not item.get("Type", "").endswith("/slide")
    ]
    content_types = etree.fromstring(parts["[Content_Types].xml"])
    for item in list(content_types):
        if item.get("PartName", "").startswith(
            ("/ppt/slides/", "/ppt/notesSlides/", "/ppt/media/")
        ):
            content_types.remove(item)
    relation_prefix = NS["r"] + "/"
    for index, scene in enumerate(scenes, start=1):
        rid = f"figureSlide{index}"
        child = subelement(
            parent=slide_ids, tag="p:sldId", id=str(255 + index)
        )
        child.set(f"{{{NS['r']}}}id", rid)
        relationships.append(
            {
                "Id": rid,
                "Type": relation_prefix + "slide",
                "Target": f"slides/slide{index}.xml",
            }
        )
        parts[f"ppt/slides/slide{index}.xml"] = scene_slide_xml(scene=scene)
        parts[f"ppt/slides/_rels/slide{index}.xml.rels"] = relationship_xml(
            relationships=[
                {
                    "Id": "rId1",
                    "Type": relation_prefix + "slideLayout",
                    "Target": "../slideLayouts/slideLayout1.xml",
                },
                {
                    "Id": "rId2",
                    "Type": relation_prefix + "notesSlide",
                    "Target": f"../notesSlides/notesSlide{index}.xml",
                },
            ]
        )
        parts[f"ppt/notesSlides/notesSlide{index}.xml"] = notes_xml(
            scene=scene
        )
        parts[f"ppt/notesSlides/_rels/notesSlide{index}.xml.rels"] = (
            relationship_xml(
                relationships=[
                    {
                        "Id": "rId1",
                        "Type": relation_prefix + "notesMaster",
                        "Target": "../notesMasters/notesMaster1.xml",
                    },
                    {
                        "Id": "rId2",
                        "Type": relation_prefix + "slide",
                        "Target": f"../slides/slide{index}.xml",
                    },
                ]
            )
        )
        for part, kind in (
            (f"/ppt/slides/slide{index}.xml", "slide"),
            (f"/ppt/notesSlides/notesSlide{index}.xml", "notesSlide"),
        ):
            etree.SubElement(
                content_types,
                f"{{{CT}}}Override",
                PartName=part,
                ContentType=f"application/vnd.openxmlformats-officedocument.presentationml.{kind}+xml",
            )
    parts["ppt/presentation.xml"] = etree.tostring(
        presentation, xml_declaration=True, encoding="UTF-8", standalone=True
    )
    parts["ppt/_rels/presentation.xml.rels"] = relationship_xml(
        relationships=relationships
    )
    parts["[Content_Types].xml"] = etree.tostring(
        content_types, xml_declaration=True, encoding="UTF-8", standalone=True
    )
    with ZipFile(
        output_path, mode="w", compression=ZIP_DEFLATED
    ) as destination:
        for name, content in parts.items():
            destination.writestr(zinfo_or_arcname=name, data=content)
    LOGGER.info(
        "Exported %s native-shape slides: %s", len(scenes), output_path
    )
