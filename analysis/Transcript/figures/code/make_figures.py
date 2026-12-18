"""Render all eight manuscript figures, four detail views and an editable PowerPoint."""

import argparse
import json
import logging
from pathlib import Path

from figure_data import load_data
from figure_export import export_editable_pptx, render_scene
from figure_layouts import build_scenes
from figure_panels import standalone_panels
from genome_figure import fit_scene, genome_inputs, genome_scene, write_genome_sources


def make_figures(*, inputs: Path, data_directory: Path, output: Path, dpi: int = 200) -> None:
    """Write vector and raster figures and native PowerPoint shapes from public tables.

    Args:
        inputs: Frozen model geometry, chromosome lengths and an empty PowerPoint theme.
        data_directory: Folder containing the regenerated candidate figure table.
        output: Destination for figures, source data and editable slides.
        dpi: Pixels per inch for raster exports.
    """
    data, models = load_data(directory=data_directory,
                             model_path=inputs /"gene_model_geometry.json")
    scenes = build_scenes(data=data, models=models)
    locations, lengths = genome_inputs(
        data=data, length_path=inputs /"GRCh38_primary_chromosome_lengths.tsv")
    scenes.insert(7, genome_scene(locations=locations, lengths=lengths))
    write_genome_sources(locations=locations, lengths=lengths, output_directory=data_directory)
    deck_scenes = [fit_scene(scene=scene) for scene in scenes]
    panels = standalone_panels(scenes=scenes)
    output.mkdir(parents=True, exist_ok=True)
    for scene in scenes:
        render_scene(scene=scene, output_directory=output /"plots", dpi=dpi)
    for panel in panels:
        render_scene(scene=panel, output_directory=output /"panels", dpi=dpi)
    export_editable_pptx(scenes=deck_scenes, template=inputs /"figure_theme.pptx",
                         output_path=output /"Transcript_Isoforms_Editable_Figures.pptx")
    individual = output / "individual_powerpoints"
    individual.mkdir(parents=True, exist_ok=True)
    for slide in deck_scenes:
        export_editable_pptx(
            scenes=[slide],
            template=inputs / "figure_theme.pptx",
            output_path=individual / f"{slide.key}.pptx",
        )
    export_editable_pptx(scenes=panels, template=inputs /"figure_theme.pptx",
                         output_path=output /"panels" /"Editable_panels.pptx")
    (output /"slide_geometry.json").write_text(json.dumps([s.to_dict() for s in deck_scenes],
                                                         ensure_ascii=False, separators=(",", ":")) +"\n", encoding="utf-8")


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")
    logging.getLogger("fontTools").setLevel(logging.WARNING)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", required=True, type=Path)
    parser.add_argument("--data-directory", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--dpi", default=200, type=int)
    args = parser.parse_args()
    make_figures(inputs=args.inputs, data_directory=args.data_directory,
                 output=args.output, dpi=args.dpi)
