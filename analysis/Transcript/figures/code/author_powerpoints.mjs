/** Author native editable figure shapes using the ArtifactTool presentation API.
 *
 * The public Python entry point regenerates equivalent PowerPoint geometry
 * without this optional build-environment dependency. No private services,
 * credentials or network requests are needed by the Python workflow.
 */
import fs from 'node:fs/promises';
import path from 'node:path';
import {createHash} from 'node:crypto';
import {FileBlob, PresentationFile} from '@oai/artifact-tool';

/** Parse named CLI options and reject positional or duplicate arguments. */
export function parseOptions({argv}) {
  const options = {};
  for (let index = 0; index < argv.length; index += 2) {
    const key = argv[index];
    if (!key.startsWith('--') || !argv[index + 1] || options[key] !== undefined) {
      throw new Error(`Use unique named options: ${key}`);
    }
    options[key] = argv[index + 1];
  }
  for (const key of ['--scenes', '--template', '--output-directory']) {
    if (!options[key]) throw new Error(`Missing ${key}`);
  }
  return options;
}

/** Build one native PowerPoint shape from a checked scene primitive. */
export function addPrimitive({slide, item, index}) {
  const name = item.name || `${item.kind}_${index + 1}`;
  let position = {left: item.x, top: item.y, width: item.w, height: item.h};
  if (item.kind === 'polygon') {
    const commands = item.points.map((point, pointIndex) => ({
      [pointIndex === 0 ? 'moveTo' : 'lineTo']:
        {x: point[0] - item.x, y: point[1] - item.y},
    }));
    commands.push({close: {}});
    return slide.shapes.add({
      name, geometry: 'custom', position, fill: item.fill,
      line: {style: 'solid', fill: item.stroke, width: item.stroke_width},
      customPaths: [{width: item.w, height: item.h, commands}],
    });
  }
  if (item.kind === 'line') {
    const left = Math.min(item.x, item.x2);
    const top = Math.min(item.y, item.y2);
    const width = Math.max(Math.abs(item.x2 - item.x), 0.01);
    const height = Math.max(Math.abs(item.y2 - item.y), 0.01);
    const sx = item.x - left, sy = item.y - top;
    const ex = item.x2 - left, ey = item.y2 - top;
    return slide.shapes.add({
      name, geometry: 'custom', position: {left, top, width, height}, fill: 'none',
      line: {style: 'solid', fill: item.stroke, width: item.stroke_width},
      customPaths: [{width, height, commands: [
        {moveTo: {x: sx, y: sy}}, {lineTo: {x: ex, y: ey}},
      ]}],
    });
  }
  const shape = slide.shapes.add({
    name, geometry: item.kind === 'text' ? 'textbox' : item.kind,
    position, fill: item.fill || 'none',
    line: {style: 'solid', fill: item.stroke || 'none', width: item.stroke_width || 0},
  });
  if (item.kind === 'text') {
    shape.text = item.text;
    shape.text.style = {
      typeface: 'Arial', fontSize: item.size, color: item.colour,
      bold: item.bold, italic: item.italic, alignment: item.align,
      verticalAlignment: 'top', autoFit: 'none', wrap: 'none',
      insets: 0, lineSpacing: 1.25,
    };
  }
  return shape;
}

/** Build all figure slides while preserving the supplied presentation theme. */
export async function authorDeck({scenes, templatePath, outputPath}) {
  const presentation = await PresentationFile.importPptx(await FileBlob.load(templatePath));
  presentation.slides.keep([]);
  for (const scene of scenes) {
    const slide = presentation.slides.add();
    slide.background.fill = '#FFFFFF';
    scene.elements.forEach((item, index) => addPrimitive({slide, item, index}));
    slide.speakerNotes.text = scene.notes;
  }
  await (await PresentationFile.exportPptx(presentation)).save(outputPath);
  return presentation;
}

/** Export a deck and apply the supplied build-environment integrity checks. */
export async function authorAndCheck({scenes, templatePath, sourceReference,
                                      outputDirectory, finalizerModule, pythonPath}) {
  await fs.mkdir(outputDirectory, {recursive: true});
  await fs.mkdir(path.join(outputDirectory, 'individual_powerpoints'), {recursive: true});
  const workspaceDirectory = path.dirname(outputDirectory);
  const receiptDirectory = path.join(workspaceDirectory, '.figure_validation');
  await fs.mkdir(receiptDirectory, {recursive: true});
  const combined = path.join(outputDirectory, 'transcript_isoform_figures_editable.pptx');
  const selections = [{scenes, destination: combined}];
  for (const scene of scenes) selections.push({scenes: [scene], destination:
    path.join(outputDirectory, 'individual_powerpoints', `${scene.key}.pptx`)});
  let finalizer;
  if (finalizerModule) finalizer = await import(finalizerModule);
  for (const selection of selections) {
    const candidate = `${selection.destination}.candidate.pptx`;
    await authorDeck({scenes: selection.scenes, templatePath, outputPath: candidate});
    if (finalizer) {
      const root = path.dirname(finalizerModule);
      await finalizer.finalizePresentation({
        workspaceDir: workspaceDirectory,
        candidatePath: candidate, finalPath: selection.destination,
        pythonExecutable: pythonPath,
        integrityValidatorPath: path.join(root, 'inspect_presentation_package_integrity.py'),
        layoutValidatorPath: path.join(root, 'inspect_presentation_layout_geometry.py'),
        layoutArgs: ['--expected-slide-size-emu', `${selection.scenes[0].width * 9525},${selection.scenes[0].height * 9525}`,
                     '--expected-slide-count', String(selection.scenes.length),
                     '--validate-bullet-geometry', '--validate-heading-fit'],
        requiredNativeTableOwnerSlides: [], requiredNativeChartOwnerSlides: [],
        fontPolicy: {basis: 'reference', families: ['Arial'], referencePath: sourceReference,
          referenceSha256: createHash('sha256').update(await fs.readFile(sourceReference)).digest('hex')},
        verifyArtifactToolImport: true,
        receiptPath: path.join(receiptDirectory, `${path.basename(outputDirectory)}_${path.basename(selection.destination)}.receipt.json`),
      });
    } else {
      await fs.rename(candidate, selection.destination);
    }
    console.info(`Checked ${selection.destination}`);
  }
  return combined;
}

if (process.argv[1] && path.resolve(process.argv[1]) === path.resolve(new URL(import.meta.url).pathname)) {
  const options = parseOptions({argv: process.argv.slice(2)});
  const scenes = JSON.parse(await fs.readFile(options['--scenes'], 'utf8'));
  await authorAndCheck({scenes, templatePath: path.resolve(options['--template']),
    sourceReference: path.resolve(options['--source-reference'] || options['--template']),
    outputDirectory: path.resolve(options['--output-directory']),
    finalizerModule: options['--finalizer-module'], pythonPath: options['--python']});
}
