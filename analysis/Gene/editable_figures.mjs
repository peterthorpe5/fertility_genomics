/** Build genuinely editable scientific figure slides from data-driven vector scenes. */

/**
 * Add editable text and native vector shapes to a supplied presentation model.
 * @param {object} options Named presentation model and validated figure scenes.
 * @returns {object} Slide and element counts for independent inspection.
 */
export function buildEditableFigures({presentation, scenes, appendOnly = false}) {
  const canonical = [1, 2, 3, 4, 5, 6, 7];
  const required = appendOnly && Array.isArray(scenes) ? scenes.map(scene => scene.number) : canonical;
  if (!presentation || !Array.isArray(scenes) || scenes.length !== required.length
      || required.length === 0 || new Set(required).size !== required.length
      || required.some(number => !canonical.includes(number))
      || !required.every(number => scenes.some(scene => scene.number === number))) {
    throw new Error('Complete canonical figure scenes and a presentation are required');
  }
  const panels = [];
  for (const scene of [...scenes].sort((a, b) => canonical.indexOf(a.number)-canonical.indexOf(b.number))) {
    if (![2, 5, 6, 7].includes(scene.number)) panels.push({...scene, title: `Figure ${scene.number}`});
    else if ([2, 5, 7].includes(scene.number)) {
      const titles = {2: ['Figure 2a: complete public intersections', 'Figure 2b and 2c: assay and candidate overlaps'],
        5: ['Figure 5a: circular genome view', 'Figure 5b: chromosome locations'],
        7: ['Figure 7a: tissue expression', 'Figure 7b and 7c: protein classes and associations']}[scene.number];
      panels.push({...scene, title: titles[0], height: scene.panel_break,
        elements: scene.elements.filter(item => item.y < scene.panel_break)});
      panels.push({...scene, title: titles[1],
        height: scene.height-scene.panel_b_start,
        elements: scene.elements.filter(item => item.y >= scene.panel_b_start)
          .map(item => ({...item, y: item.y-scene.panel_b_start}))});
    } else {
      panels.push({...scene, title: 'Figure 6a: chromosome representation', height: 430,
        elements: scene.elements.filter(item => item.y < 430)});
      panels.push({...scene, title: 'Figure 6b: nearest-neighbour distance', height: 500,
        elements: scene.elements.filter(item => item.y >= 452).map(item => ({...item, y: item.y-452}))});
    }
  }
  const counts = [];
  for (const [index, scene] of panels.entries()) {
    const slide = index === 0 && !appendOnly ? presentation.slides.items[0] : presentation.slides.add();
    slide.background.fill = '#FFFFFF';
    const scale = Math.min(1160 / scene.width, 610 / scene.height);
    const left = (1280 - scene.width * scale) / 2;
    const top = 70 + (610 - scene.height * scale) / 2;
    const title = slide.shapes.add({geometry: 'textbox', name: `figure_title_${index+1}`,
      position: {left: 35, top: 17, width: 1210, height: 40}, fill: 'none',
      line: {fill: 'none', width: 0}});
    title.text = ["Figure S1. Gene selection", "Figure S2a. Membership of the six gene sets", "Figure S2b and c. Overlap between assays and candidate lists", "Figure 1. Gene Ontology enrichment", "Figure S3. CATSPERZ expression", "Figure 2a. Genomic distribution", "Figure 2b. Chromosome tracks", "Figure S5a. Chromosome representation", "Figure S5b. Nearest-neighbour distances", "Figure S4a. Tissue expression", "Figure S4b and c. Protein classes and associations"][index];
    title.text.style = {typeface: 'DejaVu Sans', fontSize: 22, bold: true, color: '#245886',
      insets: 0, verticalAlignment: 'top', wrap: 'none', autoFit: 'none'};
    for (const [number, item] of scene.elements.entries()) {
      const native = {text: 'textbox', rectangle: 'rect', ellipse: 'ellipse',
        line: 'line', path: 'custom'}[item.kind];
      if (!native) throw new Error('Raster or unsupported scene element rejected');
      if (![item.x, item.y, item.width, item.height].every(Number.isFinite)) {
        throw new Error('Non-finite geometry rejected');
      }
      const config = {geometry: native, name: `fig_${scene.number}_${index+1}_${number+1}_${item.kind}`,
        position: {left: left+item.x*scale, top: top+item.y*scale,
          width: Math.max(0.2, item.width*scale), height: Math.max(0.2, item.height*scale)},
        fill: item.fill,
        line: {style: 'solid', fill: item.stroke, width: (item.stroke_width ?? 1.3)*scale}};
      if (item.kind === 'path') {
        if (!Array.isArray(item.points) || item.points.length < 2
            || item.points.some(point => point.length !== 2 || !point.every(Number.isFinite))) {
          throw new Error('Invalid native path coordinates');
        }
        const commands = item.points.map(([x, y], pointIndex) => ({
          [pointIndex === 0 ? 'moveTo' : 'lineTo']: {x, y}}));
        if (item.closed) commands.push({close: {}});
        config.customPaths = [{width: item.width, height: item.height, commands}];
      }
      const shape = slide.shapes.add(config);
      if (item.kind === 'text') {
        shape.text = item.text.replace(/^([abc])  /, '$1. ').replace(/ {3,}/g, '; ');
        shape.text.style = {typeface: 'DejaVu Sans', fontSize: item.size*scale, bold: item.bold,
          color: item.colour, insets: 0, alignment: item.align === 'centre' ? 'center' : item.align,
          verticalAlignment: 'top', wrap: 'none', autoFit: 'none'};
      }
    }
    slide.speakerNotes.text = 'Public-data analysis version 2.0.0. All text and plot marks are native editable objects. '
      + 'Source data and generation code are supplied in the reproducibility package. '
      + 'Public sources: GTEx v11 https://gtexportal.org/ ; GEO GSE40181, GSM987942 '
      + 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE40181 ; public proteome PXD037531 '
      + 'https://www.ebi.ac.uk/pride/archive/projects/PXD037531 ; GO libraries '
      + 'https://maayanlab.cloud/Enrichr/ ; STRING v12.0 functional associations '
      + 'https://version-12-0.string-db.org/ , https://doi.org/10.1093/nar/gkac1000 . '
      + 'The network is descriptive and does not establish direct binding or fertility function. '
      + 'No private proteomic data are used.';
    counts.push({slide: index+1, title: scene.title, nativeElements: scene.elements.length+1});
  }
  return {slides: counts.length, counts};
}
