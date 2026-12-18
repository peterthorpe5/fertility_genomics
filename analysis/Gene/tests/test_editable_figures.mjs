/** Unit tests for native editability, geometry validation and complete figure coverage. */
import assert from 'node:assert/strict';
import fs from 'node:fs/promises';
import {buildEditableFigures} from '../editable_figures.mjs';

const scenes = JSON.parse(await fs.readFile(new URL('../figures/editable_figure_scenes.json', import.meta.url)));
const slides = [];
const makeSlide = () => {
  const shapes = [];
  return {background: {}, speakerNotes: {}, shapes: {items: shapes, add(config) {
    const shape = {...config, text: {}};
    // The presentation API accepts a text assignment then a text-style setter.
    let value = {};
    Object.defineProperty(shape, 'text', {get() {return value;}, set(text) {value = {value: text};}});
    shapes.push(shape);
    return shape;
  }}};
};
slides.push(makeSlide());
const presentation = {slides: {items: slides, add() {const slide=makeSlide(); slides.push(slide); return slide;}}};
assert.throws(() => buildEditableFigures({presentation, scenes: []}));
const result = buildEditableFigures({presentation, scenes});
assert.equal(result.slides, 11);
assert.equal(slides.length, 11);
for (const slide of slides) {
  assert(slide.shapes.items.length > 10);
  assert(slide.shapes.items.every(shape =>
    ['textbox', 'rect', 'ellipse', 'line', 'custom'].includes(shape.geometry)));
  assert(slide.shapes.items.every(shape => Object.values(shape.position).every(Number.isFinite)));
  assert(slide.speakerNotes.text.includes('PXD037531'));
}
const paths = slides.flatMap(slide => slide.shapes.items).filter(shape => shape.geometry === 'custom');
assert(paths.length > 700);
assert(paths.every(shape => shape.customPaths[0].commands[0].moveTo));
assert(paths.every(shape => shape.customPaths[0].width > 0 && shape.customPaths[0].height > 0));
const invalidScenes = structuredClone(scenes);
const invalidPath = invalidScenes.find(scene => scene.number === 5).elements.find(item => item.kind === 'path');
invalidPath.points[0][0] = NaN;
assert.throws(() => buildEditableFigures({presentation, scenes: invalidScenes}), /Invalid native path/);
console.log('Editable-figure tests passed: eleven slides, native paths and finite coordinates');
