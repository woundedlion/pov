import { test } from 'node:test';
import assert from 'node:assert/strict';
import { copyFile, mkdir, mkdtemp, readFile, readdir, rm, writeFile } from 'node:fs/promises';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import { pathToFileURL } from 'node:url';
import { SHADER_DOCUMENT_EFFECTS, SHADER_DOCUMENT_PROMOTION_OPTIONS } from './composed_effect_roster.mjs';
import { departureLiteral, floatLiteral, generate, generatedSections, presetAssignments, topologySelections, updateHeader } from './generate_composed_presets.mjs';
import { PLANAR_SOURCE_OPERATOR, compileShaderDocument, declarationFromCatalogField } from './shader_workbench.mjs';
import { loadOperatorCatalog } from './pattern_documents.mjs';
import { loadEffectIdentities } from './effect_roster.mjs';

const catalog = await loadOperatorCatalog();
const identities = await loadEffectIdentities();
const document = JSON.parse(await readFile(new URL('../patterns/kaleidoscope_smooth.shader.json', import.meta.url), 'utf8'));
const selector = (operatorId, fieldId, choice) => {
  const field = catalog.operators.find(operator => operator.id === operatorId)
    .params.find(param => param.id === fieldId);
  assert.ok(field.values.includes(choice));
  return String(field.values.indexOf(choice));
};

test('authored spherical source selectors remain live in generated presets', () => {
  for (const id of ['sample.spherical-noise.v1', 'sample.spherical-cells.v1', 'sample.spherical-truchet.v1',
    'sample.spherical-knotwork.v1', 'sample.spherical-tiling.v1']) {
    const source = { descriptor: { chain: [{ label: 'sample', operator: id }] } };
    const operator = catalog.operators.find((entry) => entry.id === id);
    assert.ok(operator);
    for (const field of operator.params.filter((field) => field.topology)) {
      for (const [index, value] of field.values.entries()) {
        const assignments = presetAssignments(source, { [`sample.${field.id}`]: value }, { authoredTopology: true });
        assert.equal(assignments.get(`source.${field.id.replaceAll('-', '_')}`), String(index));
      }
    }
  }
});

test('Knotwork face overrides inherit or select every base style regardless of port count', () => {
  const knotwork = catalog.operators.find(entry => entry.id === 'sample.spherical-knotwork.v1');
  const field = id => knotwork.params.find(param => param.id === id);
  for (const style of ['motif', 'curve']) {
    assert.equal(field(style).gated_by, undefined);
    for (const size of ['small', 'middle']) {
      const override = field(`${size}-${style}`);
      assert.equal(override.default, 'inherit');
      assert.deepEqual(override.values, ['inherit', ...field(style).values]);
    }
  }
});

test('composed preset headers reproduce their document values and digests', async () => {
  const effects = new URL('../effects/', import.meta.url);
  const headers = (await readdir(effects)).filter(name => name.endsWith('.h'));
  const sources = await Promise.all(headers.map(name => readFile(new URL(name, effects), 'utf8')));
  const count = sources.filter(source => source.includes('DESCRIPTOR_DIGEST')).length;
  assert.equal(await generate({ check: true }), count);
  const ids = sources.filter(source => source.includes('DESCRIPTOR_DIGEST'))
    .map(source => identities.find(row => row.name ===
      /EFFECT_IDENTITY\s*=\s*hs::effect_identities::(\w+)/u.exec(source)[1]).id).sort();
  assert.deepEqual(SHADER_DOCUMENT_EFFECTS, ids);
  assert.ok(Object.isFrozen(SHADER_DOCUMENT_EFFECTS));
});

test('the composed roster publishes promotion options for authored policies', () => {
  assert.deepEqual(SHADER_DOCUMENT_PROMOTION_OPTIONS['involution'],
    { authoredTopology: true, authoredPalette: true });
  assert.deepEqual(SHADER_DOCUMENT_PROMOTION_OPTIONS['river-stones'], { authoredPalette: true });
  assert.equal(SHADER_DOCUMENT_PROMOTION_OPTIONS['grid-warp'], undefined);
});

async function fixture(t) {
  const root = await mkdtemp(join(tmpdir(), 'holosphere-composed-'));
  t.after(() => rm(root, { recursive: true, force: true }));
  for (const directory of ['effects', 'patterns', 'scripts', 'targets'])
    await mkdir(join(root, directory));
  await mkdir(join(root, 'core/platform'), { recursive: true });
  await copyFile(new URL('../core/platform/effect_identity.h', import.meta.url),
    join(root, 'core/platform/effect_identity.h'));
  for (const [name, file, id] of [
    ['Zulu.h', 'KaleidoscopeSmooth.h', 'kaleidoscope_smooth'],
    ['Alpha.h', 'AlienBrain.h', 'alien_brain'],
  ]) {
    await copyFile(new URL(`../effects/${file}`, import.meta.url), join(root, 'effects', name));
    await copyFile(new URL(`../patterns/${id}.shader.json`, import.meta.url), join(root, 'patterns', `${id}.shader.json`));
  }
  await writeFile(join(root, 'effects/Handwritten.h'), 'static constexpr std::string_view EFFECT_ID = "handwritten";\n');
  await writeFile(join(root, 'effects/ignored.txt'), 'DESCRIPTOR_DIGEST\n');
  return root;
}

test('discovered composed headers generate includes and stable document IDs', async (t) => {
  const root = await fixture(t);
  assert.equal(await generate({ root }), 2);
  const includes = await readFile(join(root, 'targets/composed_effect_includes.h'), 'utf8');
  assert.deepEqual([...includes.matchAll(/#include "([^"]+)"/g)].map(match => match[1]),
    ['effects/Alpha.h', 'effects/Zulu.h']);
  const roster = await import(pathToFileURL(join(root, 'scripts/composed_effect_roster.mjs')));
  assert.deepEqual(roster.SHADER_DOCUMENT_EFFECTS, ['alien-brain', 'kaleidoscope-smooth']);
  assert.ok(Object.isFrozen(roster.SHADER_DOCUMENT_EFFECTS));
  assert.equal(await generate({ root, check: true }), 2);
});

test('check reports stale and missing generated artifacts without writing them', async (t) => {
  const root = await fixture(t);
  await generate({ root });
  for (const file of ['effects/Alpha.h', 'targets/composed_effect_includes.h', 'scripts/composed_effect_roster.mjs']) {
    const path = join(root, file);
    const original = await readFile(path, 'utf8');
    const stale = file.startsWith('effects/') ? original.replace(/DESCRIPTOR_DIGEST = "[^"]+"/, 'DESCRIPTOR_DIGEST = "stale"') : 'stale\n';
    await writeFile(path, stale);
    await assert.rejects(generate({ root, check: true }), error => error.message.includes(file));
    assert.equal(await readFile(path, 'utf8'), stale);
    await writeFile(path, original);
    if (file.startsWith('effects/')) continue;
    await rm(path);
    await assert.rejects(generate({ root, check: true }), error => error.message.includes(file));
    await assert.rejects(readFile(path), { code: 'ENOENT' });
    await generate({ root });
    assert.equal(await readFile(path, 'utf8'), original);
  }
});

test('removing a composed header makes both rosters stale and regeneration removes it', async (t) => {
  const root = await fixture(t);
  await generate({ root });
  await rm(join(root, 'effects/Alpha.h'));
  await assert.rejects(generate({ root, check: true }), error =>
    error.message.includes('targets/composed_effect_includes.h') &&
    error.message.includes('scripts/composed_effect_roster.mjs'));
  assert.equal(await generate({ root }), 1);
  assert.doesNotMatch(await readFile(join(root, 'targets/composed_effect_includes.h'), 'utf8'), /Alpha/);
  assert.doesNotMatch(await readFile(join(root, 'scripts/composed_effect_roster.mjs'), 'utf8'), /alien-brain/);
  assert.equal(await generate({ root, check: true }), 1);
});

test('duplicate IDs and empty composed discovery fail generation', async (t) => {
  const root = await fixture(t);
  await copyFile(join(root, 'effects/Alpha.h'), join(root, 'effects/Duplicate.h'));
  await assert.rejects(generate({ root }), /Duplicate composed effect ID: alien-brain/);
  for (const file of ['Alpha.h', 'Duplicate.h', 'Zulu.h']) await rm(join(root, 'effects', file));
  await assert.rejects(generate({ root }), /No composed presets found/);
});

test('float literals round-trip the exact stored float without decimal noise', () => {
  for (const value of [0, -0, 0.366, 0.0269999988, 1e-40, -0.00021158854, 3.402823466e38]) {
    const literal = floatLiteral(value);
    assert.ok(Object.is(Math.fround(Number(literal.slice(0, -1))), Math.fround(value)));
  }
  assert.equal(floatLiteral(Math.fround(0.366)), '0.366f');
  assert.throws(() => floatLiteral(Infinity), /Nonfinite/);
});

test('an authored value changes the generated assignment and bank identity', () => {
  const original = generatedSections(compileShaderDocument(document, { catalog }));
  const edited = structuredClone(document);
  edited.preset_bank.presets[0].values['sample.pattern-freq'] = 3;
  const next = generatedSections(compileShaderDocument(edited, { catalog }));
  assert.notEqual(next.identity, original.identity);
  assert.match(next.params, /value\.template get<"source">\(\)\.pattern_freq = 3\.0f;/);
  assert.throws(() => updateHeader('', compileShaderDocument(document, { catalog })), /markers/);
});

test('derived and unmapped values cannot silently enter composed presets', () => {
  assert.throws(() => presetAssignments(document, { 'unknown.value': 1 }), /Unmapped/);
  assert.throws(() => presetAssignments(document, { 'warp1.lattice-period': 1 }), /Unmapped/);
  assert.throws(() => presetAssignments(document, { 'colorize.palette-mapping': 'unknown' }), /Invalid mapping/);
});

test('departure edges must target the generated successor', () => {
  const bank = structuredClone(document.preset_bank);
  bank.edges[0].to = bank.edges[0].from;
  assert.throws(() => departureLiteral(bank, bank.edges[0].from, document.descriptor), /successor/);
});

test('departure policy kinds must be parallel', () => {
  const bank = structuredClone(document.preset_bank);
  const policies = structuredClone(document.descriptor.path_policies);
  policies[0].kind = 'SERIAL';
  assert.throws(() => departureLiteral(bank, bank.edges[0].from, { ...document.descriptor, path_policies: policies }), /policy kind/);
});

test('Knotwork keeps only Crumble and Collapse at authored durations', async () => {
  const { preset_bank: bank, descriptor } = JSON.parse(
    await readFile(new URL('../patterns/knotwork.shader.json', import.meta.url), 'utf8'));
  const expected = [
    'Collapse{12, math::ease_in_out_sin}',
    'Crumble{80, 0.65f}',
    'Collapse{12, math::ease_in_out_sin}',
  ];
  const { generated_order: order } = bank.choreography;
  assert.equal(bank.edges.length, order.length);
  for (const [index, from] of order.entries()) {
    const edge = bank.edges.find(candidate => candidate.from === from);
    assert.equal(edge?.to, order[(index + 1) % order.length]);
    assert.equal(departureLiteral(bank, from, descriptor),
      `Segue::Preset::${expected[index % expected.length]}`);
  }
});

test('spherical weaves default to Fade without an authored segue', async () => {
  for (const name of ['filigree', 'knotwork']) {
    const { preset_bank: bank, descriptor } = JSON.parse(
      await readFile(new URL(`../patterns/${name}.shader.json`, import.meta.url), 'utf8'));
    for (const edge of bank.edges) {
      const easing = edge.easing === 'LINEAR' ? 'math::ease_linear' : 'math::ease_in_out_sin';
      delete edge.segue;
      assert.equal(departureLiteral(bank, edge.from, descriptor), `Segue::Preset::Fade{${edge.duration}, ${easing}}`);
    }
  }
});

test('each authored edge selects its own C++ policy and duration', async () => {
  const pattern = JSON.parse(await readFile(new URL('../patterns/knotwork.shader.json', import.meta.url), 'utf8'));
  const { preset_bank: bank, descriptor } = pattern;
  const choices = [
    ['SNAP', 'Snap{}'], ['FADE', 'Fade{17, math::ease_in_out_sin}'], ['COLLAPSE', 'Collapse{18, math::ease_in_out_sin}'],
    ['LERP', 'Lerp{19, math::ease_in_out_sin}'],
    ['CRUMBLE', 'Crumble{20, 0.2f, false}', { easing: 'LINEAR', noise: 0.2, freeze_outgoing: false }],
    ['MELT', 'Melt{21, 0.75f}', { easing: 'LINEAR', viscosity: 0.75 }],
    ['MELT', 'Melt{22, 0.55f, true, math::ease_in_out_sin}'],
    ['CRUMBLE', 'Crumble{23, 0.65f, false, math::ease_in_out_sin}', { freeze_outgoing: false }],
  ];
  for (const [index, [segue, literal, options]] of choices.entries()) {
    const edge = bank.edges.find(candidate => candidate.from === bank.choreography.generated_order[index]);
    Object.assign(edge, { segue, duration: 16 + index, easing: 'EASE_IN_OUT_SIN' }, options);
    assert.equal(departureLiteral(bank, edge.from, descriptor), `Segue::Preset::${literal}`);
  }
  const dwells = bank.choreography.generated_order.map((id, index) => {
    const dwell = 600 + index;
    bank.choreography.dwell[id] = dwell;
    return dwell;
  });
  const compiled = compileShaderDocument(pattern, { catalog });
  const sections = generatedSections(compiled, undefined, SHADER_DOCUMENT_PROMOTION_OPTIONS.knotwork);
  assert.ok(sections.identity.includes(dwells.join(', ')));
  for (const [, literal] of choices)
    assert.ok(sections.params.includes(`segue = Segue::Preset::${literal};`));
});

test('departure literals omit default freeze arguments and preserve polar controls', () => {
  for (const [policy, control, expected] of [
    ['Crumble', 'noise', '0.65f'], ['Melt', 'viscosity', '0.55f'],
    ['Lerp', null, 'math::ease_linear'], ['Fade', null, 'math::ease_linear'], ['Collapse', null, 'math::ease_linear'],
  ]) {
    const bank = structuredClone(document.preset_bank);
    const edge = bank.edges[0];
    const literal = () => departureLiteral(bank, edge.from, document.descriptor);
    Object.assign(edge, { segue: policy.toUpperCase(), duration: 42, easing: 'LINEAR' });
    const prefix = `Segue::Preset::${policy}{42, `;
    assert.equal(literal(), prefix + expected + '}');
    edge.freeze_outgoing = Boolean(control);
    assert.equal(literal(), prefix + expected + '}');
    edge.freeze_outgoing = !control;
    if (control) edge[control] = 0;
    assert.equal(literal(), prefix + (control ? '0.0f' : expected) + `, ${!control}}`);
    edge.duration = 0;
    assert.equal(literal(), 'Segue::Preset::Snap{}');
  }
});

test('polar generation rejects invalid shape, time and control values', () => {
  const bank = structuredClone(document.preset_bank);
  const edge = bank.edges[0];
  const literal = () => departureLiteral(bank, edge.from, document.descriptor);
  Object.assign(edge, { segue: 'MELT', duration: 4, easing: 'LINEAR' });
  assert.throws(literal, /five ticks/);
  edge.duration = bank.choreography.dwell[edge.from];
  assert.throws(literal, /shorter than its dwell/);
  edge.duration = 42;
  edge.viscosity = Infinity;
  assert.throws(literal, /viscosity/);
  edge.viscosity = 1;
  edge.freeze_outgoing = 0;
  assert.throws(literal, /boolean/);
});

test('Tiling lerp between solids requires stored morph endpoints', async () => {
  const { preset_bank: bank, descriptor } = JSON.parse(
    await readFile(new URL('../patterns/filigree.shader.json', import.meta.url), 'utf8'));
  const edge = bank.edges[0];
  edge.segue = 'LERP';
  assert.throws(() => departureLiteral(bank, edge.from, descriptor), /source morph/);
  descriptor.chain.find(slot => slot.operator === 'sample.spherical-tiling.v1').source_morph = true;
  assert.equal(departureLiteral(bank, edge.from, descriptor), `Segue::Preset::Lerp{${edge.duration}, math::ease_linear}`);
});

test('missing departure edges require automatic snap fallback', () => {
  const bank = structuredClone(document.preset_bank);
  bank.edges = [];
  const id = bank.choreography.generated_order[0];
  assert.throws(() => departureLiteral(bank, id), /fall back to SNAP/);
  bank.absent_edge_fallback.automatic = 'SNAP';
  assert.equal(departureLiteral(bank, id), 'Segue::Preset::Snap{}');
});


test('affine path length varies only for a warp with an authored selector', async () => {
  const edited = structuredClone(document);
  edited.preset_bank.presets[0].values['affine.path-length'] = 'on';
  edited.preset_bank.presets[1].values['affine.path-length'] = 'off';
  const compiled = compileShaderDocument(edited, { catalog });
  assert.equal(compiled.status, 'VALID');
  const header = await readFile(new URL('../effects/KaleidoscopeSmooth.h', import.meta.url), 'utf8');
  assert.throws(() => updateHeader(header, compiled), /topology must be uniform: affine.path-length/);
  const authored = header.replace('Pullback::AffineParams, B, "affine"',
    'Pullback::Warp::AuthoredAffineParams, B, "affine"');
  const generated = updateHeader(authored, compiled);
  assert.match(generated, /get<"affine">\(\)\.path_length = 1;/);
  assert.match(generated, /get<"affine">\(\)\.path_length = 0;/);
});

test('composed topology cannot vary between presets', () => {
  const edited = structuredClone(document);
  assert.ok(edited.preset_bank.presets.length >= 2);
  const id = 'colorize.brightness-envelope';
  const parameter = edited.descriptor.parameters.find((entry) => entry.id === id);
  const first = edited.preset_bank.presets[0].values[id];
  edited.preset_bank.presets[1].values[id] = parameter.domain.values.find((value) => value !== first);
  const compiled = compileShaderDocument(edited, { catalog });
  assert.equal(compiled.status, 'VALID');
  assert.throws(() => generatedSections(compiled), /topology must be uniform: colorize.brightness-envelope/);
});

test('generated planar presets assign their selectors and every compiled family', () => {
  const edited = structuredClone(document);
  const sample = edited.descriptor.chain.find(slot => slot.label === 'sample');
  sample.operator = PLANAR_SOURCE_OPERATOR;
  const planar = {
    id: sample.operator, input: 'plane', output: 'field',
    params: [
      { id: 'source', topology: true, blend: true, values: ['grid', 'spiral', 'twin-wave'], default: 'grid' },
      { id: 'grid-pattern-freq', min: 0, max: 64, default: 1, curve: 'lerp' },
      { id: 'spiral-arms', min: 0, max: 12, default: 3, curve: 'snap' },
      { id: 'spiral-coordinate-system', topology: true, values: ['plane', 'equirectangular'], default: 'plane' },
      { id: 'twin-wave-angle-speed', min: 0, max: 1, default: 0, curve: 'lerp' },
    ],
  };
  const planarCatalog = { ...catalog, operators: [
    ...catalog.operators.filter(operator => operator.id !== sample.operator), planar,
  ] };
  edited.descriptor.parameters = [
    ...edited.descriptor.parameters.filter(({ id }) => !id.startsWith('sample.')),
    ...planar.params.map(field => declarationFromCatalogField('sample', field, sample.operator)),
  ];
  edited.descriptor.serialization.fields = edited.descriptor.parameters.map(({ id }) => id);
  for (const [index, preset] of edited.preset_bank.presets.entries()) {
    preset.values = Object.fromEntries(Object.entries(preset.values).filter(([id]) => !id.startsWith('sample.')));
    Object.assign(preset.values, {
      'sample.source': index === 1 ? 'spiral' : 'grid',
      'sample.grid-pattern-freq': 3 + index,
      'sample.spiral-arms': index === 1 ? 6 : 4,
      'sample.spiral-coordinate-system': index === 1 ? 'equirectangular' : 'plane',
      'sample.twin-wave-angle-speed': 0.5,
    });
  }
  const compiled = compileShaderDocument(edited, { catalog: planarCatalog });
  assert.equal(compiled.status, 'VALID', JSON.stringify(compiled.diagnostics));
  const { params } = generatedSections(compiled, undefined, { catalog: planarCatalog });
  assert.match(params, /get<"source">\(\)\.source = Pullback::Source::PlanarKind::GRID;/);
  assert.match(params, /get<"source">\(\)\.source = Pullback::Source::PlanarKind::SPIRAL;/);
  assert.match(params, /get<"source_grid">\(\)\.pattern_freq = 4\.0f;/);
  assert.match(params, /get<"source_spiral">\(\)\.arms = 6\.0f;/);
  assert.match(params, /get<"source_spiral">\(\)\.coordinate_system = 1;/);
  assert.doesNotMatch(params, /source_twin_wave/);
});

test('a mismatched document identity cannot rewrite its composed header', async (t) => {
  const root = await fixture(t);
  const path = join(root, 'patterns/alien_brain.shader.json');
  const authored = JSON.parse(await readFile(path, 'utf8'));
  authored.effect_id = 'other-effect';
  await writeFile(path, JSON.stringify(authored));
  const header = join(root, 'effects/Alpha.h');
  const original = await readFile(header, 'utf8');
  await assert.rejects(generate({ root }), /names effect "other-effect", expected "alien-brain"/);
  assert.equal(await readFile(header, 'utf8'), original);
});

test('a composed document requires authored dwell', () => {
  const authored = structuredClone(document);
  delete authored.preset_bank.choreography.dwell;
  const compiled = compileShaderDocument(authored, { catalog });
  assert.equal(compiled.status, 'VALID');
  assert.throws(() => generatedSections(compiled), /must declare choreography.dwell/);
});


test('invalid authored preset reports its document diagnostics before generation', async (t) => {
  const root = await fixture(t);
  const path = join(root, 'patterns/kaleidoscope_smooth.shader.json');
  const authored = JSON.parse(await readFile(path, 'utf8'));
  authored.preset_bank.presets[0].values['sample.pattern-freq'] = 1e20;
  await writeFile(path, JSON.stringify(authored));
  await assert.rejects(generate({ root, check: true }), error =>
    error.message.includes('patterns/kaleidoscope_smooth.shader.json') &&
    error.message.includes('VALUE_OUT_OF_RANGE'));
});

test('GridWorms keeps its authored stage order and keyed twist controls', async () => {
  const source = JSON.parse(await readFile(new URL('../patterns/grid_worms.shader.json', import.meta.url), 'utf8'));
  const compiled = compileShaderDocument(source, { catalog });
  assert.equal(compiled.status, 'VALID');
  assert.equal(source.document_id, 'grid-worms');
  assert.equal(source.effect_id, 'grid-worms');
  assert.deepEqual(source.descriptor.chain.map(({ operator }) => operator), [
    'sphere.lens.twist.v2', 'sphere.rotate.v2', 'project.gnomonic.v2',
    'sample.tessellation.v3', 'colorize.generated-palette.v4', 'color.modulate.v1',
  ]);
  const values = source.preset_bank.presets[0].values;
  const assignments = presetAssignments(source, values);
  const literal = id => floatLiteral(values[id]);
  assert.equal(assignments.get('lens1.twist_angle'), literal('lens1.twist-angle'));
  assert.equal(assignments.get('lens1.distribution'), literal('lens1.twist-distribution'));
  assert.equal(assignments.get('lens1.speed'), literal('lens1.speed'));
  assert.equal(assignments.get('lens1.drift'), literal('lens1.drift'));
  assert.equal(assignments.get('source.cell_scale'), literal('sample.cell-scale'));
  assert.equal(assignments.has('source.kind'), false);
  assert.equal(assignments.has('source.fill'), false);
  assert.equal(assignments.get('modulation.modulation.sine.frequency'),
    literal('modulation.sine-frequency'));
  assert.equal(assignments.has('value.edge_width'), false);
  source.descriptor.chain[0].label = 'whorl';
  source.descriptor.chain[0].resource_key = 'spin';
  const renamed = Object.fromEntries(Object.entries(values).map(([id, value]) =>
    [id.replace(/^lens1\./, 'whorl.'), value]));
  assert.equal(presetAssignments(source, renamed).get('spin.twist_angle'),
    literal('lens1.twist-angle'));
});


test('every catalog operator retains all scalar values and topology selections', () => {
  let selectors = 0;
  for (const operator of catalog.operators) {
    const slot = { label: 'authored', operator: operator.id, resource_key: 'instance' };
    const authored = { descriptor: { chain: [slot] } };
    const values = Object.fromEntries(operator.params.map(field => [`authored.${field.id}`, field.default]));
    const assignments = presetAssignments(authored, values);
    for (const field of operator.params) {
      const id = `authored.${field.id}`;
      if (field.topology) {
        for (const choice of field.values) {
          const chosen = { ...values, [id]: choice };
          assert.equal(topologySelections(authored, chosen).get(id), choice, `${operator.id}/${id}/${choice}`);
          assert.doesNotThrow(() => presetAssignments(authored, chosen));
          ++selectors;
        }
      } else if (!(operator.id === 'sphere.rotate.v2' && field.id === 'spin-speed') && field.id !== 'edge-width') {
        assert.ok(assignments.size > 0, `${operator.id}/${id}`);
      }
    }
  }
  assert.ok(selectors > 100);
});

test('operator bindings preserve authored resource keys and native member names', () => {
  const authored = { descriptor: { chain: [
    { label: 'lattice', operator: 'sample.tessellation.v3' },
    { label: 'map', operator: 'project.cubic.v1' },
    { label: 'flow', operator: 'sphere.displace.potential.v1', resource_key: 'velocity' },
    { label: 'slide', operator: 'warp.affine.v4', resource_key: 'plane' },
  ] } };
  assert.deepEqual([...presetAssignments(authored, {
    'lattice.cell-scale': 2, 'lattice.cell-shape': 0.5,
    'lattice.cell-softness': 0.25, 'lattice.cell-radius': 0.125,
    'map.coordinate-scale': 4,
    'flow.term-3-amplitude': 0.75, 'flow.term-3-phase': 0.125,
    'slide.lattice-period': 1.5,
  })], [
    ['source.cell_scale', '2.0f'], ['source.cell_shape', '0.5f'],
    ['source.cell_softness', '0.25f'], ['source.cell_radius', '0.125f'],
    ['projection.coordinate_scale', '4.0f'],
    ['velocity.terms[2].amplitude', '0.75f'], ['velocity.terms[2].phase', '0.125f'],
    ['plane.lattice_period', '1.5f'],
  ]);
});

test('authored topology emits each composed catalog choice as its stored selector', () => {
  let checked = 0;
  for (const operator of catalog.operators) {
    if (['color.modulate.v1', PLANAR_SOURCE_OPERATOR].includes(operator.id)) continue;
    const authored = { descriptor: { chain: [{ label: 'node', operator: operator.id, resource_key: 'native' }] } };
    for (const field of operator.params.filter(field => field.topology)) {
      if (field.id === 'palette-mapping') continue;
      for (const [index, choice] of field.values.entries()) {
        const result = [...presetAssignments(authored, { [`node.${field.id}`]: choice }, { authoredTopology: true })];
        if (operator.id === 'sample.tessellation.v3' && ['kind', 'fill'].includes(field.id)) {
          assert.equal(result.length, 0, `${operator.id}/${field.id}/${choice} is pinned by the source family`);
          continue;
        }
        if (operator.id === 'project.cubed-sphere.v1' && field.id === 'solid') {
          assert.equal(result.length, 0, 'the composed cubed-sphere projection uses cube geometry');
          continue;
        }
        if (operator.id === 'warp.affine.v4' && field.id === 'path-length') {
          assert.equal(result.length, 0, `${operator.id}/${field.id}/${choice} is pinned by the stage's TrackPath`);
          continue;
        }
        if (operator.id === 'colorize.generated-palette.v4' && field.id === 'phase-motion') {
          assert.equal(result.length, 0, 'fixed palettes use sine phase motion');
          const live = presetAssignments(authored, { 'node.phase-motion': choice }, { authoredPalette: true });
          assert.equal(live.get('native.phase_motion'), String(index));
          continue;
        }
        assert.equal(result.length, 1, `${operator.id}/${field.id}/${choice}`);
        if (field.id === 'brightness-envelope')
          assert.deepEqual(result[0], ['native.brightness_envelope', `Pullback::Color::BrightnessEnvelope::${choice.toUpperCase()}`]);
        else
          assert.equal(result[0][1], String(index), `${operator.id}/${field.id}/${choice}`);
        ++checked;
      }
    }
  }
  assert.ok(checked > 100);
});

test('cubed-sphere promotion accepts cube geometry and rejects other solids', () => {
  const authored = structuredClone(document);
  const slot = authored.descriptor.chain.find(slot => slot.operator.startsWith('project.'));
  slot.operator = 'project.cubed-sphere.v1';
  const operator = catalog.operators.find(operator => operator.id === slot.operator);
  const prefix = `${slot.label}.`;
  authored.descriptor.parameters = [
    ...authored.descriptor.parameters.filter(field => !field.id.startsWith(prefix)),
    ...operator.params.map(field => declarationFromCatalogField(slot.label, field, operator.id)),
  ];
  authored.descriptor.serialization.fields = authored.descriptor.parameters.map(field => field.id);
  for (const preset of authored.preset_bank.presets) {
    preset.values = {
      ...Object.fromEntries(Object.entries(preset.values).filter(([id]) => !id.startsWith(prefix))),
      ...Object.fromEntries(operator.params.map(field => [prefix + field.id, field.default])),
    };
  }
  const settings = { authoredTopology: true };
  const compiled = compileShaderDocument(authored, { catalog });
  assert.equal(compiled.status, 'VALID', JSON.stringify(compiled.diagnostics));
  assert.doesNotMatch(generatedSections(compiled, undefined, settings).params, /\.solid = /);
  authored.preset_bank.presets[0].values[prefix + 'solid'] = 'tetrahedron';
  const nonCube = compileShaderDocument(authored, { catalog });
  assert.equal(nonCube.status, 'VALID', JSON.stringify(nonCube.diagnostics));
  assert.throws(() => generatedSections(nonCube, undefined, settings),
    /cubed-sphere projection requires the cube solid/);
});

test('camera spin binding follows its authored label', async () => {
  const authored = JSON.parse(await readFile(new URL('../patterns/grid_worms.shader.json', import.meta.url), 'utf8'));
  const rotate = authored.descriptor.chain.find(slot => slot.operator === 'sphere.rotate.v2');
  const original = rotate.label;
  rotate.label = 'view';
  for (const parameter of authored.descriptor.parameters)
    if (parameter.id.startsWith(`${original}.`)) parameter.id = parameter.id.replace(`${original}.`, 'view.');
  authored.descriptor.serialization.fields = authored.descriptor.serialization.fields.map(id => id.replace(`${original}.`, 'view.'));
  for (const preset of authored.preset_bank.presets) {
    for (const id of Object.keys(preset.values).filter(id => id.startsWith(`${original}.`))) {
      preset.values[id.replace(`${original}.`, 'view.')] = preset.values[id];
      delete preset.values[id];
    }
  }
  const assignments = presetAssignments(authored, { 'view.wander': 0.25 });
  assert.equal(assignments.get('projection.camera_wander'), '0.25f');
});

test('spiral coordinate systems and spherical centers survive C++ export', () => {
  const source = { descriptor: { chain: [
    { label: 'sample', operator: 'sample.spiral.v3' },
  ] } };
  for (const authoredTopology of [false, true]) {
    const assignments = presetAssignments(source, {
      'sample.coordinate-system': 'equirectangular',
      'sample.center-azimuth': 0.5,
      'sample.center-polar': 0.75,
    }, { authoredTopology });
    assert.equal(assignments.get('source.coordinate_system'),
      selector('sample.spiral.v3', 'coordinate-system', 'equirectangular'));
    assert.equal(assignments.get('source.center_azimuth'), '0.5f');
    assert.equal(assignments.get('source.center_polar'), '0.75f');
  }
});

test('authored affine periods and sample coverage retain their independent storage', () => {
  const authored = { descriptor: { chain: [
    { label: 'warp', operator: 'warp.affine.v4' },
    { label: 'sample', operator: 'sample.tessellation.v3' },
  ] } };
  const assignments = presetAssignments(authored, {
    'warp.lattice-period': 0.5, 'sample.cell-scale': 2,
    'sample.edge-width': 0.25, 'sample.weight-mode': 'projection',
    'sample.coverage-mode': 'edge-fade', 'sample.kind': 'square',
    'sample.fill': 'cells',
  }, { authoredTopology: true });
  assert.equal(assignments.get('outer_warp.lattice_period'), '0.5f');
  assert.equal(assignments.get('source.edge_width'), '0.25f');
  assert.equal(assignments.get('source.coverage_mode'),
    selector('sample.tessellation.v3', 'coverage-mode', 'edge-fade'));
  assert.equal(assignments.get('source.weight_mode'),
    selector('sample.tessellation.v3', 'weight-mode', 'projection'));
  assert.ok(!assignments.has('source.kind') && !assignments.has('source.fill'));
  assert.ok(!assignments.has('value.edge_width'));
});

test('authored rotations retain independent keys and per-preset spin speeds', async () => {
  const chain = { descriptor: { chain: [
    { label: 'near', operator: 'sphere.rotate.v2' },
    { label: 'far', operator: 'sphere.rotate.v2', resource_key: 'world' },
  ] } };
  assert.deepEqual([...presetAssignments(chain, {
    'near.wander': 0.25, 'near.spin-speed': 0.03125,
    'far.wander': 0.75, 'far.spin-speed': 0.015625,
  }, { authoredTopology: true })], [
    ['near.wander', '0.25f'], ['near.spin_speed', '0.03125f'],
    ['world.wander', '0.75f'], ['world.spin_speed', '0.015625f'],
  ]);
  const authored = JSON.parse(await readFile(new URL('../patterns/kaleidoscope_hex_bright.shader.json', import.meta.url), 'utf8'));
  const operator = catalog.operators.find(operator => operator.id === 'sphere.rotate.v2');
  authored.descriptor.parameters.push(declarationFromCatalogField('camera', operator.params.find(field => field.id === 'spin-speed'), operator.id));
  authored.descriptor.serialization.fields.push('camera.spin-speed');
  authored.preset_bank.presets[0].values['camera.spin-speed'] = 0;
  authored.preset_bank.presets[1].values['camera.spin-speed'] = 0.03125;
  const compiled = compileShaderDocument(authored, { catalog });
  assert.equal(compiled.status, 'VALID');
  const generated = generatedSections(compiled, undefined, { authoredTopology: true });
  assert.match(generated.params, /get<"camera">\(\)\.spin_speed = 0\.03125f;/);
  assert.doesNotMatch(generated.identity, /CAMERA_SPIN_RATE/);
  assert.throws(() => generatedSections(compiled), /camera spin must be uniform/);
});

test('affine warp keeps its fallback period, repeat and winding controls', () => {
  const authored = { descriptor: { chain: [
    { label: 'repeat', resource_key: 'scroll', operator: 'warp.affine.v4' },
    { label: 'sample', operator: 'sample.tessellation.v3' },
  ] } };
  for (const authoredTopology of [false, true]) {
    const assignments = presetAssignments(authored, {
      'repeat.lattice-period': 0.5, 'repeat.translation-x': -1.5,
      'repeat.translation-y': 2.25, 'repeat.repeat-cells': 3,
      'sample.cell-scale': 2,
    }, { authoredTopology });
    assert.equal(assignments.get('scroll.lattice_period'), '0.5f');
    assert.equal(assignments.get('scroll.repeat_cells'), '3.0f');
    assert.equal(assignments.get('scroll.translation_x'), '-1.5f');
    assert.equal(assignments.get('scroll.translation_y'), '2.25f');
  }
});
