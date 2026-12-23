import { spawnSync } from 'node:child_process';
import { mkdtempSync, writeFileSync, rmSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { createHash } from 'node:crypto';
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFile, readdir } from 'node:fs/promises';
import {
  DEFAULT_LIMITS,
  PRESET_EASINGS,
  LABEL_PATTERN,
  declarationFromCatalogField,
  ShaderDocumentError,
  applyEasing,
  canonicalPresetBank,
  chainArenaBytes,
  classifyExport,
  compileShaderDocument,
  evaluateTransition,
  exportShaderDocumentJson,
  freezesOutgoing,
  FRAGMENT_COORDINATE_OPERATOR,
  fixedDerivedBinding,
  fragmentReadCoupling,
  interpolateNormalizedGroup,
  interpolateValue,
  migrateLegacyShaderSnapshot,
  parseShaderDocument,
  promotedControlNames,
  promotionDiagnostics,
  stableStringify,
  validateShaderDocument,
} from './shader_workbench.mjs';
import { sha256Hex } from './sha256.mjs';
import { loadEffectIdentities } from './effect_roster.mjs';

// scripts/shader_workbench.mjs and scripts/sha256.mjs are the sources of
// daydream's shader/ mirrors.
// engine_catalog.json states the wasm32 operator ABI.
const lf = (text) => text.replaceAll('\r\n', '\n');

const CATALOG = JSON.parse(
  await readFile(new URL('./engine_catalog.json', import.meta.url), 'utf8'));
const EXAMPLE = lf(await readFile(
  new URL('../patterns/example.shader.json', import.meta.url), 'utf8'));

/** @returns {Object} A fresh parse of the v2 example document, safe to mutate. */
const example = () => JSON.parse(EXAMPLE);

const DUPLICATE_OPERATOR = lf(await readFile(
  new URL('../tests/data/duplicate_operator.shader.json', import.meta.url), 'utf8'));

/** @returns {Object} A fresh parse of the duplicate-operator document. */
const duplicateOperator = () => JSON.parse(DUPLICATE_OPERATOR);

/** Compiles with the source catalog. @param {*} source @param {Object} [options] */
const compile = (source, options = {}) =>
  compileShaderDocument(source, { catalog: CATALOG, ...options });

/** Validates with the source catalog. @param {Object} document */
const validate = (document) =>
  validateShaderDocument(document, { catalog: CATALOG });

/** @returns {Object} The example document re-chained with catalog defaults. */
const chainDocument = (entries) => {
  const document = example();
  document.descriptor.chain = entries;
  const declarations = entries.flatMap(({ label, operator }) =>
    CATALOG.operators.find((entry) => entry.id === operator).params
      .map((field) => declarationFromCatalogField(label, field, operator)))
    .sort((a, b) => (a.id < b.id ? -1 : 1));
  document.descriptor.parameters = declarations;
  document.descriptor.serialization.fields = declarations.map(({ id }) => id);
  for (const preset of document.preset_bank.presets)
    preset.values = Object.fromEntries(declarations.map(({ id, default: value }) => [id, value]));
  return document;
};

const withAdmissionOperator = (operatorId, index) => {
  const document = example();
  const operator = CATALOG.operators.find((entry) => entry.id === operatorId);
  document.descriptor.chain.splice(index, 0, { label: 'admission', operator: operatorId });
  for (const field of operator.params) {
    const declaration = declarationFromCatalogField('admission', field, operatorId);
    document.descriptor.parameters.push(declaration);
    document.descriptor.serialization.fields.push(declaration.id);
    for (const preset of document.preset_bank.presets)
      preset.values[declaration.id] = declaration.default;
  }
  return document;
};

test('field documents reject invalid mode orders without clamping', () => {
  for (const [operator, edits] of [
    ['sphere.displace.potential.v1', {'term-1-l': 'two', 'term-1-m': 'three'}],
  ]) {
    const document = withAdmissionOperator(operator, 1);
    assert.equal(compile(document).status, 'VALID');
    Object.assign(document.preset_bank.presets[0].values,
      Object.fromEntries(Object.entries(edits).map(([key, value]) => [`admission.${key}`, value])));
    const before = structuredClone(document);
    const result = compile(document);
    assert.equal(result.status, 'INVALID');
    assert.ok(result.diagnostics.some(({code}) => code === 'INADMISSIBLE_PARAMETERS'));
    assert.deepEqual(document, before);
  }
  const document = withAdmissionOperator('sphere.displace.symmetric.v2', 1);
  document.preset_bank.presets[0].values['admission.strength'] = 4;
  assert.equal(compile(document).status, 'VALID');
});

test('polyhedral potential terms retain independent latent harmonic controls', () => {
  const document = withAdmissionOperator('sphere.displace.potential.v1', 1);
  const values = document.preset_bank.presets[0].values;
  values['admission.term-1-type'] = 'tetrahedral';
  values['admission.term-1-l'] = 'two';
  values['admission.term-1-m'] = 'seven';
  values['admission.term-1-amplitude'] = 1;
  const accepted = compile(document);
  assert.equal(accepted.status, 'VALID');
  assert.equal(accepted.document.preset_bank.presets[0]
    .values['admission.term-1-m'], 'seven');
  values['admission.term-1-type'] = 'mode';
  const rejected = compile(document);
  assert.equal(rejected.status, 'INVALID');
  assert.ok(rejected.diagnostics.some(({code}) => code === 'INADMISSIBLE_PARAMETERS'));
});

test('current Twist angles round-trip without changing their distribution', () => {
  const document = withAdmissionOperator('sphere.lens.twist.v2', 1);
  const values = document.preset_bank.presets[0].values;
  values['admission.twist-angle'] = -8;
  values['admission.twist-distribution'] = 0.5;
  const result = compileShaderDocument(document, { catalog: CATALOG });
  assert.equal(result.status, 'VALID', JSON.stringify(result.diagnostics));
  assert.equal(result.document.preset_bank.presets[0].values['admission.twist-angle'], -8);
  assert.equal(result.document.preset_bank.presets[0].values['admission.twist-distribution'], 0.5);
  assert.deepEqual(document, result.document);
});

test('retired Twist rate controls are rejected without conversion', () => {
  const document = withAdmissionOperator('sphere.lens.twist.v2', 1);
  const angle = 'admission.twist-angle';
  const rate = declarationFromCatalogField('admission',
    { id: 'twist-rate', min: -12, max: 12, default: 3, curve: 'lerp' }, 'sphere.lens.twist.v2');
  document.descriptor.parameters = document.descriptor.parameters.map(
    (entry) => entry.id === angle ? rate : entry);
  document.descriptor.serialization.fields = document.descriptor.serialization.fields.map(
    (id) => id === angle ? rate.id : id);
  for (const preset of document.preset_bank.presets) {
    delete preset.values[angle];
    preset.values[rate.id] = 3;
  }
  const original = structuredClone(document);
  const result = compileShaderDocument(document, { catalog: CATALOG });
  assert.equal(result.status, 'INVALID');
  assert.ok(result.diagnostics.some((diagnostic) => diagnostic.code === 'UNBOUND_PARAMETER'));
  assert.deepEqual(document, original);
});

test('retired modulation operators are rejected without conversion', () => {
  const current = example();
  assert.equal(compile(current).status, 'VALID');
  for (const operator of ['colorize.generated-palette.v3', 'modulate.field.v1',
    'modulate.hue-shift.v1']) {
    const document = structuredClone(current);
    document.descriptor.chain.at(-1).operator = operator;
    const original = structuredClone(document);
    const result = compile(document);
    assert.equal(result.status, 'INVALID');
    assert.ok(result.diagnostics.some(({ code }) => code === 'UNKNOWN_OPERATOR'));
    assert.deepEqual(document, original);
  }
});

test('edge-width domains must match the current catalog', () => {
  const document = example();
  const slot = document.descriptor.chain.find(({ operator }) => operator === 'sample.grid.v4');
  const operator = CATALOG.operators.find(({ id }) => id === slot.operator);
  const field = operator.params.find(({ id }) => id === 'edge-width');
  const width = declarationFromCatalogField(slot.label, field, operator.id);
  document.descriptor.parameters.push(width);
  document.descriptor.serialization.fields.push(width.id);
  for (const preset of document.preset_bank.presets) preset.values[width.id] = width.default;
  const before = structuredClone(document);
  const result = compile(document);
  assert.equal(result.status, 'VALID', JSON.stringify(result.diagnostics));
  const current = result.document.descriptor.parameters.find(({ id }) => id === width.id);
  assert.equal(current.domain.maximum, field.max);
  assert.equal(current.default, width.default);
  assert.deepEqual(result.document.preset_bank, before.preset_bank);
  assert.deepEqual(document, before);
  result.document.preset_bank.presets[0].values[width.id] = 2;
  assert.equal(compile(result.document).status, 'VALID');
  assert.deepEqual(compile(result.document).document, result.document);
  for (const maximum of [1, 0.5]) {
    width.domain.maximum = maximum;
    const original = structuredClone(document);
    const rejected = compile(document);
    assert.equal(rejected.status, 'INVALID');
    assert.ok(rejected.diagnostics.some(({ code }) => code === 'SCALAR_DOMAIN_MISMATCH'));
    assert.deepEqual(document, original);
  }
});

test('Mobius generators admit zero and interpolate every component', () => {
  const document = withAdmissionOperator('sphere.lens.mobius.v3', 1);
  assert.equal(compile(document).status, 'VALID');
  for (const parameter of document.descriptor.parameters)
    if (parameter.id.startsWith('admission.')) {
      assert.equal(parameter.interpolation.kind, 'LINEAR');
      parameter.default = 0;
    }
  for (const preset of document.preset_bank.presets)
    for (const id of Object.keys(preset.values))
      if (id.startsWith('admission.')) preset.values[id] = 0;
  assert.equal(compile(document).status, 'VALID');
  document.preset_bank.presets[1].values['admission.spin-x'] = 7;
  assert.equal(compile(document).status, 'INVALID');
});

test('sparse Curl admission resolves omitted scale and integrator defaults', () => {
  const document = withAdmissionOperator('warp.curl-flow.v2', 2);
  const omitted = (id) => id.startsWith('admission.') && id !== 'admission.strength';
  document.descriptor.parameters = document.descriptor.parameters.filter(({ id }) => !omitted(id));
  document.descriptor.serialization.fields = document.descriptor.serialization.fields.filter((id) => !omitted(id));
  for (const preset of document.preset_bank.presets)
    for (const id of Object.keys(preset.values)) if (omitted(id)) delete preset.values[id];
  assert.equal(compile(document).status, 'VALID');
  document.preset_bank.presets[1].values['admission.strength'] = -0.03125;
  assert.equal(compile(document).status, 'VALID');
  const catalog = structuredClone(CATALOG);
  const strength = catalog.operators.find(({ id }) => id === 'warp.curl-flow.v2').params
    .find(({ id }) => id === 'strength');
  strength.min = -0.25;
  strength.max = 0.25;
  document.descriptor.parameters.find(({ id }) => id === 'admission.strength').domain =
    { minimum: -0.25, maximum: 0.25 };
  assert.equal(compile(document, { catalog }).status, 'VALID');
  document.preset_bank.presets[1].values['admission.strength'] = 0.25;
  const result = compile(document, { catalog });
  assert.equal(result.status, 'INVALID');
  assert.deepEqual(result.diagnostics.map(({ code, path }) => ({ code, path })), [
    { code: 'INADMISSIBLE_PARAMETERS', path: '$.preset_bank.presets[1].values' },
  ]);
});

test('Curl admission accepts the entire bounded domain for every integrator', () => {
  const document = withAdmissionOperator('warp.curl-flow.v2', 2);
  for (const integrator of ['euler-1', 'midpoint-2', 'midpoint-4']) {
    for (const preset of document.preset_bank.presets) {
      preset.values['admission.integrator'] = integrator;
      preset.values['admission.scale'] = 4;
      preset.values['admission.strength'] = -0.03125;
    }
    assert.equal(compile(document).status, 'VALID');
  }
});

test('edge-fade modes require an upstream edge-distance projection for defaults and presets', () => {
  for (const mode of ['edge-fade', 'edge-fade-squared']) {
    const document = example();
    const coverage = document.descriptor.parameters.find((parameter) => parameter.id === 'sample.coverage-mode');
    if (!coverage.domain.values.includes(mode)) coverage.domain.values.push(mode);
    coverage.default = mode;
    for (const preset of document.preset_bank.presets) preset.values[coverage.id] = mode;
    assert.equal(compile(document).status, 'VALID');
    document.descriptor.chain.find((entry) => entry.label === 'project').operator = 'project.folded-sinusoidal.v2';
    const result = compile(document);
    assert.equal(result.status, 'INVALID');
    const paths = result.diagnostics.filter((diagnostic) => diagnostic.code === 'EDGE_DISTANCE_UNAVAILABLE').map((diagnostic) => diagnostic.path);
    assert.ok(paths.some((path) => path.endsWith('.default')));
    for (let index = 0; index < document.preset_bank.presets.length; index++)
      assert.ok(paths.includes(`$.preset_bank.presets[${index}].values.sample.coverage-mode`));
  }
});

test('legacy coverage domains expand without changing authored selections', () => {
  const document = example();
  const coverage = document.descriptor.parameters.find((parameter) => parameter.id === 'sample.coverage-mode');
  coverage.domain.values = ['none', 'weight', 'weight-squared', 'edge-fade'];
  coverage.default = 'edge-fade';
  for (const preset of document.preset_bank.presets) preset.values[coverage.id] = 'weight-squared';
  const before = structuredClone(document);
  const result = compile(document);
  assert.equal(result.status, 'VALID');
  const upgraded = result.document.descriptor.parameters.find((parameter) => parameter.id === coverage.id);
  assert.deepEqual(upgraded.domain.values, [...coverage.domain.values, 'edge-fade-squared']);
  assert.equal(upgraded.default, 'edge-fade');
  assert.deepEqual(result.document.preset_bank, before.preset_bank);
  assert.deepEqual(document, before);
  const expected = structuredClone(before);
  expected.descriptor.parameters.find((parameter) => parameter.id === coverage.id)
    .domain.values.push('edge-fade-squared');
  assert.deepEqual(result.document, expected);
});

test('legacy projection frame domains expand without changing authored selections', () => {
  const document = example();
  const project = document.descriptor.chain.find((entry) => entry.label === 'project');
  const operator = CATALOG.operators.find((entry) => entry.id === project.operator);
  const field = operator.params.find((entry) => entry.id === 'frame');
  const id = 'project.frame';
  document.descriptor.parameters = document.descriptor.parameters.filter((parameter) => parameter.id !== id);
  document.descriptor.parameters.push({
    ...declarationFromCatalogField('project', field, operator.id),
    default: 'spin-wander',
    domain: { values: ['identity', 'spin-wander'] },
  });
  if (!document.descriptor.serialization.fields.includes(id)) document.descriptor.serialization.fields.push(id);
  for (const preset of document.preset_bank.presets) preset.values[id] = 'identity';
  const before = structuredClone(document);
  const result = compile(document);
  assert.equal(result.status, 'VALID');
  const upgraded = result.document.descriptor.parameters.find((parameter) => parameter.id === id);
  assert.deepEqual(upgraded.domain.values, ['identity', 'spin-wander', 'spin-wander-tilted']);
  assert.equal(upgraded.default, 'spin-wander');
  assert.deepEqual(result.document.preset_bank, before.preset_bank);
  assert.deepEqual(document, before);
});

test('legacy gnomonic hemisphere domains expand and accept mirrored selections', async () => {
  const document = JSON.parse(await readFile(
    new URL('../patterns/alien_core.shader.json', import.meta.url), 'utf8'));
  const rename = (id) => id.startsWith('project.') ? `chart.${id.slice('project.'.length)}` : id;
  document.descriptor.chain.find(({ label }) => label === 'project').label = 'chart';
  for (const parameter of document.descriptor.parameters) parameter.id = rename(parameter.id);
  document.descriptor.serialization.fields = document.descriptor.serialization.fields.map(rename);
  for (const preset of document.preset_bank.presets)
    preset.values = Object.fromEntries(Object.entries(preset.values).map(([id, value]) => [rename(id), value]));
  const hemisphere = document.descriptor.parameters.find(({ id }) => id === 'chart.hemisphere');
  hemisphere.domain.values = ['folded', 'front', 'back'];
  for (const selection of hemisphere.domain.values) {
    hemisphere.default = selection;
    for (const preset of document.preset_bank.presets) preset.values[hemisphere.id] = selection;
    const before = structuredClone(document);
    const result = compile(document);
    assert.equal(result.status, 'VALID', JSON.stringify(result.diagnostics));
    const upgraded = result.document.descriptor.parameters.find(({ id }) => id === hemisphere.id);
    assert.deepEqual(upgraded.domain.values, ['folded', 'front', 'back', 'mirrored']);
    assert.equal(upgraded.default, selection);
    assert.deepEqual(result.document.preset_bank, before.preset_bank);
    assert.deepEqual(document, before);
    upgraded.default = 'mirrored';
    for (const preset of result.document.preset_bank.presets) preset.values[hemisphere.id] = 'mirrored';
    assert.equal(compile(result.document).status, 'VALID');
  }
});

test('gnomonic hemisphere migration rejects malformed enum domains', async () => {
  const document = JSON.parse(await readFile(
    new URL('../patterns/alien_core.shader.json', import.meta.url), 'utf8'));
  const index = document.descriptor.parameters.findIndex(({ id }) => id === 'project.hemisphere');
  for (const values of [
    ['back', 'front', 'folded'],
    ['folded', 'front'],
    ['folded', 'front', 'side'],
  ]) {
    document.descriptor.parameters[index].domain.values = values;
    const result = compile(document);
    assert.equal(result.status, 'INVALID');
    assert.ok(result.diagnostics.some(({ code, path }) => code === 'ENUM_DOMAIN_MISMATCH' &&
      path === `$.descriptor.parameters[${index}].domain.values`));
  }
});

test('sparse imports enforce the runtime parameter budget at its exact boundary', () => {
  const budget = CATALOG.budgets.max_params;
  const base = example();
  const [camera, project, sample, colorize] = base.descriptor.chain;
  const operatorFor = (entry) => CATALOG.operators.find((operator) => operator.id === entry.operator);
  const baseFields = base.descriptor.chain.reduce((count, entry) => count + operatorFor(entry).params.length, 0);
  const warps = CATALOG.operators.filter((operator) => operator.input === 'plane'
    && operator.output === 'plane' && operator.params.length > 0);
  const counts = new Map([[baseFields, []]]);
  const maxCount = budget + Math.max(...warps.map((operator) => operator.params.length));
  for (let depth = 0; depth < CATALOG.budgets.max_chain_ops - base.descriptor.chain.length; depth++) {
    for (const [count, chain] of [...counts]) {
      if (chain.length !== depth) continue;
      for (const operator of warps) {
        const next = count + operator.params.length;
        if (next <= maxCount && !counts.has(next)) counts.set(next, [...chain, operator]);
      }
    }
  }
  assert.ok(counts.has(budget), 'catalog operators must express the exact parameter budget');
  const nextCount = Math.min(...[...counts.keys()].filter((count) => count > budget));
  assert.ok(Number.isFinite(nextCount), 'catalog operators must express an over-budget chain');
  for (const parameterCount of [budget, nextCount]) {
    const document = example();
    document.descriptor.chain = [camera, project,
      ...counts.get(parameterCount).map((operator, index) => ({ label: `warp-${index}`, operator: operator.id })),
      sample, colorize];
    assert.ok(document.descriptor.chain.length <= CATALOG.budgets.max_chain_ops);
    assert.equal(document.descriptor.parameters.length, base.descriptor.parameters.length);
    const operators = document.descriptor.chain.map(operatorFor);
    assert.equal(operators.reduce((count, operator) => count + operator.params.length, 0), parameterCount);
    assert.ok(chainArenaBytes(operators, CATALOG.budgets) <= CATALOG.budgets.arena_bytes);
    const compiled = compile(document);
    if (parameterCount === budget) {
      assert.equal(compiled.status, 'VALID');
    } else {
      assert.notEqual(compiled.status, 'VALID');
      assert.deepEqual(compiled.diagnostics.map(({ code, path }) => ({ code, path })), [
        { code: 'BUDGET_EXCEEDED', path: '$.descriptor.chain' },
      ]);
      assert.ok(compiled.diagnostics[0].message.includes(`${parameterCount}`));
      assert.ok(compiled.diagnostics[0].message.includes(`${budget}`));
    }
  }
});

test('browser-compatible SHA-256 matches the published vectors', () => {
  assert.equal(sha256Hex(''),
    'e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855');
  assert.equal(sha256Hex('abc'),
    'ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad');
});

test('SHA-256 matches Node across padding boundaries and multiblock inputs', () => {
  for (const length of [55, 56, 63, 64, 65, 119, 120, 127, 128, 129, 4096]) {
    const text = 'a'.repeat(length);
    assert.equal(sha256Hex(text), createHash('sha256').update(text).digest('hex'), `${length} bytes`);
  }
  const text = '🌐 shader λ'.repeat(256);
  assert.equal(sha256Hex(text), createHash('sha256').update(text).digest('hex'));
});

test('the catalog exposes the complete workbench warp and source vocabulary', () => {
  const operators = new Map(
    CATALOG.operators.map((operator) => [operator.id, operator]));
  assert.equal(operators.get('warp.vortex.v2')?.name, 'Vortex');
  assert.deepEqual(
    operators.get('warp.curl-flow.v2')?.params
      .find((parameter) => parameter.id === 'integrator')?.values,
    ['euler-1', 'midpoint-2', 'midpoint-4'],
  );
  assert.ok(operators.has('sample.tessellation.v3'));
  assert.equal(operators.get('sample.spherical-tiling.v1')?.name, 'Tiling');
  for (const id of ['sample.spherical-noise.v1', 'sample.spherical-cells.v1', 'sample.spherical-tiling.v1']) {
    assert.equal(operators.get(id)?.input, 'sphere');
    assert.equal(operators.get(id)?.output, 'field');
    assert.ok(!operators.get(id).params.some((field) => field.id === 'coverage-mode'));
  }
  assert.ok(!operators.has('sample.lattice.v2'));
});

test('spherical source documents compile and round-trip without a planar stage', () => {
  const ribbons = ['sample.spherical-knotwork.v1', 'sample.spherical-truchet.v1'];
  for (const source of ['sample.spherical-noise.v1', 'sample.spherical-cells.v1', 'sample.spherical-tiling.v1', ...ribbons]) {
    const document = example();
    const chain = [
      { label: 'source', operator: source },
      { label: 'palette', operator: 'colorize.generated-palette.v4' },
    ];
    document.descriptor.chain = chain;
    document.descriptor.parameters = chain.flatMap((entry) => CATALOG.operators
      .find((operator) => operator.id === entry.operator).params
      .map((field) => declarationFromCatalogField(entry.label, field, entry.operator)));
    document.descriptor.serialization.fields = document.descriptor.parameters.map(({ id }) => id);
    for (const preset of document.preset_bank.presets)
      preset.values = Object.fromEntries(document.descriptor.parameters.map((field) => [field.id, field.default]));
    const compiled = compile(document);
    assert.equal(compiled.status, 'VALID', JSON.stringify(compiled.diagnostics));
    const restored = compile(JSON.parse(exportShaderDocumentJson(compiled.document)));
    assert.equal(restored.status, 'VALID', JSON.stringify(restored.diagnostics));
    assert.equal(restored.descriptor_digest, compiled.descriptor_digest);
    assert.deepEqual(restored.document.descriptor.chain, chain);
    if (ribbons.includes(source)) {
      for (const legacyMax of [0.25, 1]) {
        const legacy = structuredClone(document);
        const softness = legacy.descriptor.parameters.find(({ id }) => id === 'source.line-softness');
        const thickness = legacy.descriptor.parameters.find(({ id }) => id === 'source.line-thickness');
        softness.domain.minimum = 1 / 1024;
        softness.domain.maximum = legacyMax;
        softness.interpolation.kind = 'LOG_POSITIVE';
        softness.default = 0.0625;
        thickness.default = 0.125;
        legacy.preset_bank.presets[0].values[softness.id] = 0.0625;
        legacy.preset_bank.presets[0].values[thickness.id] = 0.25;
        legacy.preset_bank.presets[1].values[softness.id] = 0.25;
        legacy.preset_bank.presets[1].values[thickness.id] = 0.125;
        const migrated = compile(legacy);
        assert.equal(migrated.status, 'VALID', JSON.stringify(migrated.diagnostics));
        const field = migrated.document.descriptor.parameters.find(({ id }) => id === softness.id);
        assert.equal(field.domain.minimum, 0);
        assert.equal(field.domain.maximum, 1);
        assert.equal(field.interpolation.kind, 'LINEAR');
        assert.equal(field.default, 0.5);
        assert.deepEqual(migrated.document.preset_bank.presets.map(({ values }) => values[softness.id]), [0.25, 1]);
      }
    }
    if (source === 'sample.spherical-tiling.v1') {
      const options = { catalog: CATALOG, authoredTopology: true };
      const diagnostics = promotionDiagnostics(restored.document, options);
      assert.ok(!diagnostics.some(issue => issue.code.startsWith('UNSUPPORTED_TILING_')));
      assert.ok(promotionDiagnostics(restored.document, { catalog: CATALOG })
        .some(issue => issue.code === 'AUTHORED_TILING_TOPOLOGY'));
      const preset = restored.document.preset_bank.presets.at(-1);
      for (const solid of ['icosahedron', 'truncated-icosahedron-truncate50d-ambo-dual', 'dodecahedron-hk54-ambo-hk72']) {
        preset.values['source.solid'] = solid;
        assert.ok(!promotionDiagnostics(restored.document, options)
          .some(issue => issue.code === 'UNSUPPORTED_TILING_SOLID' || issue.code === 'NON_UNIFORM_TOPOLOGY'));
      }
      preset.values['source.solid'] = 'truncated-icosahedron-hk54-ambo-hk72';
      preset.values['source.output'] = 'faces';
      const rejected = promotionDiagnostics(restored.document, options);
      assert.ok(rejected.some(issue => issue.code === 'UNSUPPORTED_TILING_SOLID' && issue.parameter_id === 'source.solid'));
      assert.ok(rejected.some(issue => issue.code === 'UNSUPPORTED_TILING_OUTPUT' && issue.parameter_id === 'source.output'));
      for (const [previous, current] of [['borders', 'edges'], ['face-type', 'faces'], ['tile-value', 'faces']]) {
        const legacy = structuredClone(document);
        const output = legacy.descriptor.parameters.find((parameter) => parameter.id === 'source.output');
        output.domain.values = ['borders', 'face-type', 'tile-value'];
        output.default = previous;
        for (const preset of legacy.preset_bank.presets) preset.values[output.id] = previous;
        const migrated = compile(legacy);
        assert.equal(migrated.status, 'VALID', JSON.stringify(migrated.diagnostics));
        const upgraded = migrated.document.descriptor.parameters.find((parameter) => parameter.id === output.id);
        assert.deepEqual(upgraded.domain.values, ['edges', 'faces']);
        assert.equal(upgraded.default, current);
        for (const preset of migrated.document.preset_bank.presets) assert.equal(preset.values[output.id], current);
      }
    }
  }
});

test('saved Knotwork documents drop the retired Material control on import', async () => {
  const document = JSON.parse(await readFile(new URL('../patterns/knotwork.shader.json', import.meta.url), 'utf8'));
  const compiled = compile(document);
  assert.equal(compiled.status, 'VALID', JSON.stringify(compiled.diagnostics));
  const center = document.descriptor.parameters.find(({ id }) => id === 'sample.center');
  assert.equal(center.default, 'none');

  const legacy = structuredClone(document);
  const field = { id: 'material', topology: true, values: ['plain', 'silk'], default: 'plain' };
  const material = declarationFromCatalogField('sample', field, 'sample.spherical-knotwork.v1');
  legacy.descriptor.parameters.push(material);
  legacy.descriptor.serialization.fields.push(material.id);
  for (const policy of legacy.descriptor.path_policies) policy.groups?.push(material.id);
  for (const preset of legacy.preset_bank.presets) preset.values[material.id] = 'silk';

  const restored = compile(legacy);
  assert.equal(restored.status, 'VALID', JSON.stringify(restored.diagnostics));
  assert.deepEqual(restored.document, document);
});

test('legacy snapshots drop Material only from spherical ribbon sources', () => {
  const snapshot = {
    chain: [
      { instance: 'knot', operator: 'sample.spherical-knotwork.v1' },
      { instance: 'weave', operator: 'sample.spherical-truchet.v1' },
      { instance: 'other', operator: 'sample.spherical-cells.v1' },
    ],
    parameters: [
      { name: 'knot.material', value: 3 }, { name: 'weave.material', value: 4 },
      { name: 'knot.center', value: 2 }, { name: 'other.material', value: 3 },
    ],
  };
  assert.deepEqual(migrateLegacyShaderSnapshot(snapshot).parameters, snapshot.parameters.slice(2));
});

test('legacy snapshot ordinals migrate only for the Tiling output', () => {
  const snapshot = {
    chain: [{ instance: 'sample', operator: 'sample.spherical-tiling.v1' },
      { instance: 'other', operator: 'sample.spherical-cells.v1' }],
    parameters: [{ name: 'sample.output', value: 2 }, { name: 'sample.solid', value: 2 },
      { name: 'other.output', value: 2 }],
  };
  const migrated = migrateLegacyShaderSnapshot(snapshot);
  assert.deepEqual(migrated.parameters.map(({ value }) => value), [1, 2, 2]);
  assert.equal(snapshot.parameters[0].value, 2);
});

test('every promoted shader document matches its compiled effect identity', async () => {
  const manifest = JSON.parse(await readFile(
    new URL('../patterns/catalog.json', import.meta.url), 'utf8'));
  const headers = new Map();
  const identities = await loadEffectIdentities();
  for (const name of await readdir(new URL('../effects/', import.meta.url))) {
    if (!name.endsWith('.h')) continue;
    const source = await readFile(new URL(`../effects/${name}`, import.meta.url), 'utf8');
    const type = /EFFECT_IDENTITY\s*=\s*hs::effect_identities::(\w+)/u.exec(source)?.[1];
    const identity = identities.find(row => row.name === type);
    if (identity) headers.set(identity.id, source);
  }
  assert.deepEqual(Object.keys(manifest.source_documents),
    manifest.product_group.children.map((child) => child.effect_id));
  for (const [effectId, documentName] of Object.entries(manifest.source_documents)) {
    const documentSource = await readFile(
      new URL(`../patterns/${documentName}`, import.meta.url), 'utf8');
    const header = headers.get(effectId);
    assert.ok(header, `${effectId} has no promoted header`);
    const compiled = compile(parseShaderDocument(documentSource));
    assert.equal(compiled.status, 'VALID', effectId);
    assert.equal(compiled.document.effect_id, effectId);
    const child = manifest.product_group.children.find((entry) => entry.effect_id === effectId);
    assert.equal(child.display_name, compiled.document.effect_metadata.display_name, effectId);

  }
});

test('every patterns/*.shader.json compiles and is accounted for', async () => {
  const directory = new URL('../patterns/', import.meta.url);
  const documents = (await readdir(directory))
    .filter((name) => name.endsWith('.shader.json')).sort();
  const manifest = JSON.parse(await readFile(
    new URL('catalog.json', directory), 'utf8'));
  const promoted = new Set(Object.values(manifest.source_documents));
  assert.deepEqual(documents.filter((name) => !promoted.has(name)),
    ['example.shader.json', 'fishbowl.shader.json']);
  for (const name of documents) {
    const compiled = compile(parseShaderDocument(
      await readFile(new URL(name, directory), 'utf8')));
    assert.equal(compiled.status, 'VALID', name);
    if (!promoted.has(name)) assert.equal(compiled.document.effect_id, null, name);
  }
});

test('strict parsing rejects duplicate keys after NFC normalization', () => {
  assert.throws(
    () => parseShaderDocument('{"e\u0301":1,"é":2}'),
    (error) => error instanceof ShaderDocumentError && error.code === 'DUPLICATE_KEY',
  );
});

test('strict parsing diagnoses malformed JSON syntax', () => {
  const cases = [
    ['', 'INVALID_JSON'], ['{x:1}', 'INVALID_JSON'],
    ['{"x" 1}', 'INVALID_JSON'], ['{"x":1 "y":2}', 'INVALID_JSON'],
    ['[1 2]', 'INVALID_JSON'], ['[1,]', 'INVALID_JSON'],
    ['"unterminated', 'INVALID_STRING'], ['"\\q"', 'INVALID_STRING'],
    ['"line\nfeed"', 'INVALID_STRING'], ['-', 'INVALID_NUMBER'],
    ['{}{}', 'TRAILING_INPUT'], ['01', 'TRAILING_INPUT'],
    ['1e', 'TRAILING_INPUT'], ['1.', 'TRAILING_INPUT'],
  ];
  for (const [source, code] of cases) {
    assert.throws(() => parseShaderDocument(source),
      (error) => error instanceof ShaderDocumentError && error.code === code,
      source);
  }
});

test('strict parsing enforces byte, depth, BOM, and finite-number bounds', () => {
  assert.throws(() => parseShaderDocument('\ufeff{}'), /byte-order mark/u);
  assert.throws(() => parseShaderDocument('{"value":1e999}'), /finite/u);
  assert.throws(() => parseShaderDocument('[[[]]]', { depth: 1 }), /nesting limit/u);
  assert.throws(() => parseShaderDocument('{"long":"abcd"}', { bytes: 4 }), /byte limit/u);
});

test('decoded documents reject NFC-colliding metadata keys', () => {
  const document = example();
  document.study_metadata = { 'café': 'composed', 'cafe\u0301': 'decomposed' };
  for (const source of [document, JSON.stringify(document)]) {
    const compiled = compile(source);
    assert.equal(compiled.status, 'INVALID');
    assert.equal(compiled.diagnostics[0].code, 'DUPLICATE_KEY');
  }
});

test('decoded documents enforce the parser depth limit', () => {
  const document = example();
  document.effect_metadata = {};
  let nested = document.effect_metadata;
  for (let depth = 1; depth < DEFAULT_LIMITS.depth; ++depth) {
    nested.child = {};
    nested = nested.child;
  }
  assert.equal(compile(document).status, 'VALID');

  nested.child = {};
  const compiled = compile(document);
  assert.equal(compiled.status, 'INVALID');
  assert.deepEqual(compiled.diagnostics.map(({ phase, code }) => [phase, code]),
    [['parse', 'DEPTH_LIMIT']]);
});

test('strict parsing skips only RFC 8259 whitespace', () => {
  for (const gap of ['\u00a0', '\u2028', '\u3000']) {
    assert.throws(() => parseShaderDocument(`${gap}{}`), ShaderDocumentError);
    assert.throws(() => parseShaderDocument(`{}${gap}`), ShaderDocumentError);
  }
});

test('the example chain document validates against the catalog', () => {
  assert.deepEqual(validate(example()), []);
});

test('chain endpoints and enum domains retain exact diagnostics', () => {
  const cases = [
    ['ENTRY_FAMILY', '$.descriptor.chain[0]', (document) => {
      document.descriptor.chain.splice(0, 2);
    }],
    ['EXIT_FAMILY', '$.descriptor.chain[2]', (document) => {
      document.descriptor.chain.pop();
    }],
    ['EMPTY_CHAIN', '$.descriptor.chain', (document) => {
      document.descriptor.chain = [];
    }],
    ['ENUM_DOMAIN_MISMATCH', null, (document) => {
      const index = document.descriptor.parameters.findIndex((parameter) => parameter.storage === 'enum8');
      document.descriptor.parameters[index].domain.values.reverse();
      return `$.descriptor.parameters[${index}].domain.values`;
    }],
  ];
  for (const [code, path, mutate] of cases) {
    const document = example();
    const expectedPath = mutate(document) ?? path;
    const diagnostics = validate(document).filter((diagnostic) => diagnostic.code === code);
    assert.deepEqual(diagnostics.map(({ code: actualCode, path: actualPath }) =>
      [actualCode, actualPath]), [[code, expectedPath]]);
  }
});

test('a malformed catalog reports CATALOG_REQUIRED', () => {
  const cases = [];
  for (const key of [
    'arena_bytes', 'max_chain_ops', 'max_params', 'max_instance_id_length',
    'per_op_overhead_bytes',
  ]) {
    cases.push((catalog) => { delete catalog.budgets[key]; });
  }
  cases.push((catalog) => { catalog.budgets.per_param_name_bytes = -1; });
  cases.push((catalog) => { catalog.operators[0] = null; });
  cases.push((catalog) => { delete catalog.operators[0].id; });
  cases.push((catalog) => { delete catalog.operators[0].params; });
  cases.push((catalog) => {
    catalog.operators[0].blocks.param.size = Number.NaN;
  });
  for (const mutate of cases) {
    const catalog = structuredClone(CATALOG);
    mutate(catalog);
    const compiled = compile(example(), { catalog });
    assert.equal(compiled.status, 'INVALID');
    assert.equal(compiled.diagnostics[0].code, 'CATALOG_REQUIRED');
  }
});

test('scalar parameter bindings match catalog domains and curves', () => {
  const domain = example();
  domain.descriptor.parameters[0].domain.maximum = 7;
  assert.deepEqual(validate(domain).map((diagnostic) => diagnostic.code),
    ['SCALAR_DOMAIN_MISMATCH']);

  const curve = example();
  curve.descriptor.parameters[0].interpolation = { kind: 'LINEAR' };
  assert.deepEqual(validate(curve).map((diagnostic) => diagnostic.code),
    ['SCALAR_DOMAIN_MISMATCH']);

  const inertPeriod = example();
  inertPeriod.descriptor.parameters[2].interpolation.period = 1;
  assert.equal(validate(inertPeriod)[0].code, 'UNKNOWN_FIELD');
});

test('a value pinned to a catalog bound that is not float32-exact validates', () => {
  const document = example();
  // The catalog's own spelling of the bound; binary32 rounds 0.05 up past itself.
  const parameter = {
    id: 'camera.spin-speed',
    classification: 'preset',
    storage: 'binary32',
    unit: 'ratio',
    domain: { minimum: 0, maximum: 0.05 },
    interpolation: { kind: 'LINEAR' },
    default: 0.05,
  };
  document.descriptor.parameters.push(parameter);
  document.descriptor.serialization.fields.push(parameter.id);
  for (const preset of document.preset_bank.presets) preset.values[parameter.id] = 0.05;
  assert.deepEqual(validate(document), []);
});

test('a snap-curve catalog field is authorable', () => {
  const document = example();
  document.descriptor.chain.splice(3, 0,
    { label: 'bands', operator: 'field.transfer.smooth-bands.v2' });
  const parameter = {
    id: 'bands.band-count',
    classification: 'preset',
    storage: 'binary32',
    unit: 'ratio',
    domain: { minimum: 1, maximum: 32 },
    interpolation: { kind: 'SNAP' },
    default: 4,
  };
  document.descriptor.parameters.push(parameter);
  document.descriptor.serialization.fields.push(parameter.id);
  for (const preset of document.preset_bank.presets) preset.values[parameter.id] = 4;
  assert.deepEqual(validate(document), []);

  assert.equal(interpolateValue(parameter, 4, 9, 0), 4);
  assert.equal(interpolateValue(parameter, 4, 9, 0.99), 4);
  assert.equal(interpolateValue(parameter, 4, 9, 1), 9);
});

test('preset dwell names every preset with a positive duration', () => {
  const diagnose = (dwell) => {
    const document = example();
    document.preset_bank.choreography.dwell = dwell;
    return validate(document).map((diagnostic) => diagnostic.code);
  };
  assert.deepEqual(diagnose({ calm: 600 }), ['INVALID_DWELL']);
  assert.deepEqual(diagnose({ calm: 600, fast: 0 }), ['INVALID_DWELL']);
  assert.deepEqual(diagnose({ calm: 600, fast: 600, ghost: 600 }), ['INVALID_DWELL']);
});

test('tick counts stop at the engine 16-bit frame counter', () => {
  const diagnose = (duration, dwell) => {
    const document = example();
    document.preset_bank.edges[0].duration = duration;
    document.preset_bank.choreography.dwell.calm = dwell;
    return validate(document).map((diagnostic) => diagnostic.code);
  };
  assert.deepEqual(diagnose(65535, 65535), []);
  assert.deepEqual(diagnose(65536, 600), ['INVALID_DURATION']);
  assert.deepEqual(diagnose(120, 65536), ['INVALID_DWELL']);
  assert.deepEqual(diagnose(1e30, 1e30), ['INVALID_DURATION', 'INVALID_DWELL']);
});

test('unknown semantic fields are reported', () => {
  const document = example();
  document.descriptor.chain[0].surprise = true;
  assert.deepEqual(validate(document).map(({ code, path }) => [code, path]),
    [['UNKNOWN_FIELD', '$.descriptor.chain[0].surprise']]);
});

// A "__proto__" key has to land in the object: run through the prototype setter
// it leaves no unknown field to report and no bytes in the canonical form, so
// two different sources take one identity.
test('a __proto__ key is an ordinary field, not a prototype write', () => {
  const bare = parseShaderDocument('{"__proto__":{"schema_version":2}}');
  assert.deepEqual(Object.keys(bare), ['__proto__']);
  assert.equal('schema_version' in bare, false);

  const poisoned = compile(EXAMPLE.replace('"descriptor": {', '"descriptor": {"__proto__": {},'));
  assert.equal(poisoned.status, 'INVALID');
  assert.deepEqual(poisoned.diagnostics.map((entry) => [entry.code, entry.path]),
    [['UNKNOWN_FIELD', '$.descriptor.__proto__']]);

  // Metadata takes any key, so this document is accepted, and must stay distinct.
  const carried = compile(EXAMPLE.replace('"study_metadata": {', '"study_metadata": {"__proto__": 1,'));
  assert.equal(carried.status, 'VALID');
  assert.ok(exportShaderDocumentJson(carried.document).includes('"__proto__": 1'));
  assert.notEqual(exportShaderDocumentJson(carried.document),
    exportShaderDocumentJson(compile(EXAMPLE).document));
});

// The semantic phase collects and continues: the unknown operator and every
// parameter orphaned by it come back in one report.
test('an unknown operator and its orphaned parameters report together', () => {
  const document = example();
  document.descriptor.chain[2].operator = 'sample.future.v2';
  const diagnostics = validate(document);
  const codes = new Set(diagnostics.map((diagnostic) => diagnostic.code));
  assert.ok(codes.has('UNKNOWN_OPERATOR'));
  assert.ok(codes.has('UNBOUND_PARAMETER'));
  assert.equal(compile(document).status, 'INVALID');
});

test('malformed chain entries do not suppress later diagnostics', () => {
  const document = example();
  document.descriptor.chain[0] = null;
  document.descriptor.chain[3].extra = true;
  document.descriptor.serialization.schema_version = 0;
  document.preset_bank.edges[0].easing = 'NOPE';
  const expected = [
    ['schema', 'EXPECTED_OBJECT', '$.descriptor.chain[0]'],
    ['schema', 'UNKNOWN_FIELD', '$.descriptor.chain[3].extra'],
    ['semantic', 'INVALID_SERIALIZATION_VERSION',
      '$.descriptor.serialization.schema_version'],
    ['semantic', 'UNKNOWN_EASING', '$.preset_bank.edges[0].easing'],
  ];
  const diagnostics = validate(document);
  assert.deepEqual(diagnostics.map(({ phase, code, path }) => [phase, code, path]),
    expected);
  const compiled = compile(document);
  assert.equal(compiled.status, 'INVALID');
  assert.deepEqual(compiled.diagnostics.map(({ phase, code, path }) =>
    [phase, code, path]), expected);
});

test('chain carrier legality distinguishes order from mismatch', () => {
  const document = example();
  const chain = document.descriptor.chain;
  [chain[1], chain[2]] = [chain[2], chain[1]];
  const codes = new Set(validate(document).map((diagnostic) => diagnostic.code));
  assert.ok(codes.has('FAMILY_ORDER'));
  assert.ok(codes.has('CARRIER_MISMATCH'));
});

test('legacy preset names disappear on import and export without changing preset identity', () => {
  const document = example();
  const baseline = compile(document);
  const preset = document.preset_bank.presets[0];
  preset.display_name = 'Legacy';
  assert.ok(validate(document).some(({code, path}) =>
    code === 'UNKNOWN_FIELD' && path === '$.preset_bank.presets[0].display_name'));
  const imported = compile(document);
  assert.equal(imported.status, 'VALID');
  assert.deepEqual(imported.document, example());
  assert.equal(imported.preset_bank_digest, baseline.preset_bank_digest);
  assert.equal(exportShaderDocumentJson(document), exportShaderDocumentJson(example()));
  assert.equal(preset.display_name, 'Legacy');
  preset.display_name = 7;
  assert.equal(compile(document).status, 'INVALID');
});

test('a preset description must be a string when present', () => {
  const document = example();
  document.preset_bank.presets[0].description = 7;
  assert.ok(validate(document).some(({code}) => code === 'INVALID_PRESET_TEXT'));
  delete document.preset_bank.presets[0].description;
  assert.equal(compile(document).status, 'VALID');
});

test('the descriptor digest survives reordering but not a label rename', () => {
  const baseline = compile(example());
  assert.equal(baseline.status, 'VALID');
  const shuffled = example();
  shuffled.descriptor.parameters.reverse();
  shuffled.preset_bank.presets.reverse();
  shuffled.preset_bank.edges.reverse();
  const compiled = compile(shuffled);
  assert.equal(compiled.status, 'VALID');
  assert.equal(compiled.descriptor_digest, baseline.descriptor_digest);
  assert.equal(compiled.preset_bank_digest, baseline.preset_bank_digest);

  // The chain labels and their order are digest-bearing: renaming an instance
  // no parameter binds is still a different descriptor.
  const renamed = example();
  renamed.descriptor.chain[0].label = 'rig';
  const recompiled = compile(renamed);
  assert.equal(recompiled.status, 'VALID');
  assert.notEqual(recompiled.descriptor_digest, baseline.descriptor_digest);
});

test('a duplicate-operator chain digests by position, not by operator set', () => {
  const baseline = compile(duplicateOperator());
  assert.equal(baseline.status, 'VALID');
  const operators = baseline.document.descriptor.chain
    .map((entry) => entry.operator);
  assert.equal(new Set(operators).size, operators.length - 1,
    'the fixture must repeat exactly one operator id');

  const shuffled = duplicateOperator();
  shuffled.descriptor.parameters.reverse();
  shuffled.descriptor.serialization.fields.reverse();
  shuffled.preset_bank.presets.reverse();
  shuffled.preset_bank.edges.reverse();
  const reordered = compile(shuffled);
  assert.equal(reordered.status, 'VALID');
  assert.equal(reordered.descriptor_digest, baseline.descriptor_digest);
  assert.equal(reordered.preset_bank_digest, baseline.preset_bank_digest);

  const swapped = duplicateOperator();
  const chain = swapped.descriptor.chain;
  [chain[0], chain[1]] = [chain[1], chain[0]];
  const restaged = compile(swapped);
  assert.equal(restaged.status, 'VALID');
  assert.notEqual(restaged.descriptor_digest, baseline.descriptor_digest);
});

test('serialization fields name every parameter once and do not order the digest', () => {
  const baseline = compile(example());
  assert.equal(baseline.status, 'VALID');
  const reversed = example();
  reversed.descriptor.serialization.fields.reverse();
  assert.equal(compile(reversed).descriptor_digest, baseline.descriptor_digest,
    'field order is a spelling, not an identity');

  const codes = (mutate) => {
    const document = example();
    mutate(document.descriptor.serialization.fields);
    return validate(document).map((diagnostic) => diagnostic.code);
  };
  assert.deepEqual(codes((fields) => fields.splice(0)), ['INVALID_SERIALIZATION_FIELDS']);
  assert.deepEqual(codes((fields) => fields.pop()), ['INVALID_SERIALIZATION_FIELDS']);
  assert.deepEqual(codes((fields) => { fields[1] = fields[0]; }),
    ['INVALID_SERIALIZATION_FIELDS'], 'a duplicate hides a missing parameter');
  assert.deepEqual(codes((fields) => fields.push('sample.ghost-field')),
    ['INVALID_SERIALIZATION_FIELDS']);
});

// A parameter the shape pass rejected is dropped before later passes read its
// fields.
test('a malformed parameter reports diagnostics instead of a raw TypeError', () => {
  const diagnose = (mutate) => {
    const document = example();
    document.descriptor.path_policies[0] = {
      id: 'parallel', kind: 'STAGGERED_ORDERED',
      groups: ['sample.pattern-freq', 'project.central-meridian',
        'sample.weight-mode', 'sample.coverage-mode'],
    };
    mutate(document.descriptor.parameters);
    const diagnostics = validate(document);
    assert.equal(compile(document).status, 'INVALID');
    return diagnostics.map((diagnostic) => diagnostic.code);
  };
  for (const [mutate, shape] of [
    [(parameters) => { parameters[0] = 'not-a-parameter'; }, 'EXPECTED_OBJECT'],
    [(parameters) => { delete parameters[0].interpolation; }, 'MISSING_FIELD'],
    [(parameters) => { delete parameters[0].domain; }, 'MISSING_FIELD'],
    [(parameters) => { parameters[0].interpolation.group = 42; }, 'INVALID_ID'],
  ]) {
    const codes = diagnose(mutate);
    assert.equal(codes[0], shape);
    assert.ok(codes.includes('INVALID_PATH_GROUP'),
      'the staggered path pass must report the orphaned group');
    assert.ok(codes.includes('INVALID_SERIALIZATION_FIELDS'));
    assert.ok(codes.includes('UNKNOWN_PRESET_VALUE'));
  }
});

test('preset values and document metadata do not enter semantic identity', () => {
  const first = example();
  const second = example();
  second.document_id = 'another-study';
  second.study_metadata.notes = 'different';
  second.preset_bank.presets[0].values['sample.pattern-freq'] = 2;
  second.preset_bank.presets[1].values['sample.coverage-mode'] = 'weight';
  assert.equal(compile(first).descriptor_digest, compile(second).descriptor_digest);
  assert.notEqual(compile(first).preset_bank_digest, compile(second).preset_bank_digest);
});

test('preset-bank identity ignores record declaration order but preserves generated order', () => {
  const first = example();
  const second = example();
  second.preset_bank.presets.reverse();
  second.preset_bank.edges.reverse();
  assert.equal(stableStringify(canonicalPresetBank(first)),
    stableStringify(canonicalPresetBank(second)));
  second.preset_bank.choreography.generated_order.reverse();
  assert.notEqual(stableStringify(canonicalPresetBank(first)),
    stableStringify(canonicalPresetBank(second)));
});

test('stableStringify keeps members whose keys are not already NFC', () => {
  const decomposed = 'café';
  const composed = 'café';
  assert.equal(stableStringify({ meta: { [decomposed]: 'v' } }),
    `{"meta":{"${composed}":"v"}}`);
  assert.equal(stableStringify({ [decomposed]: 1 }),
    stableStringify({ [composed]: 1 }));
});

test('stableStringify orders integer-like keys by code point', () => {
  assert.equal(stableStringify({ b: 1, 10: 2, a: 3, 2: 4 }), '{"10":2,"2":4,"a":3,"b":1}');
  assert.equal(stableStringify({ a: [undefined, NaN, { 1: 'x', 0: 'y' }], b: undefined }),
    '{"a":[null,null,{"0":"y","1":"x"}]}');
});

test('document imports reject every unsupported schema version', () => {
  for (const version of [0, 1, 3, '2', null]) {
    const document = example();
    document.schema_version = version;
    const compiled = compile(document);
    assert.equal(compiled.status, 'INVALID');
    assert.deepEqual(compiled.diagnostics.map(({ code, path }) => ({ code, path })), [
      { code: 'UNSUPPORTED_DOCUMENT_SCHEMA', path: '$.schema_version' },
    ]);
  }
});

test('groups on a non-staggered path policy is an unknown field', () => {
  for (const groups of [[], ['sample.pattern-freq'], 'not-an-array']) {
    const document = example();
    document.descriptor.path_policies[0].groups = groups;
    const [diagnostic] = validate(document);
    assert.equal(diagnostic.code, 'UNKNOWN_FIELD');
    assert.equal(diagnostic.path, '$.descriptor.path_policies[0].groups');
  }
});

test('export classification compares canonical descriptors after the digest', () => {
  const compiled = compile(example());
  const registry = { effects: [{
    effect_id: 'kaleidoscope-melt',
    descriptor_digest: compiled.descriptor_digest,
    descriptor: compiled.descriptor,
    capability_profiles: ['wasm-authoring'],
  }] };
  assert.deepEqual(classifyExport(compiled, registry, 'wasm-authoring'),
    { kind: 'ADD_PRESET_CANDIDATE', effect_id: 'kaleidoscope-melt' });

  // A non-canonical spelling of the same program is not a new effect.
  const reordered = structuredClone(compiled.descriptor);
  reordered.parameters.reverse();
  reordered.serialization.fields.reverse();
  assert.notEqual(stableStringify(reordered), stableStringify(compiled.descriptor));
  registry.effects[0].descriptor = reordered;
  assert.deepEqual(classifyExport(compiled, registry, 'wasm-authoring'),
    { kind: 'ADD_PRESET_CANDIDATE', effect_id: 'kaleidoscope-melt' });

  registry.effects[0].descriptor = { ...compiled.descriptor, serialization: { schema_version: 2, fields: [] } };
  assert.equal(classifyExport(compiled, registry, 'wasm-authoring').kind, 'CREATE_EFFECT_CANDIDATE');
});

test('a malformed registry reports a phase, code and path', () => {
  const compiled = compile(example());
  const entry = () => ({
    effect_id: 'kaleidoscope-melt',
    descriptor_digest: compiled.descriptor_digest,
    descriptor: compiled.descriptor,
    capability_profiles: ['wasm-authoring'],
  });
  const refuses = (registry, code, path) => assert.throws(
    () => classifyExport(compiled, registry, 'wasm-authoring'),
    (error) => error instanceof ShaderDocumentError && error.phase === 'schema' &&
      error.code === code && error.path === path,
  );
  for (const descriptor of [
    { parameters: [] },
    { ...compiled.descriptor, parameters: [{ id: 'missing-domain' }] },
  ]) {
    assert.equal(classifyExport(compiled, { effects: [{ ...entry(), descriptor }] },
      'wasm-authoring').kind, 'CREATE_EFFECT_CANDIDATE');
  }
  refuses(null, 'EXPECTED_OBJECT', 'registry');
  refuses({}, 'EXPECTED_ARRAY', 'registry.effects');
  refuses({ effects: [null] }, 'EXPECTED_OBJECT', 'registry.effects[0]');
  refuses({ effects: [{ ...entry(), effect_id: 7 }] },
    'INVALID_EFFECT_ID', 'registry.effects[0].effect_id');
  refuses({ effects: [{ ...entry(), descriptor: undefined }] },
    'EXPECTED_OBJECT', 'registry.effects[0].descriptor');
  refuses({ effects: [{ ...entry(), descriptor: {} }] },
    'EXPECTED_ARRAY', 'registry.effects[0].descriptor.parameters');
  refuses({ effects: [{ ...entry(), capability_profiles: 'wasm-authoring' }] },
    'EXPECTED_ARRAY', 'registry.effects[0].capability_profiles');
});

test('known but target-unavailable effects remain distinguishable', () => {
  const compiled = compile(example());
  const result = classifyExport(compiled, { effects: [{
    effect_id: 'kaleidoscope-melt', descriptor_digest: compiled.descriptor_digest,
    descriptor: compiled.descriptor, capability_profiles: ['wasm-authoring'],
  }] }, 'teensy-shipping');
  assert.equal(result.kind, 'REJECTED');
  assert.equal(result.effect_id, 'kaleidoscope-melt');
  assert.equal(result.diagnostics[0].code, 'KNOWN_UNAVAILABLE');
});

test('linear and log interpolation preserve exact stored endpoints', () => {
  const linear = example().descriptor.parameters
    .find((parameter) => parameter.id === 'sample.pattern-freq');
  assert.equal(interpolateValue(linear, 1, 4, -1), Math.fround(1));
  assert.equal(interpolateValue(linear, 1, 4, 2), Math.fround(4));
  const log = structuredClone(linear);
  log.interpolation = { kind: 'LOG_POSITIVE' };
  assert.equal(interpolateValue(log, 1, 4, 0.5), Math.fround(2));
});

test('enum parameters hold unless their catalog field blends', () => {
  const mapping = example().descriptor.parameters
    .find((parameter) => parameter.id === 'sample.coverage-mode');
  assert.equal(interpolateValue(mapping, 'none', 'weight', 0.25), 'none');
  assert.deepEqual(interpolateValue(mapping, 'none', 'weight', 0.25, true),
    { from: 'none', to: 'weight', mix: Math.fround(0.25) });
  assert.equal(interpolateValue(mapping, 'none', 'weight', 0), 'none');
  assert.equal(interpolateValue(mapping, 'none', 'weight', 1), 'weight');
  assert.equal(interpolateValue(mapping, 'edge-fade', 'edge-fade', 0.5, true), 'edge-fade');
});

const planarTransitionFixture = () => {
  const document = example();
  const operator = {
    id: 'sample.planar.v1',
    params: [
      { id: 'source', topology: true, blend: true, values: ['grid', 'spiral'], default: 'grid' },
      { id: 'grid-pattern-freq', name: 'Pattern Freq', min: 0.01, max: 64, default: 1,
        curve: 'lerp', sources: ['grid'] },
      { id: 'spiral-arms', min: 0, max: 12, default: 3, curve: 'snap', sources: ['spiral'] },
      { id: 'spiral-coordinate-system', topology: true, values: ['plane', 'equirectangular'],
        default: 'plane', sources: ['spiral'] },
      { id: 'spiral-center-polar', min: 0, max: Math.PI, default: 0,
        curve: 'lerp', sources: ['spiral'],
        gated_by: { field: 'spiral-coordinate-system', values: ['equirectangular'] } },
      { id: 'coverage-mode', topology: true, values: ['none', 'weight'], default: 'none' },
    ],
  };
  document.descriptor.chain.find(slot => slot.label === 'sample').operator = operator.id;
  document.descriptor.parameters = operator.params.map(field =>
    declarationFromCatalogField('sample', field, operator.id));
  const [from, to] = document.preset_bank.presets;
  from.values = {
    'sample.source': 'grid', 'sample.grid-pattern-freq': 2,
    'sample.spiral-arms': 1, 'sample.spiral-coordinate-system': 'plane',
    'sample.spiral-center-polar': 0.5, 'sample.coverage-mode': 'none',
  };
  to.values = {
    'sample.source': 'spiral', 'sample.grid-pattern-freq': 10,
    'sample.spiral-arms': 7, 'sample.spiral-coordinate-system': 'equirectangular',
    'sample.spiral-center-polar': 2.5, 'sample.coverage-mode': 'weight',
  };
  const edge = document.preset_bank.edges.find(edge => edge.from === from.preset_id);
  edge.easing = 'LINEAR';
  return { document, catalog: { operators: [operator] }, from, to, edge };
};

test('fixed tessellation morphs endpoint fields only when its policy opts in', () => {
  const { document, from, to, edge } = planarTransitionFixture();
  const { descriptor, preset_bank: bank } = document;
  const operator = {
    id: 'sample.tessellation.v3', input: 'plane', output: 'field',
    params: [
      { id: 'kind', topology: true, values: ['hexagonal'], default: 'hexagonal' },
      { id: 'cell-scale', min: 0.125, max: 8, default: 1, curve: 'log-positive' },
      { id: 'cell-softness', min: 0.001, max: 1, default: 0.05, curve: 'log-positive' },
      { id: 'edge-width', min: 0, max: 16, default: 0.1, curve: 'lerp' },
    ],
  };
  const catalog = { operators: [operator] };
  const slot = descriptor.chain.find(slot => slot.label === 'sample');
  slot.operator = operator.id;
  descriptor.parameters = operator.params.map(field =>
    declarationFromCatalogField('sample', field, operator.id));
  from.values = { 'sample.kind': 'hexagonal', 'sample.cell-scale': 2,
    'sample.cell-softness': 0.125, 'sample.edge-width': 1 };
  to.values = { 'sample.kind': 'hexagonal', 'sample.cell-scale': 8,
    'sample.cell-softness': 0.5, 'sample.edge-width': 3 };
  const frame = edge.duration / 2;
  const evaluate = value => evaluateTransition(descriptor, bank, from.preset_id, to.preset_id, value, catalog);
  assert.equal(evaluate(frame).sourceMorph, undefined);
  slot.source_morph = true;
  const middle = evaluate(frame);
  assert.equal(middle.values['sample.cell-scale'], 4);
  assert.equal(middle.values['sample.cell-softness'], 0.25);
  assert.deepEqual(middle.sourceMorph, { instance: 'sample', from: from.values, to: to.values,
    evaluation: frame, duration: edge.duration, easing: edge.easing });
  assert.equal(evaluate(edge.duration).sourceMorph.evaluation, edge.duration);
  to.values['sample.cell-scale'] = from.values['sample.cell-scale'];
  to.values['sample.cell-softness'] = from.values['sample.cell-softness'];
  assert.equal(evaluate(frame).sourceMorph, undefined);
});

test('RiverStones preview blends the first modulation source in both directions', async () => {
  const { descriptor, preset_bank: bank } = JSON.parse(await readFile(
    new URL('../patterns/river_stones.shader.json', import.meta.url), 'utf8'));
  for (const edge of bank.edges) {
    const from = bank.presets.find(row => row.preset_id === edge.from);
    const to = bank.presets.find(row => row.preset_id === edge.to);
    for (const frame of [0, edge.duration / 2, edge.duration]) {
      const sample = evaluateTransition(descriptor, bank, edge.from, edge.to, frame, CATALOG);
      assert.ok(sample.sourceMorph);
      assert.equal(sample.modulationMorphs.length, 1);
      const [layer] = sample.modulationMorphs;
      assert.equal(layer.instance, 'modulate');
      assert.equal(layer.mix, sample.eased_progress);
      const pathRow = from.values['modulate.modulation-source'] === 'displacement' ? from : to;
      const gateRow = frame === 0 ? from : frame === edge.duration ? to : pathRow;
      assert.equal(sample.values['warp.path-length'], gateRow.values['warp.path-length']);
      for (const id of ['modulate.modulation-source', 'modulate.modulation-amount', 'modulate.pattern-speed']) {
        assert.equal(layer.from[id], from.values[id]);
        assert.equal(layer.to[id], to.values[id]);
      }
    }
  }
});

test('preview blends directional sine and displacement in both directions', async () => {
  const { descriptor, preset_bank: bank } = JSON.parse(await readFile(
    new URL('../patterns/river_stones.shader.json', import.meta.url), 'utf8'));
  const sine = bank.presets.find(row => row.values['modulate.modulation-source'] === 'noise');
  sine.values['modulate.modulation-source'] = 'directional-sine';
  for (const { from, to, duration } of bank.edges) {
    const evaluate = () => evaluateTransition(descriptor, bank, from, to, duration / 2, CATALOG);
    const [morph] = evaluate().modulationMorphs;
    assert.equal(morph.instance, 'modulate');
    assert.equal(morph.from['modulate.modulation-source'],
      from === sine.preset_id ? 'directional-sine' : 'displacement');
    assert.equal(morph.to['modulate.modulation-source'],
      to === sine.preset_id ? 'directional-sine' : 'displacement');
    sine.values['modulate.modulation-evaluation'] = 'baked-cube';
    assert.equal(evaluate().modulationMorphs, undefined);
    sine.values['modulate.modulation-evaluation'] = 'direct';
  }
});

test('RiverStones preview carries both actual palette selections through a preset edge', async () => {
  const { descriptor, preset_bank: bank } = JSON.parse(await readFile(
    new URL('../patterns/river_stones.shader.json', import.meta.url), 'utf8'));
  const custom = bank.presets[0].values;
  const edge = bank.edges.find(candidate => candidate.from === bank.presets[0].preset_id);
  const evaluate = frame => evaluateTransition(descriptor, bank, edge.from, edge.to, frame, CATALOG);
  const middle = edge.duration / 2;
  custom['colorize.gradient-start-r'] = .25;
  assert.equal(evaluate(middle).paletteMorph, undefined);
  custom['colorize.palette-name'] = 'rich-sunset';
  for (const frame of [0, 1, middle, edge.duration - 1, edge.duration]) {
    const result = evaluate(frame);
    const { instance, from, to, mix } = result.paletteMorph;
    assert.equal(instance, 'colorize');
    assert.equal(from['colorize.palette-name'], 'rich-sunset');
    assert.equal(to['colorize.palette-name'], bank.presets[1].values['colorize.palette-name']);
    assert.equal(mix, result.eased_progress);
    assert.ok(result.sourceMorph && result.modulationMorphs.length);
  }
  custom['colorize.palette-type'] = 'gradient';
  const { from, to } = evaluate(middle).paletteMorph;
  assert.equal(from['colorize.palette-type'], 'gradient');
  assert.equal(from['colorize.gradient-start-r'], .25);
  assert.equal(to['colorize.palette-type'], 'procedural');
});

test('palette preview crossfades selectors and interpolates recipe controls', async () => {
  const { descriptor, preset_bank: bank } = JSON.parse(await readFile(
    new URL('../patterns/river_stones.shader.json', import.meta.url), 'utf8'));
  const edge = bank.edges[0];
  const from = bank.presets.find(row => row.preset_id === edge.from).values;
  const to = bank.presets.find(row => row.preset_id === edge.to).values;
  const evaluate = () => evaluateTransition(
    descriptor, bank, edge.from, edge.to, edge.duration / 2, CATALOG);
  for (const [type, field] of [
    ['generated', 'palette-hue'], ['gradient', 'gradient-start-r'],
    ['mutating', 'palette-mutation'], ['cycling-generated', 'palette-chroma'],
  ]) {
    from['colorize.palette-type'] = to['colorize.palette-type'] = type;
    const id = 'colorize.' + field;
    from[id] = 0.125;
    to[id] = 0.375;
    const { values, paletteMorph } = evaluate();
    assert.equal(paletteMorph, undefined);
    assert.equal(values[id], 0.25);
  }
  const colorize = CATALOG.operators.find(op => op.id === 'colorize.generated-palette.v4');
  const speedField = colorize.params.find(param => param.id === 'palette-cycle-speed');
  const speedDecl = declarationFromCatalogField('colorize', speedField, colorize.id);
  assert.equal(speedDecl.unit, 'ratio');
  const withCycleSpeed = {
    ...descriptor,
    parameters: [...descriptor.parameters, speedDecl],
  };
  from['colorize.palette-type'] = to['colorize.palette-type'] = 'cycling-generated';
  from['colorize.palette-cycle-speed'] = 0.125;
  to['colorize.palette-cycle-speed'] = 0.375;
  const sameCycling = evaluateTransition(
    withCycleSpeed, bank, edge.from, edge.to, edge.duration / 2, CATALOG);
  assert.equal(sameCycling.paletteMorph, undefined);
  assert.equal(sameCycling.values['colorize.palette-cycle-speed'], 0.25);
  from['colorize.palette-mode'] = 'triadic';
  to['colorize.palette-mode'] = 'analogous';
  from['colorize.palette-cycle-speed'] = 3.5;
  to['colorize.palette-type'] = 'procedural';
  const crossFamily = evaluateTransition(
    withCycleSpeed, bank, edge.from, edge.to, edge.duration / 2, CATALOG);
  assert.equal(crossFamily.paletteMorph.from['colorize.palette-cycle-speed'], 3.5);
  to['colorize.palette-type'] = 'cycling-generated';
  const { paletteMorph } = evaluate();
  assert.equal(paletteMorph.mix, 0.5);
  assert.equal(paletteMorph.from['colorize.palette-mode'], 'triadic');
  assert.equal(paletteMorph.to['colorize.palette-mode'], 'analogous');
  to['colorize.palette-mode'] = 'journey';
  const journey = evaluate().paletteMorph;
  assert.equal(journey.to['colorize.palette-mode'], 'journey');
  assert.equal(journey.to['colorize.palette-diversity'], 1);
  assert.equal(journey.to['colorize.palette-contrast'], 0.75);
});

test('Journey controls interpolate within the mode and follow the cycling endpoint across modes', async () => {
  const { descriptor, preset_bank: bank } = JSON.parse(await readFile(
    new URL('../patterns/knotwork.shader.json', import.meta.url), 'utf8'));
  const edge = bank.edges.find(row => row.from === 'woven-snub-gothic');
  edge.segue = 'LERP';
  const from = bank.presets.find(row => row.preset_id === edge.from).values;
  const to = bank.presets.find(row => row.preset_id === edge.to).values;
  const evaluate = () => evaluateTransition(
    descriptor, bank, edge.from, edge.to, edge.duration / 2, CATALOG);
  from['colorize.palette-diversity'] = 0.25;
  to['colorize.palette-diversity'] = 0.75;
  from['colorize.palette-contrast'] = 0.5;
  to['colorize.palette-contrast'] = 1;
  to['colorize.palette-mode'] = 'complementary';
  const { paletteMorph } = evaluate();
  assert.equal(paletteMorph.from['colorize.palette-diversity'], 0.25);
  assert.equal(paletteMorph.from['colorize.palette-contrast'], 0.5);
  to['colorize.palette-mode'] = 'journey';
  const { values, paletteMorph: sameMode } = evaluate();
  assert.equal(sameMode, undefined);
  assert.equal(values['colorize.palette-diversity'], 0.5);
  assert.equal(values['colorize.palette-contrast'], 0.75);
});

test('fixed grid keeps interpolating its preview parameters', () => {
  const { descriptor, preset_bank: bank } = example();
  const edge = bank.edges.find(({ from, to }) => from === 'calm' && to === 'fast');
  const { values, sourceMorph } =
    evaluateTransition(descriptor, bank, edge.from, edge.to, edge.duration / 2, CATALOG);
  assert.ok(values['sample.pattern-freq'] > 1 && values['sample.pattern-freq'] < 4);
  assert.equal(sourceMorph, undefined);
});

test('planar morphs hold fields at their live endpoint and interpolate shared fields', () => {
  const { document, catalog, from, to, edge } = planarTransitionFixture();
  const { descriptor, preset_bank: bank } = document;
  const sample = frame => evaluateTransition(descriptor, bank, from.preset_id, to.preset_id, frame, catalog).values;
  assert.deepEqual(sample(0), from.values);
  assert.deepEqual(sample(edge.duration / 2), {
    'sample.source': { from: 'grid', to: 'spiral', mix: 0.5 }, 'sample.grid-pattern-freq': 2,
    'sample.spiral-arms': 7, 'sample.spiral-coordinate-system': 'equirectangular',
    'sample.spiral-center-polar': 2.5, 'sample.coverage-mode': 'none',
  });
  assert.deepEqual(sample(edge.duration), to.values);

  to.values['sample.source'] = 'grid';
  assert.equal(sample(edge.duration / 2)['sample.source'], 'grid');
  assert.equal(sample(edge.duration / 2)['sample.grid-pattern-freq'], 6);
  assert.equal(descriptor.parameters.find(({ id }) => id === 'sample.spiral-center-polar').unit, 'radian');
  assert.deepEqual(promotedControlNames('sample.grid-pattern-freq', descriptor, catalog),
    ['source_grid.Pattern Freq', 'source_grid.pattern-freq']);
  assert.deepEqual(promotedControlNames('sample.source', descriptor, catalog), []);
});

test('tessellation morphs hold fill-specific fields and interpolate shared scale', () => {
  const { document, catalog, from, to, edge } = planarTransitionFixture();
  const { descriptor, preset_bank: bank } = document;
  const [operator] = catalog.operators;
  const cells = 'tessellation-square-cells';
  const edges = 'tessellation-square-edges';
  const source = operator.params.find(field => field.id === 'source');
  source.values.push(cells, edges);
  descriptor.parameters.find(parameter => parameter.id === 'sample.source').domain.values.push(cells, edges);
  const add = (id, fromValue, toValue, gate) => {
    const field = { id, min: 0, max: 16, default: 1, curve: 'lerp', sources: [cells, edges],
      ...(gate ? { gated_by: { field: 'source', values: [gate] } } : {}) };
    operator.params.push(field);
    descriptor.parameters.push(declarationFromCatalogField('sample', field, operator.id));
    from.values[`sample.${id}`] = fromValue;
    to.values[`sample.${id}`] = toValue;
  };
  from.values['sample.source'] = cells;
  to.values['sample.source'] = edges;
  add('tessellation-cell-radius', 0.75, 0.25, cells);
  add('tessellation-line-thickness', 0.125, 0.5, edges);
  add('tessellation-cell-scale', 2, 6);
  const { values } = evaluateTransition(descriptor, bank, from.preset_id, to.preset_id, edge.duration / 2, catalog);
  assert.equal(values['sample.tessellation-cell-radius'], 0.75);
  assert.equal(values['sample.tessellation-line-thickness'], 0.5);
  assert.equal(values['sample.tessellation-cell-scale'], 4);
});

test('mapping-gap catalog declaration spans [0, 8] linearly with default 0', () => {
  const operator = CATALOG.operators.find(entry => entry.id === 'colorize.generated-palette.v4');
  const field = operator.params.find(entry => entry.id === 'mapping-gap');
  assert.ok(field);
  const declaration = declarationFromCatalogField('colorize', field, operator.id);
  assert.equal(declaration.id, 'colorize.mapping-gap');
  assert.equal(declaration.default, 0);
  assert.deepEqual(declaration.domain, { minimum: 0, maximum: 8 });
  assert.deepEqual(declaration.interpolation, { kind: 'LINEAR' });
  assert.equal(declaration.unit, 'ratio');
  const mode = operator.params.find(entry => entry.id === 'mapping-gap-mode');
  assert.deepEqual(mode?.values, ['fit', 'mask']);
  assert.equal(mode?.default, 'fit');
  const profile = operator.params.find(entry => entry.id === 'mapping-gap-profile');
  assert.deepEqual(profile?.values, ['symmetric', 'comet', 'pulse']);
  assert.equal(profile?.default, 'symmetric');
  const freq = operator.params.find(entry => entry.id === 'mapping-frequency');
  assert.equal(freq?.min, 0.125);
  assert.equal(freq?.max, 32);
});

test('legacy mapping-frequency domain [1, 32] migrates to [0.125, 32] without changing values', async () => {
  const doc = JSON.parse(await readFile(new URL('../patterns/knotwork.shader.json', import.meta.url), 'utf8'));
  const param = doc.descriptor.parameters.find(entry => entry.id === 'colorize.mapping-frequency');
  assert.ok(param);
  param.domain.minimum = 1;
  const compiled = compileShaderDocument(doc, { catalog: CATALOG });
  const updated = compiled.descriptor.parameters.find(entry => entry.id === 'colorize.mapping-frequency');
  assert.equal(updated.domain.minimum, 0.125);
  assert.equal(updated.domain.maximum, 32);
});

test('authored palettes promote all phase motion modes and fixed palettes require sine', () => {
  const document = example();
  const palette = document.descriptor.chain.find(slot => slot.operator === 'colorize.generated-palette.v4');
  const operator = CATALOG.operators.find(entry => entry.id === palette.operator);
  const field = operator.params.find(field => field.id === 'phase-motion');
  const declaration = declarationFromCatalogField(palette.label, field, palette.operator);
  document.descriptor.parameters.push(declaration);
  document.descriptor.serialization.fields.push(declaration.id);
  const scan = authoredPalette => promotionDiagnostics(document, {
    catalog: CATALOG, authoredTopology: true, authoredPalette,
  }).find(issue => issue.code === 'UNSUPPORTED_PALETTE_PHASE_MOTION');
  for (const mode of field.values) {
    for (const preset of document.preset_bank.presets) preset.values[declaration.id] = mode;
    assert.equal(compile(document).status, 'VALID');
    assert.equal(scan(true), undefined);
    assert.equal(scan(false)?.parameter_id, mode === 'sine' ? undefined : declaration.id);
  }
});

test('authored segues round-trip and switch endpoints without blending parameter groups', () => {
  const { document, catalog, edge, from, to } = planarTransitionFixture();
  const { descriptor, preset_bank: bank } = document;
  const sample = frame => evaluateTransition(descriptor, bank, edge.from, edge.to, frame, catalog);
  Object.assign(edge, { duration: 8, easing: 'EASE_IN_OUT_SIN' });
  for (const segue of ['SNAP', 'FADE', 'COLLAPSE', 'LERP']) {
    edge.segue = segue;
    const saved = JSON.parse(exportShaderDocumentJson(document));
    assert.equal(saved.preset_bank.edges.find(item => item.from === edge.from).segue, segue);
    assert.equal(sample(2).segue, segue);
    if (segue === 'COLLAPSE') assert.equal(sample(2).easing, edge.easing);
    assert.ok(Math.abs(sample(2).opacity - (segue === 'FADE' ? Math.SQRT1_2 : 1)) < 1e-7);
    assert.ok(Math.abs(sample(2).height_scale - (segue === 'COLLAPSE' ? Math.SQRT1_2 : 1)) < 1e-7);
    if (segue === 'LERP') {
      assert.ok(sample(2).sourceMorph);
      assert.ok(sample(2).eased_progress < 0.25);
      continue;
    }
    assert.equal(sample(2).sourceMorph, undefined);
    assert.deepEqual(sample(0).values, from.values);
    assert.deepEqual(sample(3).values, segue === 'SNAP' ? to.values : from.values);
    assert.deepEqual(sample(4).values, to.values);
    assert.equal(sample(4).height_scale, segue === 'COLLAPSE' ? 0 : 1);
    assert.equal(sample(4).opacity, segue === 'FADE' ? 0 : 1);
    assert.ok(Math.abs(sample(6).height_scale - sample(2).height_scale) < 1e-7);
    assert.ok(Math.abs(sample(6).opacity - sample(2).opacity) < 1e-7);
    assert.equal(sample(8).opacity, 1);
    assert.equal(sample(8).height_scale, 1);
  }
});

test('timed policies resolve outgoing motion without writing defaults into the bank', () => {
  for (const segue of ['LERP', 'FADE', 'COLLAPSE', 'CRUMBLE', 'MELT', 'CIRCLE']) {
    const document = example();
    const { descriptor, preset_bank: bank } = document;
    const edge = bank.edges[0];
    Object.assign(edge, { segue, duration: 42, easing: 'LINEAR' });
    const sample = step => evaluateTransition(descriptor, bank, edge.from, edge.to, step, CATALOG);
    const frozen = segue === 'MELT' || segue === 'CRUMBLE';
    assert.equal(freezesOutgoing(descriptor, edge), frozen);
    assert.equal(sample(1).freeze_outgoing, frozen);
    assert.equal(Object.hasOwn(compile(document).preset_bank.edges[0], 'freeze_outgoing'), false);
    for (const freeze of [false, true]) {
      edge.freeze_outgoing = freeze;
      const saved = compile(exportShaderDocumentJson(document));
      assert.equal(saved.preset_bank.edges[0].freeze_outgoing, freeze);
      assert.equal(sample(1).freeze_outgoing, freeze);
      assert.equal(sample(1).adopted, false);
      assert.equal(sample(42).adopted, true);
    }
    edge.duration = 0;
    assert.equal(compile(document).status, 'VALID');
    assert.equal(sample(0).segue, 'SNAP');
    assert.equal(sample(0).freeze_outgoing, false);
    assert.equal(sample(0).adopted, true);
    assert.equal(sample(0).opacity, 1);
    assert.deepEqual(sample(0).values, bank.presets[1].values);
  }
});

test('all engine easing curves are bounded and selectable on timed preset edges', async () => {
  const header = await readFile(new URL('../core/math/easing.h', import.meta.url), 'utf8');
  const names = [...header.matchAll(/inline float (ease_\w+)\(float t\)/g)]
    .map(([, name]) => name === 'ease_linear' ? 'LINEAR' : name.toUpperCase());
  assert.deepEqual([...PRESET_EASINGS].sort(), names.sort());
  const document = example();
  for (const easing of PRESET_EASINGS) {
    assert.equal(applyEasing(easing, 0), 0);
    assert.equal(applyEasing(easing, 1), 1);
    for (let i = 1; i < 32; ++i) {
      const value = applyEasing(easing, i / 32);
      assert.ok(value >= 0 && value <= 1, easing);
    }
    Object.assign(document.preset_bank.edges[0], { easing, segue: 'MELT', duration: 42 });
    assert.deepEqual(validate(document), []);
  }
  assert.equal(applyEasing('EASE_OUT_ELASTIC', 0.125), 1);
  assert.equal(applyEasing('EASE_IN_CUBIC', 0.25), 1 / 64);
});

test('circle primes the source then supplies intact target parameters for the expanding cap', () => {
  const document = example();
  const { descriptor, preset_bank: bank } = document;
  const edge = bank.edges[0];
  Object.assign(edge, { segue: 'CIRCLE', duration: 80, easing: 'EASE_IN_SIN' });
  const sample = step => evaluateTransition(descriptor, bank, edge.from, edge.to, step, CATALOG);
  assert.deepEqual(sample(0).values, bank.presets[0].values);
  assert.equal(sample(40).antialias, 0);
  edge.antialias = 16;
  edge.dither = 0.4;
  const saved = compile(exportShaderDocumentJson(document)).preset_bank.edges[0];
  assert.equal(Object.hasOwn(saved, 'dither'), false);
  assert.equal(saved.antialias, 16);
  for (const step of [1, 40, 79, 80]) {
    const frame = sample(step);
    assert.equal(frame.adopted, step === 80);
    assert.equal(frame.easing, edge.easing);
    assert.equal(Object.hasOwn(frame, 'dither'), false);
    assert.equal(frame.antialias, 16);
    assert.equal(frame.opacity, 1);
    assert.equal(frame.height_scale, 1);
    assert.deepEqual(frame.values, bank.presets[1].values);
  }
  assert.ok(!promotionDiagnostics(document, { catalog: CATALOG })
    .some(issue => issue.from === edge.from && issue.to === edge.to));
  edge.duration = 0;
  assert.equal(Object.hasOwn(sample(0), 'antialias'), false);
});

test('polar evaluation hands off on the clear step for live and frozen motion', () => {
  for (const [segue, field, defaultValue] of [['CRUMBLE', 'noise', 0.65], ['MELT', 'viscosity', 0.55]]) {
    const document = example();
    const { descriptor, preset_bank: bank } = document;
    const edge = bank.edges[0];
    Object.assign(edge, { segue, duration: 42, easing: 'LINEAR' });
    const sample = step => evaluateTransition(descriptor, bank, edge.from, edge.to, step, CATALOG);
    assert.equal(sample(0)[field], defaultValue);
    edge.easing = 'EASE_IN_OUT_SIN';
    assert.equal(compile(exportShaderDocumentJson(document)).preset_bank.edges[0].easing, edge.easing);
    assert.equal(sample(10).easing, edge.easing);
    assert.equal(sample(22).opacity, 0);
    assert.equal(sample(23).opacity, 1);
    assert.equal(sample(42).opacity, 1);
    edge.easing = 'LINEAR';
    edge[field] = 0.25;
    assert.equal(compile(exportShaderDocumentJson(document)).preset_bank.edges[0][field], 0.25);
    for (const [duration, clear] of [[5, 4], [42, 22], [65535, 32769]]) {
      edge.duration = duration;
      for (const freeze of [true, false]) {
        edge.freeze_outgoing = freeze;
        edge[field] = freeze ? 0 : 1;
        for (const step of [0, 1, 2, 3, clear - 1, clear, clear + 1, duration]) {
          const frame = sample(step);
          assert.equal(frame.from, edge.from);
          assert.equal(frame.to, edge.to);
          assert.equal(frame[field], edge[field]);
          assert.equal(frame.adopted, step >= clear);
          assert.equal(frame.eased_progress, Math.fround(step / duration));
          assert.equal(frame.opacity, step === clear ? 0 : 1);
          assert.deepEqual(frame.values, bank.presets[step < clear ? 0 : 1].values);
        }
      }
    }
  }
});

test('invalid departure controls, easing and durations report their edge field', () => {
  const check = (patch, field) => {
    const document = example();
    Object.assign(document.preset_bank.edges[0], { segue: 'CRUMBLE', duration: 42, easing: 'LINEAR' }, patch);
    assert.deepEqual(validate(document).map(issue => issue.path), [`$.preset_bank.edges[0].${field}`]);
  };
  for (const duration of [-1, 1, 2, 3, 4, 5.5]) check({ duration }, 'duration');
  for (const value of [NaN, Infinity, -0.1, 1.1, '0', false, null]) {
    check({ noise: value }, 'noise');
    check({ segue: 'MELT', viscosity: value }, 'viscosity');
  }
  check({ easing: 'INVALID' }, 'easing');
  check({ viscosity: 0 }, 'viscosity');
  check({ segue: 'FADE', noise: 0 }, 'noise');
  for (const antialias of [-0.01, 16.01, '1', null])
    check({ segue: 'CIRCLE', antialias }, 'antialias');
  check({ segue: 'FADE', antialias: 0 }, 'antialias');
  for (const freeze_outgoing of [0, 1, 'false', null]) check({ freeze_outgoing }, 'freeze_outgoing');
  check({ segue: 'SNAP', freeze_outgoing: false }, 'freeze_outgoing');
});

test('invalid preset segue reports the edge field', () => {
  const document = example();
  for (const invalid of ['FADE_OUT', null, false, 1]) {
    document.preset_bank.edges[0].segue = invalid;
    assert.deepEqual(validate(document).map(({ code, path }) => [code, path]),
      [['UNKNOWN_SEGUE', '$.preset_bank.edges[0].segue']]);
  }
});

test('promotion reports uniformity and departures, and admits a source kind change', () => {
  const { document, catalog, from, to, edge } = planarTransitionFixture();
  const { preset_bank: bank } = document;
  const dwell = bank.choreography.dwell = {
    [from.preset_id]: edge.duration, [to.preset_id]: edge.duration + 1,
  };
  assert.notEqual(from.values['sample.source'], to.values['sample.source']);
  const scan = () => promotionDiagnostics(document, { catalog });
  const issues = scan();
  assert.ok(issues.some(issue => issue.code === 'NON_UNIFORM_TOPOLOGY' && issue.parameter_id === 'sample.coverage-mode'));
  assert.ok(issues.some(issue => issue.code === 'DEPARTURE_OUTLASTS_DWELL' && issue.from === edge.from));
  assert.ok(!issues.some(issue => issue.parameter_id === 'sample.source'));

  to.values['sample.coverage-mode'] = 'none';
  dwell[from.preset_id] = Math.max(...bank.edges.map(item => item.duration)) + 1;
  dwell[to.preset_id] = dwell[from.preset_id] + 1;
  assert.deepEqual(scan(), []);
});

test('periodic interpolation uses the negative half-period tie', () => {
  const phase = {
    id: 'phase', classification: 'preset', storage: 'binary32', unit: 'turn',
    domain: { minimum: 0, maximum: 1 },
    interpolation: { kind: 'SHORTEST_PERIODIC', period: 1 }, default: 0,
  };
  assert.equal(interpolateValue(phase, 0, 0.5, 0.5), Math.fround(0.75));
  assert.ok(Math.abs(interpolateValue(phase, 0.9, 0.1, 0.5)) < 1e-6);
});

test('curve example round trips and rejects missing or unsupplied fragments', async () => {
  const source = await readFile(new URL('../tests/data/knotwork_curve.shader.json', import.meta.url), 'utf8');
  const result = compile(source);
  assert.equal(result.status, 'VALID', JSON.stringify(result.diagnostics));
  const restored = compile(exportShaderDocumentJson(result.document));
  assert.equal(restored.descriptor_digest, result.descriptor_digest);
  assert.equal(restored.preset_bank_digest, result.preset_bank_digest);

  const interrupted = structuredClone(result.document);
  interrupted.descriptor.chain.splice(2, 0, { label: 'ridge', operator: 'field.transfer.ridge.v2' });
  assert.ok(validate(interrupted).some(({ code, path }) =>
    code === 'FRAGMENT_MISMATCH' && path === '$.descriptor.chain[3]'));

  const invalid = structuredClone(result.document);
  const values = invalid.preset_bank.presets[0].values;
  const unsupplied = ({ code, path }) =>
    code === 'INADMISSIBLE_PARAMETERS' && path === '$.preset_bank.presets[0].values';
  values['sample.output'] = 'cell-glow';
  assert.ok(validate(invalid).some(unsupplied));
  for (const retired of ['phase', 'strand-id', 'topology-id']) {
    values['sample.output'] = retired;
    assert.equal(compile(invalid).status, 'INVALID');
  }
  values['sample.output'] = 'ribbons';
  values['coordinate.read'] = 'depth';
  assert.ok(validate(invalid).some(unsupplied));
  values['coordinate.read'] = 'progress';
  values['coordinate.repeats'] = 1.5;
  assert.equal(compile(invalid).status, 'INVALID');

  const retired = structuredClone(result.document);
  retired.descriptor.chain[2].operator = ['field.transfer.strand', 'phase.v1'].join('-');
  assert.equal(compile(retired).status, 'INVALID');
});

test('every spherical output supplies the convention its geometry carries', () => {
  for (const [operator, output, curve, region] of [
    ['sample.spherical-lissajous.v1', null, true, false],
    ['sample.spherical-tiling.v1', 'edges', true, false],
    ['sample.spherical-tiling.v1', 'faces', false, true],
    ['sample.spherical-cells.v1', 'borders', true, false],
    ['sample.spherical-cells.v1', 'cells', false, true],
    ['sample.spherical-truchet.v1', 'ribbons', true, false],
    ['sample.spherical-truchet.v1', 'regions', false, true],
    ['sample.spherical-knotwork.v1', 'ribbons', true, false],
    ['sample.spherical-knotwork.v1', 'cell-glow', false, true],
  ]) {
    const document = chainDocument([
      { label: 'sample', operator },
      { label: 'coordinate', operator: 'field.transfer.fragment-coordinate.v1' },
      { label: 'colorize', operator: 'colorize.generated-palette.v4' },
    ]);
    const values = document.preset_bank.presets[0].values;
    if (output !== null) values['sample.output'] = output;
    for (const [read, admitted] of [['identity', true], ['progress', curve], ['segment', curve], ['depth', region]]) {
      values['coordinate.read'] = read;
      assert.equal(validate(document).length === 0, admitted, `${operator} ${output} ${read}`);
    }
  }
  const morph = chainDocument([
    { label: 'sample', operator: 'sample.spherical-tiling.v1', source_morph: true },
    { label: 'coordinate', operator: 'field.transfer.fragment-coordinate.v1' },
    { label: 'colorize', operator: 'colorize.generated-palette.v4' },
  ]);
  assert.ok(validate(morph).some(({ code }) => code === 'INVALID_SOURCE_MORPH'));
  for (const [operator, retired] of [['sample.spherical-cells.v1', 'centers'],
    ['sample.spherical-cells.v1', 'cell-value'], ['sample.spherical-truchet.v1', 'phase']]) {
    const document = chainDocument([
      { label: 'sample', operator },
      { label: 'colorize', operator: 'colorize.generated-palette.v4' },
    ]);
    document.preset_bank.presets[0].values['sample.output'] = retired;
    assert.equal(compile(JSON.stringify(document)).status, 'INVALID', retired);
  }
});

test('a source output edit carries a read its new output supplies', () => {
  const sources = [
    ['sample.spherical-tiling.v1', ['edges', 'faces']],
    ['sample.spherical-cells.v1', ['borders', 'cells']],
    ['sample.spherical-truchet.v1', ['ribbons', 'regions']],
    ['sample.spherical-knotwork.v1', ['ribbons', 'cell-glow']],
  ];
  for (const [operator, outputs] of sources) {
    const document = chainDocument([
      { label: 'sample', operator },
      { label: 'coordinate', operator: FRAGMENT_COORDINATE_OPERATOR },
      { label: 'colorize', operator: 'colorize.generated-palette.v4' },
    ]);
    const { chain } = document.descriptor;
    const values = document.preset_bank.presets[0].values;
    for (const from of outputs) for (const to of outputs) for (const read of ['identity', 'progress', 'segment', 'depth']) {
      values['sample.output'] = from;
      values['coordinate.read'] = read;
      if (validate(document).length) continue;
      const context = `${operator} ${from}→${to} ${read}`;
      const coupled = fragmentReadCoupling(chain, 'sample.output', to, (id) => values[id]);
      values['sample.output'] = to;
      const plain = validate(document).length === 0;
      assert.deepEqual(coupled, plain ? {} : { 'coordinate.read': coupled['coordinate.read'] }, context);
      Object.assign(values, coupled);
      assert.deepEqual(validate(document), [], context);
    }
    assert.deepEqual(fragmentReadCoupling(chain, 'colorize.palette-hue', 0.5, (id) => values[id]), {});
  }
});

test('Knotwork reads curve registers under a stationary or drifting palette', async () => {
  const source = await readFile(new URL('../patterns/knotwork.shader.json', import.meta.url), 'utf8');
  const compiled = compile(source);
  assert.equal(compiled.status, 'VALID', JSON.stringify(compiled.diagnostics));
  const bank = compiled.document.preset_bank;
  const order = bank.choreography.generated_order;
  const values = order.map(id => bank.presets.find(preset => preset.preset_id === id).values);
  assert.deepEqual(order.slice(0, 6), [
    'icosa-gothic', 'trunctet-roundover', 'dodeca-gothic', 'truncoct-girih', 'icosidodec-gothic', 'dodeca-baroque',
  ]);
  assert.equal(order[6], 'woven-snub-gothic');
  const reads = ['identity', 'segment', 'segment', 'progress', 'identity', 'progress',
    'segment', 'segment', 'segment', 'segment', 'progress'];
  assert.equal(values.length, reads.length);
  for (const [index, value] of values.entries()) {
    const journey = [2, 3, 4, 7, 8, 9, 10, 11].includes(index + 1);
    assert.equal(value['colorize.palette-mode'] === 'journey', journey, order[index]);
    assert.equal(value['colorize.palette-contrast'], journey ? 1 : 0.75, order[index]);
    if (journey) assert.equal(value['colorize.palette-type'], 'cycling-generated', order[index]);
    assert.equal(value['sample.output'], 'ribbons');
    assert.equal(value['sample.identity'], 'strand');
    assert.equal(value['coordinate.read'], reads[index]);
    assert.equal(value['coordinate.spacing'], 'equal-count');
    assert.equal(value['coordinate.repeats'], 1);
  }
  const [icosa, roundover, dodeca, girih, icosidodec, baroque] = values;
  assert.equal(roundover['sample.solid'], 'truncated-tetrahedron');
  assert.equal(roundover['sample.curve'], 'roundover');
  assert.equal(roundover['sample.motif'], 'counter-weave');
  assert.equal(roundover['sample.line-thickness'], Math.fround(0.05611));
  assert.equal(roundover['colorize.palette-mapping'], 'linear');
  assert.equal(roundover['colorize.palette-chroma'], Math.fround(0.776));
  assert.equal(roundover['colorize.palette-cycle-speed'], Math.fround(10.544));
  assert.equal(roundover['colorize.mapping-gap'], Math.fround(0.1));
  assert.equal(roundover['colorize.phase-motion'], 'continuous');
  assert.equal(roundover['colorize.phase-oscillation-speed'], Math.fround(-0.0078799995));
  assert.equal(icosa['colorize.palette-cycle-speed'], 1);
  assert.equal(icosidodec['colorize.palette-cycle-speed'], 1);
  assert.equal(dodeca['colorize.palette-cycle-speed'], 16);
  assert.equal(girih['colorize.palette-cycle-speed'], 16);
  assert.equal(dodeca['sample.solid'], 'dodecahedron');
  assert.equal(dodeca['sample.motif'], 'counter-weave');
  assert.equal(girih['sample.line-thickness'], Math.fround(0.08509));
  assert.equal(girih['colorize.palette-mapping'], 'reverse');
  assert.equal(girih['colorize.palette-chroma'], Math.fround(0.7));
  assert.equal(girih['colorize.phase-motion'], 'continuous');
  assert.equal(girih['colorize.phase-oscillation-speed'], Math.fround(0.0078799995));
  assert.equal(baroque['colorize.phase-motion'], 'continuous');
  assert.equal(baroque['colorize.palette-name'], 'lavender-lake');
  assert.equal(baroque['colorize.phase-oscillation-speed'], Math.fround(0.0071345028));
  for (const { preset_id, values } of bank.presets) {
    if (!['progress', 'segment'].includes(values['coordinate.read'])) continue;
    const frequency = values['colorize.mapping-frequency'];
    assert.ok(Number.isInteger(frequency) && frequency >= 1, preset_id);
  }
  const transitions = [
    [12, 'COLLAPSE', 'EASE_IN_OUT_SIN'],
    [80, 'CRUMBLE', 'LINEAR'],
    [80, 'MELT', 'LINEAR'],
  ];
  for (const [index, presetId] of order.entries()) {
    assert.equal(bank.choreography.dwell[presetId], 240);
    const edge = bank.edges.find(row => row.from === presetId);
    assert.equal(edge.to, order[(index + 1) % order.length]);
    assert.deepEqual([edge.duration, edge.segue, edge.easing],
      transitions[index % transitions.length]);
  }
});

test('legacy cycling modes keep their selections when Journey is appended', async () => {
  const document = JSON.parse(await readFile(
    new URL('../patterns/river_stones.shader.json', import.meta.url), 'utf8'));
  const expected = compile(document);
  const mode = document.descriptor.parameters.find(parameter => parameter.id === 'colorize.palette-mode');
  assert.equal(mode.domain.values.pop(), 'journey');
  const migrated = compile(document);
  assert.equal(migrated.status, 'VALID', JSON.stringify(migrated.diagnostics));
  assert.deepEqual(migrated.descriptor, expected.descriptor);
  assert.deepEqual(migrated.preset_bank, expected.preset_bank);
  mode.domain.values.reverse();
  assert.ok(compile(document).diagnostics.some(issue => issue.code === 'ENUM_DOMAIN_MISMATCH'));
});

test('legacy Knotwork choices expand without relabeling saved styles or accepting reordered domains', async () => {
  const document = JSON.parse(await readFile(
    new URL('../patterns/knotwork.shader.json', import.meta.url), 'utf8'));
  const added = new Set(['small-motif', 'middle-motif', 'small-curve', 'middle-curve',
    'center', 'vertex', 'material', 'border'].map(field => `sample.${field}`));
  const { descriptor } = document;
  descriptor.parameters = descriptor.parameters.filter(p => !added.has(p.id));
  descriptor.serialization.fields = descriptor.serialization.fields.filter(id => !added.has(id));
  for (const preset of document.preset_bank.presets)
    for (const id of added) delete preset.values[id];
  const expected = compile(document);
  const solids = descriptor.parameters.find(p => p.id === 'sample.solid').domain.values;
  const tiling = CATALOG.operators.find(op => op.id === 'sample.spherical-tiling.v1');
  assert.deepEqual(solids, tiling.params.find(p => p.id === 'solid').values.slice(0, 31));
  const old = { 'sample.solid': 18, 'sample.curve': 7, 'sample.motif': 9 };
  for (const parameter of document.descriptor.parameters) {
    if (old[parameter.id]) parameter.domain.values.length = old[parameter.id];
  }
  const saved = structuredClone(document);
  const migrated = compile(document);
  assert.equal(migrated.status, 'VALID', JSON.stringify(migrated.diagnostics));
  assert.deepEqual(migrated.descriptor, expected.descriptor);
  assert.deepEqual(migrated.preset_bank, expected.preset_bank);
  assert.deepEqual(document, saved);
  document.descriptor.parameters.find(p => p.id === 'sample.motif').domain.values.reverse();
  assert.ok(compile(document).diagnostics.some(issue => issue.code === 'ENUM_DOMAIN_MISMATCH'));
});

test('a legacy twist-axis document keeps negative values and samples the signed short arc', async () => {
  const document = JSON.parse(await readFile(
    new URL('../patterns/grid_worms.shader.json', import.meta.url), 'utf8'));
  const id = 'lens1.axis-lambda';
  const legacy = document.descriptor.parameters.find((parameter) => parameter.id === id);
  legacy.interpolation = { kind: 'LINEAR' };
  document.preset_bank.presets[0].values[id] = -3;
  const compiled = compile(document);
  assert.equal(compiled.status, 'VALID', JSON.stringify(compiled.diagnostics));
  const axis = compiled.descriptor.parameters.find((parameter) => parameter.id === id);
  const pi = Math.fround(Math.PI);
  assert.equal(axis.domain.minimum, -pi);
  assert.equal(axis.domain.maximum, pi);
  assert.equal(compiled.preset_bank.presets[0].values[id], -3);
  assert.equal(legacy.interpolation.kind, 'LINEAR');
  for (const sign of [-1, 1]) {
    const from = sign * 3;
    const to = -from;
    assert.equal(interpolateValue(axis, from, to, 0), from);
    assert.equal(interpolateValue(axis, from, to, 0.5), sign * pi);
    assert.equal(interpolateValue(axis, from, to, 1), to);
    for (const [progress, expectedSign] of [[0.25, sign], [0.75, -sign]]) {
      const value = interpolateValue(axis, from, to, progress);
      assert.ok(value >= -pi && value <= pi);
      assert.equal(Math.sign(value), expectedSign);
      assert.ok(Math.abs(Math.abs(value) - (3 + (pi - 3) / 2)) < 1e-6);
    }
  }
  assert.ok(Math.abs(
    interpolateValue(axis, 0.9817478656768799, -2.1598448753356934, 0.0625) - Math.PI / 4) < 1e-6);
});

test('a transition evaluates its exact endpoint values', () => {
  const document = example();
  const source = evaluateTransition(document.descriptor, document.preset_bank, 'fast', 'calm', 0);
  const destination = evaluateTransition(document.descriptor, document.preset_bank, 'fast', 'calm', 120);
  assert.deepEqual(source.values, {
    'project.central-meridian': Math.fround(0.2),
    'sample.coverage-mode': 'none',
    'sample.pattern-freq': Math.fround(4),
    'sample.weight-mode': 'projection',
  });
  assert.deepEqual(destination.values, {
    'project.central-meridian': Math.fround(6),
    'sample.coverage-mode': 'none',
    'sample.pattern-freq': Math.fround(1),
    'sample.weight-mode': 'projection',
  });
});

test('transition evaluation rejects missing edge dependencies', () => {
  for (const missingId of ['fast', 'calm']) {
    const document = example();
    document.preset_bank.presets = document.preset_bank.presets
      .filter((preset) => preset.preset_id !== missingId);
    assert.throws(
      () => evaluateTransition(document.descriptor, document.preset_bank, 'fast', 'calm', 0),
      (error) => error instanceof ShaderDocumentError &&
        error.phase === 'transition' && error.code === 'INVALID_EDGE_ENDPOINT',
    );
  }

  const document = example();
  document.descriptor.path_policies = [];
  assert.throws(
    () => evaluateTransition(document.descriptor, document.preset_bank, 'fast', 'calm', 0),
    (error) => error instanceof ShaderDocumentError &&
      error.phase === 'transition' && error.code === 'UNKNOWN_EDGE_PATH',
  );
});

test('an unknown easing is rejected at the endpoints too', () => {
  for (const progress of [0, 1, 0.5]) {
    assert.throws(
      () => applyEasing('EASE_OUT_BACK', progress),
      (error) => error instanceof ShaderDocumentError &&
        error.phase === 'transition' && error.code === 'UNKNOWN_EASING',
      `progress ${progress} must not accept an unknown easing`,
    );
  }
  assert.equal(applyEasing('EASE_IN_OUT_SIN', 0), 0);
  assert.equal(applyEasing('EASE_IN_OUT_SIN', 1), 1);
});

test('staggered paths apply easing before ordered group scheduling', () => {
  const document = example();
  document.descriptor.path_policies[0] = {
    id: 'parallel', kind: 'STAGGERED_ORDERED',
    groups: ['sample.pattern-freq', 'project.central-meridian',
      'sample.weight-mode', 'sample.coverage-mode'],
  };
  const quarter = evaluateTransition(document.descriptor, document.preset_bank, 'calm', 'fast', 30);
  assert.equal(quarter.raw_progress, 0.25);
  assert.ok(Math.abs(quarter.eased_progress - (1 - Math.SQRT1_2) / 2) < 1e-7);
  assert.ok(Math.abs(quarter.values['sample.pattern-freq'] - (7 - 3 * Math.SQRT2)) < 1e-6);
  assert.equal(quarter.values['project.central-meridian'], Math.fround(6));
  assert.equal(quarter.values['sample.weight-mode'], 'projection');
  assert.equal(quarter.values['sample.coverage-mode'], 'none');
  const result = evaluateTransition(document.descriptor, document.preset_bank, 'calm', 'fast', 60);
  assert.equal(result.eased_progress, Math.fround(0.5));
  assert.equal(result.values['sample.pattern-freq'], Math.fround(4));
  assert.equal(result.values['project.central-meridian'], Math.fround(0.2));
  assert.equal(result.values['sample.coverage-mode'], 'none');
});

test('normalized interpolation evaluates complete groups and rejects antipodes', () => {
  const fields = ['x', 'y'].map((field) => ({
    id: field, domain: { minimum: -1, maximum: 1 },
    interpolation: { kind: 'NORMALIZED_LINEAR', group: 'axis' },
  }));
  assert.deepEqual(interpolateNormalizedGroup(fields, { x: 1, y: 0 }, { x: 0, y: 1 }, 0.5),
    { x: Math.fround(Math.SQRT1_2), y: Math.fround(Math.SQRT1_2) });
  assert.throws(
    () => interpolateNormalizedGroup(fields, { x: 1, y: 0 }, { x: -1, y: 0 }, 0.5),
    (error) => error.code === 'DEGENERATE_NORMALIZED_PATH',
  );
});

test('document exports sort integer-like metadata keys lexically', () => {
  const document = example();
  document.study_metadata = { '2': 'second', '10': 'tenth', nested: { '2': 2, '10': 10 } };
  const output = exportShaderDocumentJson(document);
  assert.ok(output.indexOf('"10": "tenth"') < output.indexOf('"2": "second"'));
  assert.ok(output.indexOf('"10": 10') < output.indexOf('"2": 2'));
  assert.deepEqual(JSON.parse(output).study_metadata, document.study_metadata);
});

const cli = fileURLToPath(new URL('./shader_workbench_cli.mjs', import.meta.url));
const document = fileURLToPath(new URL('../patterns/example.shader.json', import.meta.url));
// The assertion preload imports node:test; child-protocol output would corrupt CLI JSON.
const run = (...args) => spawnSync(process.execPath, [cli, ...args], {
  encoding: 'utf8', env: { ...process.env, NODE_OPTIONS: '' },
});

test('CLI check and descriptor compile a real document', () => {
  const checked = run('check', document);
  assert.equal(checked.status, 0, checked.stderr);
  assert.equal(JSON.parse(checked.stdout).status, 'VALID');
  const descriptor = run('descriptor', document);
  assert.equal(descriptor.status, 0, descriptor.stderr);
  assert.ok(Array.isArray(JSON.parse(descriptor.stdout).chain));
});

test('CLI classifies a document against a registry', () => {
  const dir = mkdtempSync(join(tmpdir(), 'shader-cli-'));
  try {
    const registry = join(dir, 'registry.json');
    writeFileSync(registry, JSON.stringify({ effects: [] }));
    const result = run('classify', document, registry, 'wasm-authoring');
    assert.equal(result.status, 0, result.stderr);
    assert.equal(JSON.parse(result.stdout).kind, 'CREATE_EFFECT_CANDIDATE');
  } finally {
    rmSync(dir, { recursive: true, force: true });
  }
});

test('CLI reports usage and missing files with exit code 2', () => {
  const usage = run();
  assert.equal(usage.status, 2);
  assert.match(usage.stderr, /Usage:/);
  const missing = run('check', document + '.missing');
  assert.equal(missing.status, 2);
  assert.match(missing.stderr, /cannot read/);
  const unknown = run('unknown', document);
  assert.equal(unknown.status, 2);
  assert.match(unknown.stderr, /Usage:/);
});

test('documents can snap an otherwise interpolatable scalar', () => {
  const document = example();
  const parameter = document.descriptor.parameters[0];
  parameter.interpolation = { kind: 'SNAP' };
  assert.deepEqual(validate(document), []);
  assert.equal(interpolateValue(parameter, 1, 2, 0.99), 1);
  assert.equal(interpolateValue(parameter, 1, 2, 1), 2);
});


test('an unregistered affine field holds the identity of its compiled-out part', () => {
  const descriptor = { chain: [
    { label: 'affine', operator: 'warp.affine.v4' },
    { label: 'cells', operator: 'sample.tessellation.v3' },
  ] };
  const values = { 'affine.lattice-period': 0.5, 'affine.rotation-rate': 0,
    'affine.translation-x': -0.49, 'affine.translation-y': 0.5, 'affine.scale-x': 1,
    'affine.shear': 0.25, 'cells.cell-scale': 4 };
  const binding = (id) => fixedDerivedBinding(descriptor, id, values);
  assert.deepEqual(binding('affine.lattice-period'),
    { expected: 0.5, valid: true, unregistered: true });
  assert.deepEqual(binding('affine.rotation-rate'),
    { expected: 0, valid: true, unregistered: true });
  assert.equal(binding('affine.translation-x').valid, true);
  assert.equal(binding('affine.translation-y').valid, false);
  assert.equal(binding('affine.scale-x').valid, true);
  assert.deepEqual(binding('affine.shear'), { expected: 0, valid: false, unregistered: true });
  assert.equal(binding('affine.path-length'), null);
  assert.equal(binding('cells.cell-scale'), null);
  values['affine.lattice-period'] = NaN;
  assert.equal(binding('affine.lattice-period').valid, false);
});

test('catalog declarations share the compiler label and topology contracts', () => {
  for (const label of ['colorize', 'warp2', 'warp-outer']) assert.match(label, LABEL_PATTERN);
  for (const label of ['Warp', 'warp_outer', 'warp.outer', 'warp--outer'])
    assert.doesNotMatch(label, LABEL_PATTERN);
  const operator = CATALOG.operators.find(({ id }) => id === 'colorize.generated-palette.v4');
  const field = operator.params.find(({ id }) => id === 'palette-mapping');
  const declaration = declarationFromCatalogField('colorize', field, operator.id);
  assert.equal(declaration.id, 'colorize.palette-mapping');
  assert.equal(declaration.storage, 'enum8');
  assert.equal(declaration.unit, 'mode');
  assert.equal(declaration.classification, 'preset');
  assert.deepEqual(declaration.interpolation, { kind: 'MIXED_ENUM' });
  assert.deepEqual(declaration.domain.values, field.values);
  assert.notEqual(declaration.domain.values, field.values);
  assert.equal(declaration.default, field.default);
});

test('catalog declarations map every numeric interpolation curve', () => {
  const field = { id: 'amount', min: 0.1, max: 1.3, default: 1 };
  for (const [curve, interpolation, unit] of [
    ['lerp', { kind: 'LINEAR' }, 'ratio'],
    ['snap', { kind: 'SNAP' }, 'ratio'],
    ['log-positive', { kind: 'LOG_POSITIVE' }, 'ratio'],
    ['shortest-turn', { kind: 'SHORTEST_PERIODIC', period: 1 }, 'turn'],
    ['shortest-periodic', { kind: 'SHORTEST_PERIODIC', period: Math.fround(2 * Math.PI) }, 'radian'],
  ]) {
    const declaration = declarationFromCatalogField('warp', { ...field, curve }, 'warp.test.v1');
    assert.deepEqual(declaration.interpolation, interpolation);
    assert.equal(declaration.unit, unit);
    assert.equal(declaration.storage, 'binary32');
    assert.deepEqual(declaration.domain, { minimum: Math.fround(field.min), maximum: Math.fround(field.max) });
    assert.equal(declaration.default, field.default);
  }
  assert.throws(() => declarationFromCatalogField('warp', { ...field, curve: 'unknown' }, 'warp.test.v1'),
    /unknown catalog curve/);
});

test('catalog declarations preserve angular and frame units', () => {
  for (const [operator, id, unit] of [
    ['sample.grid.v1', 'speed', 'radian-per-frame'],
    ['sample.grid.v1', 'angle-speed', 'radian-per-frame'],
    ['warp.mirror.v1', 'speed', 'turn-per-frame'],
    ['project.stereographic.v1', 'projection-spin-speed', 'radian-per-frame'],
    ['sphere.rotate.v1', 'spin-speed', 'radian-per-frame'],
    ['sphere.displace.symmetric.v2', 'speed', 'radian-per-frame'],
    ['color.modulate.v1', 'pattern-speed', 'turn-per-frame'],
    ['sphere.lens.twist.v2', 'twist-angle', 'radian'],
    ['sphere.lens.twist.v2', 'axis-phi', 'radian'],
    ['sphere.displace.potential.v1', 'orientation-polar', 'radian'],
    ['sphere.displace.ripple.v2', 'center-polar', 'radian'],
    ['sample.spiral.v3', 'center-polar', 'radian'],
    ['sphere.displace.potential.v1', 'drift', 'radian-per-frame'],
    ['sphere.displace.rossby-haurwitz.v1', 'drift', 'radian-per-frame'],
    ['sphere.lens.twist.v2', 'drift', 'radian-per-frame'],
    ['sphere.lens.twist.v2', 'speed', 'radian-per-frame'],
    ['sample.twin-wave.v3', 'drift', 'ratio'],
    ['sphere.displace.ripple.v2', 'period', 'frame'],
    ['sphere.displace.ripple.v2', 'burst-rate', 'per-frame'],
  ]) {
    const field = { id, curve: 'lerp', min: -1, max: 1, default: 0 };
    assert.equal(declarationFromCatalogField('stage', field, operator).unit, unit);
  }
});


test('CLI validates invocation before reading and reports malformed JSON as diagnostics', () => {
  for (const args of [['unknown', 'missing'], ['check', 'missing', 'extra'], ['classify', 'missing']]) {
    const result = run(...args);
    assert.equal(result.status, 2);
    assert.match(result.stderr, /Usage:/);
    assert.doesNotMatch(result.stderr, /cannot read/);
  }
  const dir = mkdtempSync(join(tmpdir(), 'shader-cli-malformed-'));
  try {
    const path = join(dir, 'malformed.shader.json');
    writeFileSync(path, '{');
    const result = run('check', path);
    assert.equal(result.status, 1, result.stderr);
    const output = JSON.parse(result.stdout);
    assert.equal(output.status, 'INVALID');
    assert.equal(output.diagnostics[0].phase, 'parse');
    assert.match(output.diagnostics[0].message, /end of input/);
  } finally {
    rmSync(dir, { recursive: true, force: true });
  }
});

test('null preset entries report diagnostics in admission and edge-fade post-passes', async () => {
  for (const file of ['kaleidoscope_melt', 'mermaid_skin', 'mobius_grid']) {
    const document = JSON.parse(await readFile(new URL(`../patterns/${file}.shader.json`, import.meta.url), 'utf8'));
    const index = document.preset_bank.presets.length;
    document.preset_bank.presets.push(null);
    const result = compile(document);
    assert.equal(result.status, 'INVALID');
    assert.ok(result.diagnostics.some((item) => item.code === 'EXPECTED_OBJECT' && item.path === `$.preset_bank.presets[${index}]`));
  }
});


test('chain arena reserves shared prepared and interval storage with maximum alignment', () => {
  const ops = [{ blocks: { param: { size: 3, align: 1 },
    prepared: { size: 8, align: 4 }, interval: { size: 40, align: 8 },
    state: { size: 5, align: 4 } }, params: [] }];
  assert.equal(chainArenaBytes(ops, {}), 53);
  ops[0].blocks.interval = { size: 4, align: 1 };
  assert.equal(chainArenaBytes(ops, {}), 17);
  ops.push({ blocks: { fragment_binding: { size: 12, align: 4 } }, params: [] });
  assert.equal(chainArenaBytes(ops, {}), 29);
});

test('fixed bindings skip dormant width and noise controls while preserving their values', () => {
  const descriptor = { chain: [
    { label: 'sample', operator: 'sample.tessellation.v3' },
    { label: 'modulation', operator: 'color.modulate.v1' },
  ] };
  const values = { 'sample.edge-width': 0.1, 'sample.coverage-mode': 'weight',
    'modulation.modulation-source': 'directional-sine',
    'modulation.pattern-scale': 0.14453938603401184,
    'modulation.pattern-speed': -1.0416666782475659e-6 };
  for (const id of ['sample.edge-width', 'modulation.pattern-scale', 'modulation.pattern-speed']) {
    assert.deepEqual(fixedDerivedBinding(descriptor, id, values), {
      valid: true, expected: Math.fround(values[id]),
    });
  }
  assert.equal(fixedDerivedBinding(descriptor, 'modulation.sine-frequency', values), null);
  values['sample.coverage-mode'] = 'edge-fade';
  assert.equal(fixedDerivedBinding(descriptor, 'sample.edge-width', values), null);
  values['modulation.modulation-source'] = 'noise';
  assert.equal(fixedDerivedBinding(descriptor, 'modulation.pattern-scale', values), null);
});

test('modulation LERP holds noise and topology controls across variant and evaluation changes', async () => {
  const doc = JSON.parse(await readFile(
    new URL('../patterns/river_stones.shader.json', import.meta.url), 'utf8'));
  const mod = doc.descriptor.chain.find(slot => slot.operator === 'color.modulate.v1');
  assert.ok(mod, 'fixture needs a color.modulate.v1 stage');
  const key = (id) => `${mod.label}.${id}`;
  const [first, second] = doc.preset_bank.presets;
  const variantFrom = structuredClone(first);
  const variantTo = structuredClone(second);
  variantFrom.preset_id = 'from';
  variantTo.preset_id = 'to';
  Object.assign(variantFrom.values, {
    [key('modulation-source')]: 'noise',
    [key('modulation-evaluation')]: 'baked-cube',
    [key('pattern-noise-variant')]: 'configured-single',
    [key('pattern-noise-basis')]: 'simplex',
    [key('pattern-contrast')]: 0,
    [key('pattern-scale')]: 1,
    [key('modulation-amount')]: 0,
  });
  Object.assign(variantTo.values, {
    [key('modulation-source')]: 'noise',
    [key('modulation-evaluation')]: 'baked-cube',
    [key('pattern-noise-variant')]: 'octave-contour',
    [key('pattern-noise-basis')]: 'fbm3',
    [key('pattern-contrast')]: 3.5,
    [key('pattern-scale')]: 4,
    [key('modulation-amount')]: 1,
  });
  const bank = {
    ...doc.preset_bank,
    presets: [variantFrom, variantTo],
    edges: [{ from: 'from', to: 'to', duration: 4, easing: 'LINEAR', path_policy: 'parallel', segue: 'LERP' }],
  };
  const mid = evaluateTransition(doc.descriptor, bank, 'from', 'to', 2, CATALOG);
  assert.equal(mid.values[key('pattern-noise-variant')], 'configured-single');
  assert.equal(mid.values[key('pattern-noise-basis')], 'simplex');
  assert.equal(mid.values[key('pattern-contrast')], 0);
  assert.equal(mid.values[key('pattern-scale')], 1);
  assert.equal(mid.values[key('modulation-amount')], 0.5);
  const end = evaluateTransition(doc.descriptor, bank, 'from', 'to', 4, CATALOG);
  assert.equal(end.values[key('pattern-noise-variant')], 'octave-contour');
  assert.equal(end.values[key('pattern-noise-basis')], 'fbm3');
  assert.equal(end.values[key('pattern-contrast')], 3.5);
  assert.equal(end.values[key('pattern-scale')], 4);

  // Switching evaluation from baked-cube to direct holds scale below the baked cap until adopted.
  variantTo.values[key('modulation-evaluation')] = 'direct';
  variantTo.values[key('pattern-noise-variant')] = 'configured-single';
  variantTo.values[key('pattern-noise-basis')] = 'simplex';
  variantTo.values[key('pattern-contrast')] = 0;
  variantTo.values[key('pattern-scale')] = 32;
  const evalMid = evaluateTransition(doc.descriptor, bank, 'from', 'to', 2, CATALOG);
  assert.equal(evalMid.values[key('modulation-evaluation')], 'baked-cube');
  assert.equal(evalMid.values[key('pattern-scale')], 1);
  const evalEnd = evaluateTransition(doc.descriptor, bank, 'from', 'to', 4, CATALOG);
  assert.equal(evalEnd.values[key('modulation-evaluation')], 'direct');
  assert.equal(evalEnd.values[key('pattern-scale')], 32);
});
