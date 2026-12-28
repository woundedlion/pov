/*
 * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.
 * Licensed under the Polyform Noncommercial License 1.0.0
 */

import { sha256Hex } from './sha256.mjs';

export const SHADER_DOCUMENT_SCHEMA_VERSION = 2;
export const OPERATOR_CATALOG_VERSION = 2;
export const PLANAR_SOURCE_OPERATOR = 'sample.planar.v1';
export const FIXED_TESSELLATION_OPERATOR = 'sample.tessellation.v3';
export const TILING_OPERATOR = 'sample.spherical-tiling.v1';
export const KNOTWORK_OPERATOR = 'sample.spherical-knotwork.v1';
export const CUBED_SPHERE_OPERATOR = 'project.cubed-sphere.v1';

export const FRAGMENT_COORDINATE_OPERATOR = 'field.transfer.fragment-coordinate.v1';

const FRAGMENT_REFINEMENTS = { curve: ['identity'], 'closed-curve': ['curve', 'identity'], region: ['identity'] };

/** Whether a supplied fragment convention carries every register a reader needs; mirror of `Pullback::supplies`. */
export function suppliesFragment(supplied, required) {
  if (!required) return true;
  if (!supplied) return false;
  return supplied === required || FRAGMENT_REFINEMENTS[supplied]?.includes(required) === true;
}

const FRAGMENT_SUPPLY = {
  'sample.spherical-lissajous.v1': () => 'closed-curve',
  [KNOTWORK_OPERATOR]: (value) => value('output') === 'cell-glow' ? 'region' : 'closed-curve',
  [TILING_OPERATOR]: (value) => value('output') === 'faces' ? 'region' : 'curve',
  'sample.spherical-cells.v1': (value) => value('output') === 'cells' ? 'region' : 'curve',
  'sample.spherical-truchet.v1': (value) => value('output') === 'regions' ? 'region' : 'curve',
};
const FRAGMENT_READS = { identity: 'identity', progress: 'curve', segment: 'curve', depth: 'region' };

/**
 * Keeps a source's paired Fragment Coordinate read supplied across an edit of the source.
 * @param {Array<{label: string, operator: string}>} chain - Chain entries.
 * @param {string} parameterId - Edited parameter id.
 * @param {*} value - Edited value.
 * @param {(id: string) => *} valueOf - Current value of a parameter.
 * @returns {Record<string, string>} The read to write with the edit, or nothing when the current read stays supplied.
 */
export function fragmentReadCoupling(chain, parameterId, value, valueOf) {
  const dot = parameterId.indexOf('.');
  const label = parameterId.slice(0, dot);
  const index = chain.findIndex((entry) => entry.label === label);
  const supply = FRAGMENT_SUPPLY[chain[index]?.operator];
  const reader = chain[index + 1];
  if (!supply || reader?.operator !== FRAGMENT_COORDINATE_OPERATOR) return {};
  const edited = parameterId.slice(dot + 1);
  const supplied = supply((field) => field === edited ? value : valueOf(`${label}.${field}`));
  const readId = `${reader.label}.read`;
  const read = valueOf(readId);
  if (!supplied || suppliesFragment(supplied, FRAGMENT_READS[read])) return {};
  const next = supplied === 'region' ? 'depth' : suppliesFragment(supplied, 'curve') ? 'progress' : 'identity';
  return { [readId]: next };
}

export function supportsExplicitSourceMorph(operator) {
  return operator === FIXED_TESSELLATION_OPERATOR || operator === TILING_OPERATOR;
}

const PLANAR_FAMILIES = ['projected-noise', 'tessellation', 'twin-wave', 'spiral', 'bands', 'grid'];

/** Returns the declared family of a planar kind. */
export function planarSourceFamily(kind) {
  if (typeof kind !== 'string') return null;
  return PLANAR_FAMILIES.find(family => kind === family || kind.startsWith(family + '-')) ?? null;
}

/** Resolves a namespaced planar field to its family and local field id. */
export function planarSourceField(fieldId) {
  const family = PLANAR_FAMILIES.find(prefix => fieldId.startsWith(prefix + '-'));
  return family ? { family, field: fieldId.slice(family.length + 1) } : null;
}

/** Whether a catalog field is visible at the stored or evaluated values. */
export function isCatalogFieldLive(slot, field, values) {
  const value = id => values[`${slot.label}.${id}`];
  const includes = (selected, choices) => selected && typeof selected === 'object'
    ? (selected.mix < 1 && choices.includes(selected.from)) ||
      (selected.mix > 0 && choices.includes(selected.to))
    : choices.includes(selected);
  return (!field.sources || includes(value('source'), field.sources)) &&
    (!field.gated_by || includes(value(field.gated_by.field), field.gated_by.values));
}

/** Whether a planar field belongs to a family unused by the compiled bank. */
export function isUnusedPlanarParameter(descriptor, presets, parameterId) {
  const [label, fieldId] = parameterId.split('.');
  const slot = descriptor?.chain?.find(entry => entry.label === label);
  if (slot?.operator !== PLANAR_SOURCE_OPERATOR) return false;
  const familyField = planarSourceField(fieldId);
  return familyField !== null && presets.length > 0 && !presets.some(preset =>
    planarSourceFamily(preset.values[`${label}.source`]) === familyField.family);
}

export const DEFAULT_LIMITS = Object.freeze({
  bytes: 1024 * 1024,
  depth: 32,
  stringLength: 4096,
  parameters: 512,
});

// Tick counts land in the engine's uint16_t frame counters.
const MAX_TICK_COUNT = 65535;
const ID_PATTERN = /^[a-z][a-z0-9]*(?:[._-][a-z0-9]+)*$/;
export const LABEL_PATTERN = /^[a-z][a-z0-9]*(?:-[a-z0-9]+)*$/;
export function declarationFromCatalogField(label, field, operator) {
  if (field.topology) {
    return {
      id: `${label}.${field.id}`,
      classification: 'preset',
      storage: 'enum8',
      unit: 'mode',
      domain: { values: [...field.values] },
      interpolation: { kind: 'MIXED_ENUM' },
      default: field.default,
    };
  }
  // Catalog curves are lowercase kebab; document interpolation kinds keep
  // their own uppercase vocabulary.
  const fieldId = (operator === PLANAR_SOURCE_OPERATOR ? planarSourceField(field.id)?.field : null) ?? field.id;
  const minimum = Math.fround(field.min);
  const maximum = Math.fround(field.max);
  let periodic = null;
  let kind;
  switch (field.curve) {
    case 'shortest-turn':
      periodic = { period: 1, unit: 'turn' };
      kind = 'SHORTEST_PERIODIC';
      break;
    case 'shortest-periodic':
      periodic = { period: Math.fround(2 * Math.PI), unit: 'radian' };
      kind = 'SHORTEST_PERIODIC';
      break;
    case 'log-positive': kind = 'LOG_POSITIVE'; break;
    case 'snap': kind = 'SNAP'; break;
    case 'lerp': kind = 'LINEAR'; break;
    default: throw new Error(`unknown catalog curve "${field.curve}" for "${field.id}"`);
  }
  return {
    id: `${label}.${field.id}`,
    classification: 'preset',
    storage: 'binary32',
    unit: periodic !== null ? periodic.unit
      : (operator === 'sphere.lens.twist.v2' && fieldId === 'twist-angle')
        || (operator === 'sphere.lens.mobius.v3' && ['spin-x', 'spin-y', 'spin-z'].includes(fieldId))
        || ['orientation-polar', 'center-polar', 'axis-phi'].includes(fieldId) ? 'radian'
      : fieldId === 'drift' && [
        'sphere.displace.potential.v1', 'sphere.displace.rossby-haurwitz.v1', 'sphere.lens.twist.v2',
      ].includes(operator) ? 'radian-per-frame'
      : operator === 'sphere.displace.ripple.v2' && fieldId === 'period' ? 'frame'
      : operator === 'sphere.displace.ripple.v2' && fieldId === 'burst-rate' ? 'per-frame'
      : operator === 'warp.affine.v4' && ['repeat-cells', 'translation-x', 'translation-y'].includes(fieldId) ? 'count'
      : fieldId === 'seed' && [
        KNOTWORK_OPERATOR, 'sample.spherical-truchet.v1', 'sample.spherical-cells.v1',
      ].includes(operator) ? 'count'
      : operator === 'sample.spherical-lissajous.v1' && fieldId.endsWith('-turns') ? 'count'
      : operator === 'sample.spherical-lissajous.v1' && fieldId === 'line-thickness' ? 'radian'
      : operator === FRAGMENT_COORDINATE_OPERATOR && fieldId === 'repeats' ? 'count'
      : operator === 'colorize.generated-palette.v4' && fieldId === 'palette-cycle-speed' ? 'ratio'
      : fieldId.endsWith('speed')
        ? ((operator.startsWith('sample.') && ['speed', 'angle-speed'].includes(fieldId))
          || (['sphere.displace.symmetric.v2', 'sphere.lens.twist.v2'].includes(operator) && fieldId === 'speed')
          || fieldId === 'projection-spin-speed' || fieldId === 'spin-speed'
          ? 'radian-per-frame' : 'turn-per-frame') : 'ratio',
    domain: { minimum, maximum },
    interpolation: periodic !== null
      ? { kind, period: periodic.period } : { kind },
    default: field.default,
  };
}

const CLASSIFICATIONS = new Set([
  'semantic',
  'preset',
  'effect_metadata',
  'product_metadata',
  'study_metadata',
]);
const INTERPOLATION_KINDS = new Set([
  'LINEAR',
  'LOG_POSITIVE',
  'SHORTEST_PERIODIC',
  'SNAP',
  'NORMALIZED_LINEAR',
  'MIXED_ENUM',
]);
export const SEGUE_KINDS = Object.freeze(['LERP', 'FADE', 'COLLAPSE', 'CRUMBLE', 'MELT', 'CIRCLE', 'SNAP']);
const segueKinds = new Set(SEGUE_KINDS);
export const polarSegue = segue => segue === 'CRUMBLE' || segue === 'MELT';
const easingCurves = {
  LINEAR: t => t,
  EASE_IN_SIN: t => 1 - Math.cos(Math.PI * t / 2),
  EASE_OUT_SIN: t => Math.sin(Math.PI * t / 2),
  EASE_IN_OUT_SIN: t => (1 - Math.cos(Math.PI * t)) / 2,
  EASE_IN_CUBIC: t => t ** 3,
  EASE_OUT_CUBIC: t => 1 - (1 - t) ** 3,
  EASE_IN_OUT_CUBIC: t => t < 0.5 ? 4 * t ** 3 : 1 - 4 * (1 - t) ** 3,
  EASE_IN_CIRC: t => 1 - Math.sqrt(1 - t * t),
  EASE_OUT_CIRC: t => Math.sqrt(1 - (1 - t) ** 2),
  EASE_OUT_EXPO: t => 1 - 2 ** (-10 * t),
  EASE_OUT_ELASTIC: t => 1 + 2 ** (-10 * t) * Math.sin((10 * t - 0.75) * 2 * Math.PI / 3),
};
export const PRESET_EASINGS = Object.freeze(Object.keys(easingCurves));
const ORIGINS = [
  'manual',
  'automatic',
  'synchronized',
  'restore',
  'authoring',
];

export class ShaderDocumentError extends Error {
  constructor(phase, code, path, message) {
    super(message);
    this.name = 'ShaderDocumentError';
    this.phase = phase;
    this.code = code;
    this.path = path;
  }

  diagnostic() {
    return {
      severity: 'error',
      phase: this.phase,
      code: this.code,
      path: this.path,
      message: this.message,
    };
  }
}

const fail = (phase, code, path, message) => {
  throw new ShaderDocumentError(phase, code, path, message);
};

const checkStringLength = (value, limit, path) => {
  if ([...value].length > limit)
    fail('parse', 'STRING_LIMIT', path, 'The document string limit was exceeded.');
};

const codePointCompare = (left, right) => {
  const a = [...left];
  const b = [...right];
  const length = Math.min(a.length, b.length);
  for (let i = 0; i < length; ++i) {
    const delta = a[i].codePointAt(0) - b[i].codePointAt(0);
    if (delta !== 0) return delta;
  }
  return a.length - b.length;
};

// RFC 8259 insignificant whitespace; /\s/u would also accept NBSP, U+2028/U+2029
// and U+FEFF.
const JSON_WHITESPACE = new Set([' ', '\t', '\n', '\r']);
const JSON_NUMBER_PATTERN = /-?(?:0|[1-9]\d*)(?:\.\d+)?(?:[eE][+-]?\d+)?/uy;

class JsonReader {
  constructor(source, limits) {
    this.source = source;
    this.limits = limits;
    this.index = 0;
  }

  parse() {
    this.space();
    const value = this.value(0, '$');
    this.space();
    if (this.index !== this.source.length)
      fail('parse', 'TRAILING_INPUT', '$', 'Unexpected input after the JSON value.');
    return value;
  }

  space() {
    while (JSON_WHITESPACE.has(this.source[this.index])) ++this.index;
  }

  value(depth, path) {
    if (depth > this.limits.depth)
      fail('parse', 'DEPTH_LIMIT', path, 'The document nesting limit was exceeded.');
    this.space();
    const token = this.source[this.index];
    if (token === undefined)
      fail('parse', 'INVALID_JSON', path, 'Unexpected end of input.');
    if (token === '{') return this.object(depth, path);
    if (token === '[') return this.array(depth, path);
    if (token === '"') return this.string(path);
    if (token === '-' || (token >= '0' && token <= '9')) return this.number(path);
    for (const [literal, value] of [['true', true], ['false', false], ['null', null]]) {
      if (this.source.startsWith(literal, this.index)) {
        this.index += literal.length;
        return value;
      }
    }
    fail('parse', 'INVALID_JSON', path, `Unexpected token at character offset ${this.index}.`);
  }

  object(depth, path) {
    ++this.index;
    // Null-prototype: a "__proto__" key must land as an own key rather than run
    // the prototype setter, which hides it from Object.keys and skews `in`.
    const result = Object.create(null);
    const keys = new Set();
    this.space();
    if (this.source[this.index] === '}') {
      ++this.index;
      return result;
    }
    while (true) {
      this.space();
      if (this.index === this.source.length)
        fail('parse', 'INVALID_JSON', path, 'Unexpected end of input.');
      if (this.source[this.index] !== '"')
        fail('parse', 'INVALID_JSON', path, 'An object key must be a JSON string.');
      const key = this.string(path).normalize('NFC');
      if (keys.has(key))
        fail('parse', 'DUPLICATE_KEY', `${path}.${key}`, `Duplicate object key "${key}".`);
      keys.add(key);
      this.space();
      if (this.source[this.index] !== ':')
        fail('parse', 'INVALID_JSON', path, 'Expected a colon after an object key.');
      ++this.index;
      result[key] = this.value(depth + 1, `${path}.${key}`);
      this.space();
      const delimiter = this.source[this.index++];
      if (delimiter === '}') return result;
      if (delimiter !== ',')
        fail('parse', 'INVALID_JSON', path, 'Expected a comma or closing brace.');
    }
  }

  array(depth, path) {
    ++this.index;
    const result = [];
    this.space();
    if (this.source[this.index] === ']') {
      ++this.index;
      return result;
    }
    while (true) {
      result.push(this.value(depth + 1, `${path}[${result.length}]`));
      this.space();
      const delimiter = this.source[this.index++];
      if (delimiter === ']') return result;
      if (delimiter !== ',')
        fail('parse', 'INVALID_JSON', path, 'Expected a comma or closing bracket.');
    }
  }

  string(path) {
    const start = this.index++;
    let escaped = false;
    while (this.index < this.source.length) {
      const char = this.source[this.index++];
      if (!escaped && char === '"') {
        let value;
        try {
          value = JSON.parse(this.source.slice(start, this.index));
        } catch {
          fail('parse', 'INVALID_STRING', path, 'The JSON string escape is invalid.');
        }
        checkStringLength(value, this.limits.stringLength, path);
        return value;
      }
      if (!escaped && char.charCodeAt(0) < 0x20)
        fail('parse', 'INVALID_STRING', path, 'A JSON string contains a control character.');
      if (!escaped && char === '\\') escaped = true;
      else escaped = false;
    }
    fail('parse', 'INVALID_STRING', path, 'The JSON string is unterminated.');
  }

  number(path) {
    JSON_NUMBER_PATTERN.lastIndex = this.index;
    const match = JSON_NUMBER_PATTERN.exec(this.source);
    if (!match)
      fail('parse', 'INVALID_NUMBER', path, 'The JSON number is malformed.');
    this.index += match[0].length;
    const value = Number(match[0]);
    if (!Number.isFinite(value))
      fail('parse', 'NONFINITE_NUMBER', path, 'JSON numbers must be finite.');
    return value;
  }
}

export function parseShaderDocument(source, limits = DEFAULT_LIMITS) {
  if (typeof source !== 'string')
    fail('parse', 'SOURCE_TYPE', '$', 'Shader document input must be text.');
  if (source.charCodeAt(0) === 0xfeff)
    fail('parse', 'BYTE_ORDER_MARK', '$', 'Shader documents must be UTF-8 without a byte-order mark.');
  const bounded = { ...DEFAULT_LIMITS, ...limits };
  if (new TextEncoder().encode(source).length > bounded.bytes)
    fail('parse', 'BYTE_LIMIT', '$', 'The document byte limit was exceeded.');
  return new JsonReader(source, bounded).parse();
}

// A decoded document skipped the reader, so its limits are enforced over the
// object graph; bytes are measured over the compact serialization.
const checkDecodedDocumentLimits = (source, limits = DEFAULT_LIMITS) => {
  const bounded = { ...DEFAULT_LIMITS, ...limits };
  if (new TextEncoder().encode(JSON.stringify(source) ?? '').length > bounded.bytes)
    fail('parse', 'BYTE_LIMIT', '$', 'The document byte limit was exceeded.');
  const pending = [{ value: source, depth: 0, path: '$' }];
  while (pending.length > 0) {
    const { value, depth, path } = pending.pop();
    if (depth > bounded.depth)
      fail('parse', 'DEPTH_LIMIT', path, 'The document nesting limit was exceeded.');
    if (typeof value === 'string') {
      checkStringLength(value, bounded.stringLength, path);
      continue;
    }
    if (value === null || typeof value !== 'object') continue;
    if (Array.isArray(value)) {
      for (let index = value.length - 1; index >= 0; --index)
        pending.push({ value: value[index], depth: depth + 1, path: `${path}[${index}]` });
      continue;
    }
    const keys = Object.keys(value);
    const normalizedKeys = new Set();
    for (let index = keys.length - 1; index >= 0; --index) {
      const key = keys[index];
      const normalized = key.normalize('NFC');
      if (normalizedKeys.has(normalized))
        fail('parse', 'DUPLICATE_KEY', `${path}.${key}`, 'Duplicate object key after NFC normalization.');
      normalizedKeys.add(normalized);
      checkStringLength(key, bounded.stringLength, path);
      pending.push({ value: value[key], depth: depth + 1, path: `${path}.${key}` });
    }
  }
  return source;
};

const object = (value, path) => {
  if (value === null || typeof value !== 'object' || Array.isArray(value))
    fail('schema', 'EXPECTED_OBJECT', path, 'Expected an object.');
  return value;
};

const array = (value, path) => {
  if (!Array.isArray(value))
    fail('schema', 'EXPECTED_ARRAY', path, 'Expected an array.');
  return value;
};

const exactKeys = (value, allowed, required, path) => {
  object(value, path);
  for (const key of Object.keys(value))
    if (!allowed.includes(key))
      fail('schema', 'UNKNOWN_FIELD', `${path}.${key}`, `Unknown field "${key}".`);
  for (const key of required)
    if (!(key in value))
      fail('schema', 'MISSING_FIELD', `${path}.${key}`, `Missing required field "${key}".`);
};

const id = (value, path) => {
  if (typeof value !== 'string' || !ID_PATTERN.test(value))
    fail('schema', 'INVALID_ID', path, 'Expected a stable lowercase identifier.');
  return value;
};

const label = (value, path) => {
  if (typeof value !== 'string' || !LABEL_PATTERN.test(value))
    fail('schema', 'INVALID_ID', path, 'Expected a single kebab-case instance label.');
  return value;
};

// scripts/engine_catalog.json is exported from the WASM engine.
export const requireCatalog = (catalog) => {
  const invalid = () => fail('semantic', 'CATALOG_REQUIRED', 'catalog',
    'Chain validation needs a complete operator catalog (options.catalog).');
  if (catalog === null || typeof catalog !== 'object' ||
      !Array.isArray(catalog.carriers) || !Array.isArray(catalog.operators) ||
      catalog.budgets === null || typeof catalog.budgets !== 'object')
    invalid();
  if (catalog.catalog_version !== OPERATOR_CATALOG_VERSION)
    fail('semantic', 'UNSUPPORTED_CATALOG_SCHEMA', 'catalog.catalog_version',
      `Only operator catalog ${OPERATOR_CATALOG_VERSION} is supported.`);
  const requiredBudgets = [
    'arena_bytes', 'max_chain_ops', 'max_params', 'max_instance_id_length',
    'per_op_overhead_bytes',
  ];
  if (requiredBudgets.some((key) =>
    !Number.isFinite(catalog.budgets[key]) || catalog.budgets[key] < 0))
    invalid();
  if (catalog.budgets.per_param_name_bytes !== undefined &&
      (!Number.isFinite(catalog.budgets.per_param_name_bytes) ||
       catalog.budgets.per_param_name_bytes < 0))
    invalid();
  const invalidBlock = (block) => block !== undefined && (
    block === null || typeof block !== 'object' ||
    !Number.isFinite(block.size) || block.size < 0 ||
    !Number.isFinite(block.align) || block.align <= 0);
  if (catalog.operators.some((operator) =>
    operator === null || typeof operator !== 'object' ||
    typeof operator.id !== 'string' || !Array.isArray(operator.params) ||
    (operator.blocks !== undefined &&
     (operator.blocks === null || typeof operator.blocks !== 'object' ||
      ['param', 'prepared', 'state', 'fragment_binding'].some((kind) =>
        invalidBlock(operator.blocks[kind]))))))
    invalid();
  return {
    budgets: catalog.budgets,
    rank: new Map(catalog.carriers.map((carrier, index) => [carrier, index])),
    operators: new Map(catalog.operators.map((operator) => [operator.id, operator])),
  };
};

const operatorField = (operator, fieldId) =>
  operator.params.find((field) => field.id === fieldId);

const scalarCurve = (parameter) => {
  if (parameter.interpolation.kind === 'LINEAR') return 'lerp';
  if (parameter.interpolation.kind === 'LOG_POSITIVE') return 'log-positive';
  if (parameter.interpolation.kind === 'SNAP') return 'snap';
  if (parameter.interpolation.kind !== 'SHORTEST_PERIODIC') return null;
  const period = Math.fround(parameter.interpolation.period);
  if (period === 1) return 'shortest-turn';
  if (period === Math.fround(2 * Math.PI)) return 'shortest-periodic';
  return null;
};

/** @returns {number} Aligned arena bytes required by catalog operators. */
export function chainArenaBytes(ops, budgets) {
  let cursor = 0;
  for (const [index, op] of ops.entries()) {
    for (const kind of ['param', 'fragment_binding', 'prepared', 'state']) {
      const owner = kind === 'fragment_binding' ? ops[index + 1] : op;
      let block = owner?.blocks?.[kind] ?? { size: 0, align: 1 };
      if (kind === 'prepared' && op.blocks?.interval) {
        block = { size: Math.max(block.size, op.blocks.interval.size),
          align: Math.max(block.align, op.blocks.interval.align) };
      }
      const step = Math.max(1, block.align);
      cursor = Math.ceil(cursor / step) * step + block.size;
    }
    cursor += (budgets.per_op_overhead_bytes ?? 0)
      + (budgets.per_param_name_bytes ?? 0) * op.params.length;
  }
  return cursor;
}

/** @returns {string[]} Budget violations for a resolved catalog operator list. */
export function chainBudgetReasons(ops, budgets) {
  const reasons = [];
  if (ops.length > budgets.max_chain_ops)
    reasons.push(`The chain exceeds the ${budgets.max_chain_ops}-operator budget.`);
  const known = ops.filter(Boolean);
  const arenaBytes = chainArenaBytes(known, budgets);
  if (arenaBytes > budgets.arena_bytes)
    reasons.push(`The chain needs ${arenaBytes} arena bytes of the ${budgets.arena_bytes} budget.`);
  const runtimeParameters = known.reduce((count, op) => count + op.params.length, 0);
  if (runtimeParameters > budgets.max_params)
    reasons.push(`The chain needs ${runtimeParameters} runtime parameters of the ${budgets.max_params} budget.`);
  return reasons;
}

/**
 * Validates the ordered operator chain against the catalog, collecting every
 * semantic finding rather than stopping at the first.
 * @returns {Map<string, Object>} Chain label -> catalog operator, for the
 *   entries whose operator the catalog knows.
 */
const validateChain = (chain, catalog, report, guard) => {
  array(chain, '$.descriptor.chain');
  const { budgets, rank, operators } = catalog;
  if (chain.length === 0) {
    report('EMPTY_CHAIN', '$.descriptor.chain', 'A chain needs at least one operator.');
    return new Map();
  }

  const known = new Map();
  const resolved = new Array(chain.length);
  const labels = new Set();
  chain.forEach((entry, index) => {
    const path = `$.descriptor.chain[${index}]`;
    guard(() => {
      exactKeys(entry, ['label', 'operator', 'source_morph'], ['label', 'operator'], path);
      if ('source_morph' in entry && typeof entry.source_morph !== 'boolean')
        fail('schema', 'INVALID_SOURCE_MORPH', `${path}.source_morph`, 'Expected a boolean.');
      label(entry.label, `${path}.label`);
      id(entry.operator, `${path}.operator`);
      if (entry.label.length > budgets.max_instance_id_length)
        report('BUDGET_EXCEEDED', `${path}.label`,
          `Label "${entry.label}" exceeds ${budgets.max_instance_id_length} characters.`);
      if (labels.has(entry.label))
        report('DUPLICATE_LABEL', `${path}.label`, `Duplicate chain label "${entry.label}".`);
      labels.add(entry.label);
      const operator = operators.get(entry.operator);
      if (!operator) {
        report('UNKNOWN_OPERATOR', `${path}.operator`,
          `The catalog carries no operator "${entry.operator}".`);
        return;
      }
      resolved[index] = operator;
      known.set(entry.label, operator);
    });
  });
  for (const reason of chainBudgetReasons(resolved, budgets))
    report('BUDGET_EXCEEDED', '$.descriptor.chain', reason);

  const first = resolved[0];
  if (first && first.input !== 'sphere')
    report('ENTRY_FAMILY', '$.descriptor.chain[0]',
      `A chain enters on the sphere carrier, not "${first.input}".`);
  const last = resolved[chain.length - 1];
  if (last && last.output !== 'color')
    report('EXIT_FAMILY', `$.descriptor.chain[${chain.length - 1}]`,
      `A chain exits on the color carrier, not "${last.output}".`);
  for (let index = 0; index + 1 < chain.length; ++index) {
    const out = resolved[index];
    const next = resolved[index + 1];
    if (next?.fragment_input && !suppliesFragment(out?.fragment_output, next.fragment_input))
      report('FRAGMENT_MISMATCH', `$.descriptor.chain[${index + 1}]`,
        `"${next.id}" requires ${next.fragment_input} fragments from the preceding operator.`);
    if (!out || !next || next.input === out.output) continue;
    const path = `$.descriptor.chain[${index + 1}]`;
    if (rank.get(next.input) < rank.get(out.output))
      report('FAMILY_ORDER', path,
        `"${chain[index + 1].operator}" steps back from the ${out.output} carrier to ${next.input}.`);
    else
      report('CARRIER_MISMATCH', path,
        `"${chain[index + 1].operator}" consumes ${next.input}, but the chain carries ${out.output}.`);
  }
  return known;
};

const validateParameterShape = (parameter, path) => {
  exactKeys(parameter,
    ['id', 'classification', 'storage', 'unit', 'domain', 'interpolation', 'default'],
    ['id', 'classification', 'storage', 'unit', 'domain', 'interpolation', 'default'], path);
  id(parameter.id, `${path}.id`);
  id(parameter.unit, `${path}.unit`);
  if (!CLASSIFICATIONS.has(parameter.classification))
    fail('schema', 'INVALID_CLASSIFICATION', `${path}.classification`, 'The field classification is invalid.');
  if (parameter.classification !== 'preset')
    fail('semantic', 'NON_PRESET_PARAMETER', `${path}.classification`, 'Continuous parameters must be classified as preset values.');
  if (parameter.storage !== 'binary32' && parameter.storage !== 'enum8')
    fail('semantic', 'UNSUPPORTED_STORAGE', `${path}.storage`, 'Parameter storage is binary32 or enum8.');
  object(parameter.domain, `${path}.domain`);
  if (parameter.storage === 'binary32') {
    exactKeys(parameter.domain, ['minimum', 'maximum'], ['minimum', 'maximum'], `${path}.domain`);
    if (!Number.isFinite(parameter.domain.minimum) || !Number.isFinite(parameter.domain.maximum) ||
        parameter.domain.minimum > parameter.domain.maximum)
      fail('semantic', 'INVALID_DOMAIN', `${path}.domain`, 'The parameter domain is invalid.');
  } else {
    exactKeys(parameter.domain, ['values'], ['values'], `${path}.domain`);
    const values = array(parameter.domain.values, `${path}.domain.values`);
    if (values.length < 2 || values.length > 256)
      fail('semantic', 'INVALID_ENUM_DOMAIN', `${path}.domain.values`, 'An enum8 domain needs 2 to 256 values.');
    const unique = new Set();
    values.forEach((value, valueIndex) => {
      id(value, `${path}.domain.values[${valueIndex}]`);
      if (unique.has(value))
        fail('semantic', 'DUPLICATE_ENUM_VALUE', `${path}.domain.values[${valueIndex}]`, `Duplicate enum value "${value}".`);
      unique.add(value);
    });
  }
  object(parameter.interpolation, `${path}.interpolation`);
  exactKeys(parameter.interpolation, ['kind', 'period', 'group'], ['kind'], `${path}.interpolation`);
  if (!INTERPOLATION_KINDS.has(parameter.interpolation.kind))
    fail('semantic', 'UNKNOWN_INTERPOLATION', `${path}.interpolation.kind`, 'The interpolation trait is unknown.');
  // A period is consulted only under SHORTEST_PERIODIC, and elsewhere is inert
  // yet still enters the descriptor digest.
  if (parameter.interpolation.kind !== 'SHORTEST_PERIODIC' && 'period' in parameter.interpolation)
    fail('schema', 'UNKNOWN_FIELD', `${path}.interpolation.period`, 'Only SHORTEST_PERIODIC interpolation carries a period.');
  if ((parameter.storage === 'enum8') !==
      (parameter.interpolation.kind === 'MIXED_ENUM'))
    fail('semantic', 'STORAGE_INTERPOLATION_MISMATCH', `${path}.interpolation.kind`, 'enum8 values require MIXED_ENUM and MIXED_ENUM requires enum8 storage.');
  if (parameter.interpolation.kind === 'SHORTEST_PERIODIC' &&
      !(Number.isFinite(parameter.interpolation.period) && parameter.interpolation.period > 0))
    fail('semantic', 'INVALID_PERIOD', `${path}.interpolation.period`, 'Periodic interpolation requires a positive period.');
  // A group id schedules staggered transitions under every kind, so it is well-
  // formedness checked wherever it appears; NORMALIZED_LINEAR also requires one.
  if (parameter.interpolation.kind === 'NORMALIZED_LINEAR' || 'group' in parameter.interpolation)
    id(parameter.interpolation.group, `${path}.interpolation.group`);
  validateStoredValue(parameter, parameter.default, `${path}.default`);
};

// A parameter id is <label>.<field>: the label must resolve to a chain entry
// and the field to that operator's catalog schema, with '.' exclusively the
// separator between the two.
const validateParameterBinding = (parameter, path, chainOperators, report) => {
  const segments = parameter.id.split('.');
  if (segments.length !== 2 ||
      !LABEL_PATTERN.test(segments[0]) || !LABEL_PATTERN.test(segments[1])) {
    report('UNBOUND_PARAMETER', `${path}.id`,
      `Parameter "${parameter.id}" is not a <label>.<field> binding.`);
    return;
  }
  const operator = chainOperators.get(segments[0]);
  if (!operator) {
    report('UNBOUND_PARAMETER', `${path}.id`,
      `Parameter "${parameter.id}" binds no chain entry labeled "${segments[0]}".`);
    return;
  }
  const field = operatorField(operator, segments[1]);
  if (!field) {
    report('UNBOUND_PARAMETER', `${path}.id`,
      `Operator "${operator.id}" declares no field "${segments[1]}".`);
    return;
  }
  if (Boolean(field.topology) !== (parameter.storage === 'enum8')) {
    report('ENUM_DOMAIN_MISMATCH', `${path}.storage`,
      `Field "${parameter.id}" is ${field.topology ? 'an enum8 topology' : 'a binary32'} field.`);
    return;
  }
  if (field.topology &&
      JSON.stringify(parameter.domain.values) !== JSON.stringify(field.values))
    report('ENUM_DOMAIN_MISMATCH', `${path}.domain.values`,
      `Field "${parameter.id}" must carry the catalog's enum values in order.`);
  if (!field.topology) {
    const domain = parameter.domain;
    if (Math.fround(domain.minimum) !== Math.fround(field.min) ||
        Math.fround(domain.maximum) !== Math.fround(field.max))
      report('SCALAR_DOMAIN_MISMATCH', `${path}.domain`,
        `Field "${parameter.id}" must carry the catalog's numeric domain.`);
    if (parameter.interpolation.kind === 'NORMALIZED_LINEAR')
      report('UNSUPPORTED_NORMALIZED_GROUP', `${path}.interpolation`,
        'The operator catalog does not expose normalized interpolation groups.');
    else if (parameter.interpolation.kind !== 'SNAP' && scalarCurve(parameter) !== field.curve)
      report('SCALAR_DOMAIN_MISMATCH', `${path}.interpolation`,
        `Field "${parameter.id}" must use the catalog's "${field.curve}" curve.`);
  }
};

const validateParameters = (parameters, limits, chainOperators, report, guard) => {
  array(parameters, '$.descriptor.parameters');
  if (parameters.length > limits.parameters)
    fail('schema', 'PARAMETER_LIMIT', '$.descriptor.parameters', 'The parameter limit was exceeded.');
  const seen = new Set();
  const groups = new Map();
  // Only a shape-validated parameter enters the map: every later pass reads
  // its fields unguarded.
  const validated = new Map();
  parameters.forEach((parameter, index) => {
    const path = `$.descriptor.parameters[${index}]`;
    guard(() => {
      validateParameterShape(parameter, path);
      if (seen.has(parameter.id))
        fail('semantic', 'DUPLICATE_PARAMETER', `${path}.id`, `Duplicate parameter ID "${parameter.id}".`);
      seen.add(parameter.id);
      if (parameter.interpolation.kind === 'NORMALIZED_LINEAR')
        groups.set(parameter.interpolation.group, (groups.get(parameter.interpolation.group) ?? 0) + 1);
      validateParameterBinding(parameter, path, chainOperators, report);
      validated.set(parameter.id, parameter);
    });
  });
  for (const [group, count] of groups)
    if (count < 2)
      report('INVALID_NORMALIZED_GROUP', '$.descriptor.parameters',
        `Normalized group "${group}" needs at least two fields.`);
  return validated;
};

const validateStoredValue = (parameter, value, path) => {
  if (parameter.storage === 'enum8') {
    if (typeof value !== 'string' || !parameter.domain.values.includes(value))
      fail('semantic', 'INVALID_ENUM_VALUE', path, `The value is outside parameter "${parameter.id}" options.`);
    return value;
  }
  if (!Number.isFinite(value))
    fail('semantic', 'NONFINITE_VALUE', path, 'Parameter values must be finite.');
  const stored = Math.fround(value);
  if (!Number.isFinite(stored))
    fail('semantic', 'BINARY32_OVERFLOW', path, 'The value is outside binary32 storage.');
  // The bounds are compared in binary32 too: a catalog bound the document
  // copied verbatim need not be float32-exact, and the rounded value would
  // then fall outside the unrounded domain.
  if (stored < Math.fround(parameter.domain.minimum) ||
      stored > Math.fround(parameter.domain.maximum))
    fail('semantic', 'VALUE_OUT_OF_RANGE', path, `The value is outside parameter "${parameter.id}" bounds.`);
  if (parameter.interpolation.kind === 'LOG_POSITIVE' && stored <= 0)
    fail('semantic', 'LOG_DOMAIN', path, 'Log-positive interpolation requires positive values.');
  return Object.is(stored, -0) ? 0 : stored;
};

const validatePathPolicies = (policies, parameters, report, guard) => {
  array(policies, '$.descriptor.path_policies');
  const seen = new Set();
  policies.forEach((policy, index) => {
    const path = `$.descriptor.path_policies[${index}]`;
    guard(() => {
      exactKeys(policy, ['id', 'kind', 'groups'], ['id', 'kind'], path);
      id(policy.id, `${path}.id`);
      if (seen.has(policy.id))
        fail('semantic', 'DUPLICATE_PATH_POLICY', `${path}.id`, `Duplicate path policy ID "${policy.id}".`);
      seen.add(policy.id);
      if (policy.kind !== 'PARALLEL' && policy.kind !== 'STAGGERED_ORDERED')
        fail('semantic', 'UNKNOWN_PATH_POLICY', `${path}.kind`, 'The path policy is unknown.');
      if (policy.kind !== 'STAGGERED_ORDERED' && 'groups' in policy)
        fail('schema', 'UNKNOWN_FIELD', `${path}.groups`, 'Only a staggered path carries groups.');
      if (policy.kind === 'STAGGERED_ORDERED') {
        const groups = array(policy.groups, `${path}.groups`);
        if (groups.length === 0)
          fail('semantic', 'EMPTY_PATH_POLICY', `${path}.groups`, 'A staggered path needs ordered groups.');
        const available = new Set([...parameters.values()].map((parameter) =>
          parameter.interpolation.group ?? parameter.id));
        const used = new Set();
        groups.forEach((group, groupIndex) => {
          id(group, `${path}.groups[${groupIndex}]`);
          if (!available.has(group) || used.has(group))
            fail('semantic', 'INVALID_PATH_GROUP', `${path}.groups[${groupIndex}]`, `Invalid path group "${group}".`);
          used.add(group);
        });
        if (used.size !== available.size)
          fail('semantic', 'INCOMPLETE_PATH_POLICY', `${path}.groups`, 'A staggered path must schedule every interpolation group.');
      }
    });
  });
  if (seen.size === 0)
    report('MISSING_PATH_POLICY', '$.descriptor.path_policies', 'At least one path policy is required.');
  return seen;
};

function departureIssue(edge) {
  const polar = polarSegue(edge.segue);
  if (!Number.isInteger(edge.duration) || edge.duration < 0 || edge.duration > MAX_TICK_COUNT)
    return { code: 'INVALID_DURATION', field: 'duration',
      message: `Transition duration must be a tick count in [0, ${MAX_TICK_COUNT}].` };
  if (polar && edge.duration > 0 && edge.duration < 5)
    return { code: 'INVALID_DURATION', field: 'duration', message: 'Crumble and Melt need at least five ticks or zero to snap.' };
  if (Object.hasOwn(edge, 'freeze_outgoing') &&
      (edge.segue === 'SNAP' || typeof edge.freeze_outgoing !== 'boolean'))
    return { code: 'INVALID_FREEZE_OUTGOING', field: 'freeze_outgoing',
      message: 'Freeze outgoing must be a boolean on a timed policy and omitted on Snap.' };
  for (const [field, segue] of [['noise', 'CRUMBLE'], ['viscosity', 'MELT']]) {
    if (!Object.hasOwn(edge, field)) continue;
    const value = edge[field];
    if (segue !== edge.segue || !Number.isFinite(value) || value < 0 || value > 1)
      return { code: 'INVALID_POLAR_CONTROL', field, message: `${field} must be in [0, 1] and applies only to ${segue}.` };
  }
  if (Object.hasOwn(edge, 'antialias') && (edge.segue !== 'CIRCLE' ||
      !Number.isFinite(edge.antialias) || edge.antialias < 0 || edge.antialias > 16))
    return { code: 'INVALID_CIRCLE_CONTROL', field: 'antialias',
      message: 'Antialias width must be in [0, 16] pixels and applies only to Circle.' };
}

const validatePresetBank = (bank, parameters, pathPolicies, report, guard) => {
  exactKeys(bank, ['schema_version', 'presets', 'edges', 'absent_edge_fallback', 'choreography'],
    ['schema_version', 'presets', 'edges', 'absent_edge_fallback', 'choreography'], '$.preset_bank');
  if (bank.schema_version !== 1)
    fail('schema', 'UNSUPPORTED_BANK_SCHEMA', '$.preset_bank.schema_version', 'Only preset-bank schema 1 is supported.');
  const presets = array(bank.presets, '$.preset_bank.presets');
  if (presets.length === 0)
    report('EMPTY_PRESET_BANK', '$.preset_bank.presets', 'A preset bank needs at least one preset.');
  const presetIds = new Set();
  presets.forEach((preset, index) => {
    const path = `$.preset_bank.presets[${index}]`;
    guard(() => {
      exactKeys(preset, ['preset_id', 'description', 'values'], ['preset_id', 'values'], path);
      id(preset.preset_id, `${path}.preset_id`);
      if (preset.description !== undefined && typeof preset.description !== 'string')
        fail('schema', 'INVALID_PRESET_TEXT', `${path}.description`, 'Expected a string for "description".');
      if (presetIds.has(preset.preset_id))
        fail('semantic', 'DUPLICATE_PRESET', `${path}.preset_id`, `Duplicate preset ID "${preset.preset_id}".`);
      presetIds.add(preset.preset_id);
      object(preset.values, `${path}.values`);
      for (const key of Object.keys(preset.values))
        if (!parameters.has(key))
          fail('semantic', 'UNKNOWN_PRESET_VALUE', `${path}.values.${key}`, `Unknown parameter "${key}".`);
      for (const [parameterId, parameter] of parameters) {
        if (!(parameterId in preset.values))
          fail('semantic', 'MISSING_PRESET_VALUE', `${path}.values.${parameterId}`, `Missing parameter "${parameterId}".`);
        validateStoredValue(parameter, preset.values[parameterId], `${path}.values.${parameterId}`);
      }
    });
  });

  const edgeKeys = new Set();
  array(bank.edges, '$.preset_bank.edges').forEach((edge, index) => {
    const path = `$.preset_bank.edges[${index}]`;
    guard(() => {
      exactKeys(edge, ['from', 'to', 'path_policy', 'easing', 'duration', 'segue', 'freeze_outgoing', 'noise', 'viscosity', 'antialias'],
        ['from', 'to', 'path_policy', 'easing', 'duration'], path);
      if (!presetIds.has(edge.from) || !presetIds.has(edge.to) || edge.from === edge.to)
        fail('semantic', 'INVALID_EDGE_ENDPOINT', path, 'A transition edge needs two distinct known presets.');
      const edgeKey = `${edge.from}>${edge.to}`;
      if (edgeKeys.has(edgeKey))
        fail('semantic', 'DUPLICATE_TRANSITION_EDGE', path, `Duplicate transition edge "${edgeKey}".`);
      edgeKeys.add(edgeKey);
      if (Object.hasOwn(edge, 'segue') && !segueKinds.has(edge.segue))
        fail('semantic', 'UNKNOWN_SEGUE', `${path}.segue`, 'The transition segue is unknown.');
      if (!pathPolicies.has(edge.path_policy))
        fail('semantic', 'UNKNOWN_EDGE_PATH', `${path}.path_policy`, 'The transition edge names an unknown path policy.');
      if (!PRESET_EASINGS.includes(edge.easing))
        fail('semantic', 'UNKNOWN_EASING', `${path}.easing`, 'The transition easing is unknown.');
      const issue = departureIssue(edge);
      if (issue) fail('semantic', issue.code, `${path}.${issue.field}`, issue.message);
    });
  });

  guard(() => {
    exactKeys(bank.absent_edge_fallback, ORIGINS, ORIGINS, '$.preset_bank.absent_edge_fallback');
    for (const origin of ORIGINS)
      if (bank.absent_edge_fallback[origin] !== 'SNAP' && bank.absent_edge_fallback[origin] !== 'REJECT')
        fail('semantic', 'INVALID_EDGE_FALLBACK', `$.preset_bank.absent_edge_fallback.${origin}`, 'The absent-edge fallback must be SNAP or REJECT.');
    exactKeys(bank.choreography, ['generated_order', 'dwell'], ['generated_order'], '$.preset_bank.choreography');
    const order = array(bank.choreography.generated_order, '$.preset_bank.choreography.generated_order');
    if (order.length !== presetIds.size || new Set(order).size !== presetIds.size ||
        order.some((presetId) => !presetIds.has(presetId)))
      fail('semantic', 'INVALID_GENERATED_ORDER', '$.preset_bank.choreography.generated_order', 'Generated order must contain every preset exactly once.');
    if (bank.choreography.dwell !== undefined) {
      const dwell = object(bank.choreography.dwell, '$.preset_bank.choreography.dwell');
      if (Object.keys(dwell).length !== presetIds.size ||
          Object.keys(dwell).some((presetId) => !presetIds.has(presetId)))
        fail('semantic', 'INVALID_DWELL', '$.preset_bank.choreography.dwell', 'Dwell must contain every preset exactly once.');
      for (const [presetId, duration] of Object.entries(dwell))
        if (!Number.isInteger(duration) || duration <= 0 || duration > MAX_TICK_COUNT)
          fail('semantic', 'INVALID_DWELL', `$.preset_bank.choreography.dwell.${presetId}`,
            `Dwell must be a tick count in [1, ${MAX_TICK_COUNT}].`);
    }
  });
};


// Native constants are pinned in tests/test_shader_chain.h.
const CURL_VECTOR_COMPONENT_MAX = 4;
const CURL_INTERVALS = { 'euler-1': 1, 'midpoint-2': 2, 'midpoint-4': 4 };

const admissibleParameters = (operator, value) => {
  if (operator.id === FRAGMENT_COORDINATE_OPERATOR) return Number.isInteger(value('repeats'));
  const f = Math.fround;
  if (operator.id === 'sphere.displace.potential.v1') {
    for (let term = 1; term <= 4; ++term) {
      if (value(`term-${term}-type`) !== 'mode') continue;
      const orders = ['zero', 'one', 'two', 'three', 'four', 'five', 'six', 'seven', 'eight'];
      const l = orders.indexOf(value(`term-${term}-l`)), m = orders.indexOf(value(`term-${term}-m`));
      if (l < 0 || m < 0 || m > l)
        return false;
    }
    return true;
  }
  if (operator.id === 'sphere.displace.rossby-haurwitz.v1') {
    const order = value('order');
    if (!['one', 'two', 'three', 'four', 'five', 'six', 'seven'].includes(order)) return false;
    return true;
  }
  if (operator.id === 'warp.curl-flow.v2') {
    const scale = value('scale'), strength = value('strength');
    const intervals = CURL_INTERVALS[value('integrator')];
    if (!Number.isFinite(scale) || !Number.isFinite(strength) || !intervals) return true;
    return f(f(f(f(scale) * Math.abs(f(strength))) * CURL_VECTOR_COMPONENT_MAX) / intervals) <= 0.5;
  }
  return true;
};

/**
 * Validates a version-2 chain document against the operator catalog.
 * Schema-phase malformation throws; semantic findings are collected and the
 * full list returned, so import surfaces every problem at once.
 * @returns {Object[]} Every semantic diagnostic, empty for a valid document.
 */
export function validateShaderDocument(document, options = {}) {
  const limits = { ...DEFAULT_LIMITS, ...(options.limits ?? {}) };
  const catalog = requireCatalog(options.catalog);
  const diagnostics = [];
  const report = (code, path, message) => diagnostics.push({
    severity: 'error', phase: 'semantic', code, path, message,
  });
  const guard = (call) => {
    try {
      call();
    } catch (error) {
      if (!(error instanceof ShaderDocumentError)) throw error;
      diagnostics.push(error.diagnostic());
    }
  };

  exactKeys(document,
    ['schema_version', 'catalog_version', 'document_id', 'effect_id', 'descriptor', 'preset_bank',
      'effect_metadata', 'product_metadata', 'study_metadata', 'extensions'],
    ['schema_version', 'catalog_version', 'document_id', 'descriptor', 'preset_bank'], '$');
  if (document.schema_version !== SHADER_DOCUMENT_SCHEMA_VERSION)
    fail('schema', 'UNSUPPORTED_DOCUMENT_SCHEMA', '$.schema_version',
      `Only Shader document schema ${SHADER_DOCUMENT_SCHEMA_VERSION} is supported.`);
  if (document.catalog_version !== OPERATOR_CATALOG_VERSION)
    fail('schema', 'UNSUPPORTED_CATALOG_SCHEMA', '$.catalog_version',
      `Only operator catalog ${OPERATOR_CATALOG_VERSION} is supported.`);
  id(document.document_id, '$.document_id');
  if ('effect_id' in document && document.effect_id !== null) id(document.effect_id, '$.effect_id');
  for (const field of ['effect_metadata', 'product_metadata', 'study_metadata', 'extensions'])
    if (field in document) object(document[field], `$.${field}`);
  if ('extensions' in document)
    for (const key of Object.keys(document.extensions))
      if (!key.startsWith('nonsemantic.'))
        fail('schema', 'UNKNOWN_EXTENSION', `$.extensions.${key}`, 'Only declared nonsemantic extensions may be ignored.');

  const descriptor = document.descriptor;
  exactKeys(descriptor,
    ['chain', 'parameters', 'path_policies', 'serialization'],
    ['chain', 'parameters', 'path_policies', 'serialization'], '$.descriptor');
  const chainOperators = validateChain(descriptor.chain, catalog, report, guard);
  const parameters = validateParameters(
    descriptor.parameters, limits, chainOperators, report, guard);
  const pathPolicies = validatePathPolicies(
    descriptor.path_policies, parameters, report, guard);
  guard(() => {
    exactKeys(descriptor.serialization, ['schema_version', 'fields'], ['schema_version', 'fields'], '$.descriptor.serialization');
    if (!Number.isInteger(descriptor.serialization.schema_version) || descriptor.serialization.schema_version <= 0)
      fail('semantic', 'INVALID_SERIALIZATION_VERSION', '$.descriptor.serialization.schema_version', 'Serialization schema version must be positive.');
    const fields = array(descriptor.serialization.fields, '$.descriptor.serialization.fields');
    fields.forEach((field, index) => id(field, `$.descriptor.serialization.fields[${index}]`));
    if (fields.length !== parameters.size || new Set(fields).size !== fields.length ||
        fields.some((field) => !parameters.has(field)))
      fail('semantic', 'INVALID_SERIALIZATION_FIELDS', '$.descriptor.serialization.fields',
        'Serialization fields must name every parameter exactly once.');
  });
  validatePresetBank(document.preset_bank, parameters, pathPolicies, report, guard);
  for (const entry of descriptor.chain) {
    const operator = chainOperators.get(entry?.label);
    if (!operator) continue;
    const defaults = (field) => parameters.get(`${entry.label}.${field}`)?.default ??
      operator.params.find((parameter) => parameter.id === field)?.default;
    if (!admissibleParameters(operator, defaults))
      report('INADMISSIBLE_PARAMETERS', '$.descriptor.parameters',
        `${entry.label}: parameter defaults fail the operator admission rule.`);
    document.preset_bank.presets.forEach((preset, index) => {
      const values = preset?.values;
      const effective = (field) => values && Object.hasOwn(values, `${entry.label}.${field}`)
        ? values[`${entry.label}.${field}`] : defaults(field);
      if (!admissibleParameters(operator, effective))
        report('INADMISSIBLE_PARAMETERS', `$.preset_bank.presets[${index}].values`,
          `${entry.label}: preset parameters fail the operator admission rule.`);
    });
  }
  descriptor.chain.forEach((entry, index) => {
    const reader = descriptor.chain[index + 1];
    const supply = FRAGMENT_SUPPLY[entry?.operator];
    if (!supply || !chainOperators.get(reader?.label)?.fragment_input) return;
    if (entry.source_morph)
      report('INVALID_SOURCE_MORPH', `$.descriptor.chain[${index}].source_morph`,
        'A source feeding fragments to the following field cannot morph.');
    const defaultOf = (label, field) => parameters.get(`${label}.${field}`)?.default ??
      chainOperators.get(label)?.params.find((parameter) => parameter.id === field)?.default;
    const check = (value, path) => {
      const required = reader.operator === FRAGMENT_COORDINATE_OPERATOR
        ? FRAGMENT_READS[value(reader.label, 'read')] : chainOperators.get(reader.label).fragment_input;
      if (!suppliesFragment(supply((field) => value(entry.label, field)), required))
        report('INADMISSIBLE_PARAMETERS', path,
          `${entry.label}: the selected output does not supply the ${reader.label} read.`);
    };
    check(defaultOf, '$.descriptor.parameters');
    document.preset_bank.presets.forEach((preset, presetIndex) => {
      const values = preset?.values;
      check((label, field) => values && Object.hasOwn(values, `${label}.${field}`)
        ? values[`${label}.${field}`] : defaultOf(label, field),
      `$.preset_bank.presets[${presetIndex}].values`);
    });
  });
  let edgeDistance = false;
  for (const entry of descriptor.chain) {
    const operator = chainOperators.get(entry?.label);
    if (!operator) continue;
    if (operator.input === 'sphere' && operator.output === 'plane')
      edgeDistance = operator.edge_distance_available;
    if (edgeDistance) continue;
    for (const field of operator.params) {
      if (!field.topology || !['coverage-mode', 'envelope'].includes(field.id)) continue;
      const parameterId = `${entry.label}.${field.id}`;
      const declaration = parameters.get(parameterId);
      if (['edge-fade', 'edge-fade-squared'].includes(declaration?.default))
        report('EDGE_DISTANCE_UNAVAILABLE', `$.descriptor.parameters[${descriptor.parameters.indexOf(declaration)}].default`,
          'Edge-fade requires an upstream projection with edge distance.');
      document.preset_bank.presets.forEach((preset, index) => {
        if (['edge-fade', 'edge-fade-squared'].includes(preset?.values?.[parameterId]))
          report('EDGE_DISTANCE_UNAVAILABLE', `$.preset_bank.presets[${index}].values.${parameterId}`,
            'Edge-fade requires an upstream projection with edge distance.');
      });
    }
  }
  return diagnostics;
}

const canonicalValue = (value) => {
  if (Array.isArray(value)) return value.map(canonicalValue);
  if (value !== null && typeof value === 'object') {
    // Null-prototype: an own "__proto__" key is copied, not applied.
    const result = Object.create(null);
    // Normalize alongside the member: the source object is keyed by the
    // unnormalized spelling, so a normalized key cannot index it.
    const entries = Object.keys(value)
      .map((key) => [key.normalize('NFC'), value[key]])
      .sort(([left], [right]) => codePointCompare(left, right));
    for (const [key, member] of entries) result[key] = canonicalValue(member);
    return result;
  }
  return typeof value === 'string' ? value.normalize('NFC') : value;
};

// Hand-serialized: JSON.stringify emits integer-like keys first in numeric
// order, whatever the object's own key order.
const stableJson = (value, space = '', depth = 0) => {
  const serialize = (member) => stableJson(member, space, depth + 1);
  const join = (members, open, close) => {
    if (members.length === 0) return `${open}${close}`;
    if (!space) return `${open}${members.join(',')}${close}`;
    const indent = space.repeat(depth + 1);
    return `${open}\n${indent}${members.join(`,\n${indent}`)}\n${space.repeat(depth)}${close}`;
  };
  if (Array.isArray(value))
    return join(value.map((member) => serialize(member) ?? 'null'), '[', ']');
  if (value !== null && typeof value === 'object') {
    const members = Object.keys(value)
      .map((key) => [key.normalize('NFC'), serialize(value[key])])
      .filter(([, json]) => json !== undefined)
      .sort(([left], [right]) => codePointCompare(left, right))
      .map(([key, json]) => `${JSON.stringify(key)}:${space ? ' ' : ''}${json}`);
    return join(members, '{', '}');
  }
  return JSON.stringify(typeof value === 'string' ? value.normalize('NFC') : value);
};

export function stableStringify(value) {
  return stableJson(value);
}

const quantizeParameter = (parameter) => {
  const domain = parameter.storage === 'enum8'
    ? { values: [...parameter.domain.values] }
    : {
        minimum: Math.fround(parameter.domain.minimum),
        maximum: Math.fround(parameter.domain.maximum),
      };
  const quantized = {
    ...parameter,
    domain,
    interpolation: {
      ...parameter.interpolation,
      ...(parameter.interpolation.period === undefined
        ? {} : { period: Math.fround(parameter.interpolation.period) }),
    },
  };
  return {
    ...quantized,
    default: validateStoredValue(
      quantized,
      parameter.default,
      `parameter.${parameter.id}.default`,
    ),
  };
};

// Chain order and labels are digest-bearing and keep document order;
// serialization fields are a set and sort with the parameters.
export function canonicalDescriptor(document) {
  const source = document.descriptor;
  const descriptor = {
    chain: source.chain.map(({ label, operator, source_morph }) => ({ label, operator,
      ...(supportsExplicitSourceMorph(operator) && source_morph ? { source_morph } : {}),
    })),
    parameters: source.parameters.map(quantizeParameter)
      .sort((a, b) => codePointCompare(a.id, b.id)),
    path_policies: [...source.path_policies].sort((a, b) => codePointCompare(a.id, b.id)),
    serialization: {
      ...source.serialization,
      fields: [...source.serialization.fields].sort(codePointCompare),
    },
  };
  return canonicalValue(descriptor);
}

/**
 * The descriptor reduced to what identifies the program: the canonical form
 * without `unit`, an editor display label the engine never reads.
 * @param {*} descriptor - A canonicalDescriptor() result.
 * @returns {*} The same descriptor with every parameter's unit removed.
 */
export function descriptorIdentity(descriptor) {
  return canonicalValue({
    ...descriptor,
    parameters: descriptor.parameters.map((parameter) => {
      const identity = { ...parameter };
      delete identity.unit;
      return identity;
    }),
  });
}

export function canonicalPresetBank(document, descriptor = canonicalDescriptor(document)) {
  const parameters = new Map(descriptor.parameters.map((parameter) => [parameter.id, parameter]));
  const bank = document.preset_bank;
  return canonicalValue({
    ...bank,
    presets: bank.presets.map((preset) => ({
      preset_id: preset.preset_id,
      ...(preset.description === undefined ? {} : {description: preset.description}),
      values: Object.fromEntries(Object.entries(preset.values).map(([parameterId, value]) => [
        parameterId,
        validateStoredValue(parameters.get(parameterId), value, `preset.${preset.preset_id}.${parameterId}`),
      ])),
    })).sort((a, b) => codePointCompare(a.preset_id, b.preset_id)),
    edges: [...bank.edges].sort((a, b) =>
      codePointCompare(`${a.from}>${a.to}`, `${b.from}>${b.to}`)),
  });
}

/** The whole document in canonical form: what the committed files carry. */
export function canonicalShaderDocument(document) {
  const descriptor = canonicalDescriptor(document);
  return canonicalValue({
    ...document,
    descriptor,
    preset_bank: canonicalPresetBank(document, descriptor),
  });
}

/** The canonical on-disk serialization of a current shader document. */
export function exportShaderDocumentJson(document) {
  return `${stableJson(canonicalShaderDocument(document), '  ')}\n`;
}

/**
 * Identity value of each affine part field a composed affine stage can
 * compile out; null for a field it ignores at any finite value.
 */
const AFFINE_COMPILED_OUT_IDENTITY = new Map([
  ['speed', null], ['rotation-rate', 0], ['translation-x', 0], ['translation-y', 0],
  ['scale-x', 1], ['scale-y', 1], ['shear', 0], ['repeat-cells', null],
  ['lattice-period', null],
]);

/**
 * Resolves a parameter that the selected modulation source or coverage
 * topology fixes in the compiled effect, or that a composed affine stage
 * compiles out.
 * @param {object} descriptor Validated chain descriptor.
 * @param {string} parameterId Chain parameter id.
 * @param {object} values Selected preset values.
 * @returns {{valid: boolean, expected: number, unregistered?: true}|null}
 *   `unregistered` marks a binding that holds only where the compiled build
 *   registers no control for the parameter.
 */
export function fixedDerivedBinding(descriptor, parameterId, values) {
  const dot = parameterId.indexOf('.');
  const affineSlot = descriptor?.chain?.find((entry) =>
    entry.label === parameterId.slice(0, dot));
  const affineField = parameterId.slice(dot + 1);
  if (dot > 0 && affineSlot?.operator?.startsWith('warp.affine.') &&
      AFFINE_COMPILED_OUT_IDENTITY.has(affineField)) {
    const identity = AFFINE_COMPILED_OUT_IDENTITY.get(affineField);
    const value = Math.fround(values[parameterId]);
    if (identity === null)
      return { expected: value, valid: Number.isFinite(value), unregistered: true };
    const valid = affineField.startsWith('translation-')
      ? Math.abs(value) < 0.5 : value === identity;
    return { expected: identity, valid, unregistered: true };
  }
  if (/\.pattern-(scale|speed|contrast)$/.test(parameterId)) {
    const label = parameterId.slice(0, parameterId.indexOf('.'));
    const slot = descriptor?.chain?.find((entry) => entry.label === label);
    if (slot?.operator === 'color.modulate.v1' &&
        ['directional-sine', 'sphere-interference', 'sphere-smooth-grid', 'displacement']
          .includes(values[`${label}.modulation-source`])) {
      const expected = Math.fround(values[parameterId]);
      return { expected, valid: Number.isFinite(expected) };
    }
  }
  if (parameterId.endsWith('.edge-width')) {
    const label = parameterId.slice(0, -'.edge-width'.length);
    const slot = descriptor?.chain?.find((entry) => entry.label === label);
    if (slot?.operator?.startsWith('sample.') &&
        ['none', 'weight', 'weight-squared'].includes(values[`${label}.coverage-mode`])) {
      const expected = Math.fround(values[parameterId]);
      return { expected, valid: Number.isFinite(expected) };
    }
  }
  return null;
}

const TILING_OUTPUT_MIGRATION = new Map([
  ['borders', 'edges'], ['face-type', 'faces'], ['tile-value', 'faces'],
]);
const LEGACY_KNOTWORK_COUNTS = new Map([['solid', 18], ['curve', 7], ['motif', 9]]);
// Solids whose edges exceed `SphereTilingEdgeStore` (core/render/pullback/composed_tiling.h).
const OVERSIZED_TILING_SOLIDS = [
  'truncated-icosahedron-ambo-relax-truncate33-hk64', 'truncated-icosidodecahedron-bevel5-relax-hk77',
  'truncated-icosahedron-ambo-relax-truncate001-hankin59', 'truncated-icosahedron-ambo-relax-truncate001-hankin73',
  'dodecahedron-hk35-ambo-hk62-ambo-relax-hk42', 'truncated-icosahedron-hk54-ambo-hk72',
  'icosahedron-snub-relax-truncate033-hankin62', 'icosahedron-truncate25-hk60-ambo-relax100-hk60',
];

/** @param {string} solid Solid id. @returns {boolean} Whether its edges fit the composed tiling store. */
export const supportsPromotedTilingSolid = solid => !OVERSIZED_TILING_SOLIDS.includes(solid);

const isSphericalRibbon = (operator) =>
  operator === KNOTWORK_OPERATOR || operator === 'sample.spherical-truchet.v1';

/** Updates superseded field declarations, selections and preset edges.
 * @param {Object} document Decoded shader document.
 * @param {Object} catalog Current operator catalog.
 * @returns {Object} Document with current field declarations. */
export function migrateLegacyShaderDocument(document, catalog) {
  const presets = document?.preset_bank?.presets;
  if (Array.isArray(presets) && presets.some((preset) => typeof preset?.display_name === 'string')) {
    document = structuredClone(document);
    for (const preset of document.preset_bank.presets)
      if (typeof preset?.display_name === 'string') delete preset.display_name;
  }
  const edges = document?.preset_bank?.edges;
  const hasCircleDither = (edge) => edge?.segue === 'CIRCLE' && Object.hasOwn(edge, 'dither');
  if (Array.isArray(edges) && edges.some(hasCircleDither)) {
    document = structuredClone(document);
    for (const edge of document.preset_bank.edges)
      if (hasCircleDither(edge)) delete edge.dither;
  }
  const declarations = document?.descriptor?.parameters;
  if (!Array.isArray(declarations) || !Array.isArray(document?.descriptor?.chain) ||
      !Array.isArray(catalog?.operators)) return document;
  const updates = [];
  const removed = new Map();
  for (const [index, parameter] of declarations.entries()) {
    if (typeof parameter?.id !== 'string') continue;
    const separator = parameter.id.lastIndexOf('.');
    if (separator < 0) continue;
    const label = parameter.id.slice(0, separator);
    const id = parameter.id.slice(separator + 1);
    if (id !== 'coverage-mode' && id !== 'axis-lambda' && id !== 'frame' &&
        id !== 'hemisphere' && id !== 'output' && id !== 'mapping-frequency' && id !== 'palette-mode' &&
        id !== 'material' && id !== 'line-softness' && !LEGACY_KNOTWORK_COUNTS.has(id)) continue;
    const slot = document.descriptor.chain.find((entry) => entry?.label === label);
    const operator = catalog.operators.find((entry) => entry && entry.id === slot?.operator);
    if (!Array.isArray(operator?.params)) continue;
    const field = operator.params.find((entry) => entry?.id === id);
    if (id === 'material' && isSphericalRibbon(operator.id) && !field)
      removed.set(parameter.id, parameter.interpolation?.group ?? parameter.id);
    const legacySoftnessMax = parameter.domain?.maximum;
    if (id === 'line-softness' && isSphericalRibbon(operator.id) &&
        parameter.domain?.minimum === 1 / 1024 &&
        (legacySoftnessMax === 0.25 || legacySoftnessMax === 1) &&
        parameter.interpolation?.kind === 'LOG_POSITIVE' && field?.min === 0 &&
        field?.max === 1 && field.curve === 'lerp') {
      const thicknessId = label + '.line-thickness';
      const thickness = declarations.find((entry) => entry?.id === thicknessId)?.default ??
        operator.params.find((entry) => entry?.id === 'line-thickness')?.default;
      const convert = (value, values) =>
        typeof value === 'number' && value >= parameter.domain.minimum && value <= legacySoftnessMax
          ? Math.min(1, value / (values?.[thicknessId] ?? thickness)) : NaN;
      const { interpolation } = declarationFromCatalogField(label, field, operator.id);
      updates.push({ index, domain: { minimum: field.min, maximum: field.max },
        interpolation: { ...parameter.interpolation, ...interpolation }, convert });
    }
    const oldCount = operator.id === KNOTWORK_OPERATOR ? LEGACY_KNOTWORK_COUNTS.get(id)
      : operator.id === 'colorize.generated-palette.v4' && id === 'palette-mode' ? 3 : undefined;
    if (oldCount && Array.isArray(field?.values) &&
        field.values.length > oldCount && JSON.stringify(parameter.domain?.values) ===
          JSON.stringify(field.values.slice(0, oldCount)))
      updates.push({ index, domain: { ...parameter.domain, values: [...field.values] } });
    if (id === 'coverage-mode' &&
        JSON.stringify(parameter.domain?.values) ===
          JSON.stringify(['none', 'weight', 'weight-squared', 'edge-fade']) &&
        JSON.stringify(field?.values) ===
          JSON.stringify(['none', 'weight', 'weight-squared', 'edge-fade', 'edge-fade-squared']))
      updates.push({ index, domain: { ...parameter.domain, values: [...field.values] } });
    if (id === 'frame' &&
        JSON.stringify(parameter.domain?.values) === JSON.stringify(['identity', 'spin-wander']) &&
        JSON.stringify(field?.values) ===
          JSON.stringify(['identity', 'spin-wander', 'spin-wander-tilted']))
      updates.push({ index, domain: { ...parameter.domain, values: [...field.values] } });
    if (id === 'hemisphere' && operator.id === 'project.gnomonic.v2' &&
        JSON.stringify(parameter.domain?.values) === JSON.stringify(['folded', 'front', 'back']) &&
        JSON.stringify(field?.values) === JSON.stringify(['folded', 'front', 'back', 'mirrored']))
      updates.push({ index, domain: { ...parameter.domain, values: [...field.values] } });
    if (id === 'output' && operator.id === TILING_OPERATOR &&
        JSON.stringify(parameter.domain?.values) === JSON.stringify([...TILING_OUTPUT_MIGRATION.keys()]) &&
        JSON.stringify(field?.values) === JSON.stringify(['edges', 'faces']))
      updates.push({ index, domain: { ...parameter.domain, values: [...field.values] },
        selections: TILING_OUTPUT_MIGRATION });
    if (id === 'axis-lambda' && operator?.id === 'sphere.lens.twist.v2' &&
        field?.curve === 'shortest-periodic' && parameter.interpolation?.kind === 'LINEAR' &&
        !('period' in parameter.interpolation)) {
      const { interpolation } = declarationFromCatalogField(label, field, operator.id);
      updates.push({ index, interpolation: { ...parameter.interpolation, ...interpolation } });
    }
    if (id === 'mapping-frequency' && operator?.id === 'colorize.generated-palette.v4' &&
        Math.fround(parameter.domain?.minimum) === 1 &&
        Math.fround(parameter.domain?.maximum) === 32 &&
        Math.fround(field?.min) === 0.125 && Math.fround(field?.max) === 32)
      updates.push({ index, domain: { ...parameter.domain, minimum: field.min } });
  }
  if (!updates.length && !removed.size) return document;
  const result = structuredClone(document);
  for (const { index, selections, convert, ...replacement } of updates) {
    const parameter = result.descriptor.parameters[index];
    Object.assign(parameter, replacement);
    if (convert) parameter.default = convert(parameter.default);
    if (selections?.has(parameter.default)) parameter.default = selections.get(parameter.default);
    if ((!selections && !convert) || !Array.isArray(result.preset_bank?.presets)) continue;
    for (const preset of result.preset_bank.presets) {
      const values = preset?.values;
      const value = values?.[parameter.id];
      if (convert && value !== undefined) values[parameter.id] = convert(value, values);
      if (selections?.has(value)) values[parameter.id] = selections.get(value);
    }
  }
  if (removed.size) {
    const descriptor = result.descriptor;
    descriptor.parameters = descriptor.parameters.filter((parameter) => !removed.has(parameter?.id));
    if (Array.isArray(descriptor.serialization?.fields))
      descriptor.serialization.fields = descriptor.serialization.fields.filter((id) => !removed.has(id));
    const groups = new Set(removed.values());
    for (const parameter of descriptor.parameters)
      groups.delete(parameter?.interpolation?.group ?? parameter?.id);
    for (const policy of Array.isArray(descriptor.path_policies) ? descriptor.path_policies : []) {
      if (policy?.kind !== 'STAGGERED_ORDERED' || !Array.isArray(policy.groups)) continue;
      policy.groups = policy.groups.filter((group) => !groups.has(group));
      if (!policy.groups.length) {
        policy.kind = 'PARALLEL';
        delete policy.groups;
      }
    }
    for (const preset of Array.isArray(result.preset_bank?.presets) ? result.preset_bank.presets : []) {
      if (preset?.values && typeof preset.values === 'object')
        for (const id of removed.keys()) delete preset.values[id];
    }
  }
  return result;
}

/** Updates superseded field values and removes retired fields in a runtime snapshot.
 * @param {Object} snapshot Decoded chain snapshot.
 * @returns {Object} Snapshot with current parameter values. */
export function migrateLegacyShaderSnapshot(snapshot) {
  if (!Array.isArray(snapshot?.chain) || !Array.isArray(snapshot?.parameters)) return snapshot;
  const outputs = new Set(snapshot.chain.filter((entry) => entry?.operator === TILING_OPERATOR)
    .map((entry) => `${entry.instance}.output`));
  const materials = new Set(snapshot.chain.filter((entry) => isSphericalRibbon(entry?.operator))
    .map((entry) => `${entry.instance}.material`));
  if (!outputs.size && !materials.size) return snapshot;
  return {
    ...snapshot,
    parameters: snapshot.parameters.filter((entry) => !materials.has(entry?.name))
      .map((entry) => entry?.value === 2 && outputs.has(entry.name)
        ? { ...entry, value: 1 } : entry),
  };
}

export function compileShaderDocument(source, options = {}) {
  try {
    const decoded = typeof source === 'string'
      ? parseShaderDocument(source, options.limits)
      : checkDecodedDocumentLimits(source, options.limits);
    const document = migrateLegacyShaderDocument(decoded, options.catalog);
    object(document, '$');
    const diagnostics = validateShaderDocument(document, options);
    if (diagnostics.length > 0) return { status: 'INVALID', diagnostics };
    const descriptor = canonicalDescriptor(document);
    const descriptor_json = stableStringify(descriptorIdentity(descriptor));
    const descriptor_digest = sha256Hex(descriptor_json);
    const preset_bank = canonicalPresetBank(document, descriptor);
    const preset_bank_json = stableStringify(preset_bank);
    const preset_bank_digest = sha256Hex(preset_bank_json);
    return {
      status: 'VALID',
      document,
      descriptor,
      descriptor_json,
      descriptor_digest,
      preset_bank,
      preset_bank_json,
      preset_bank_digest,
      diagnostics: [],
    };
  } catch (error) {
    if (!(error instanceof ShaderDocumentError)) throw error;
    return { status: 'INVALID', diagnostics: [error.diagnostic()] };
  }
}

// The effect registry: the hand-maintained table an export is matched against.
// Only the fields the digest-then-descriptor match reads are checked.
const requireRegistry = (registry) => {
  object(registry, 'registry');
  array(registry.effects, 'registry.effects');
  registry.effects.forEach((effect, index) => {
    const path = `registry.effects[${index}]`;
    object(effect, path);
    if (typeof effect.effect_id !== 'string')
      fail('schema', 'INVALID_EFFECT_ID', `${path}.effect_id`, 'Expected a string.');
    object(effect.descriptor, `${path}.descriptor`);
    array(effect.descriptor.parameters, `${path}.descriptor.parameters`);
    array(effect.capability_profiles ?? [], `${path}.capability_profiles`);
  });
  return registry.effects;
};

// Canonicalizes a hand-maintained entry like the compiled side; an entry too
// loose to canonicalize is compared as it stands.
const registryDescriptorIdentity = (descriptor) => {
  try {
    return stableStringify(descriptorIdentity(canonicalDescriptor({ descriptor })));
  } catch {
    return stableStringify(descriptorIdentity(descriptor));
  }
};

export function classifyExport(compiled, registry, capabilityProfile) {
  if (compiled.status !== 'VALID')
    return { kind: 'REJECTED', diagnostics: compiled.diagnostics };
  const matches = requireRegistry(registry).filter((effect) =>
    effect.descriptor_digest === compiled.descriptor_digest &&
    registryDescriptorIdentity(effect.descriptor) === compiled.descriptor_json);
  if (matches.length > 1)
    return {
      kind: 'REJECTED',
      diagnostics: [{ severity: 'error', phase: 'classification', code: 'AMBIGUOUS_EFFECT_MATCH',
        path: '$.descriptor', message: 'The descriptor matches more than one registered effect.' }],
    };
  if (matches.length === 0)
    return { kind: 'CREATE_EFFECT_CANDIDATE', descriptor_digest: compiled.descriptor_digest };
  const [effect] = matches;
  if (!(effect.capability_profiles ?? []).includes(capabilityProfile))
    return {
      kind: 'REJECTED',
      effect_id: effect.effect_id,
      diagnostics: [{ severity: 'error', phase: 'target', code: 'KNOWN_UNAVAILABLE',
        path: '$.effect_id', message: `Effect "${effect.effect_id}" is unavailable for "${capabilityProfile}".` }],
    };
  return { kind: 'ADD_PRESET_CANDIDATE', effect_id: effect.effect_id };
}

const clampUnit = (value) => value <= 0 ? 0 : value >= 1 ? 1 : value;

export function applyEasing(kind, progress) {
  if (!PRESET_EASINGS.includes(kind))
    fail('transition', 'UNKNOWN_EASING', '$.easing', `Unknown easing "${kind}".`);
  const t = clampUnit(Math.fround(progress));
  if (t === 0 || t === 1) return t;
  return Math.fround(clampUnit(easingCurves[kind](t)));
}

export function interpolateValue(parameter, from, to, progress, blend = false) {
  const a = validateStoredValue(parameter, from, `from.${parameter.id}`);
  const b = validateStoredValue(parameter, to, `to.${parameter.id}`);
  const t = Math.fround(progress);
  if (t <= 0) return a;
  if (t >= 1) return b;
  if (parameter.interpolation.kind === 'MIXED_ENUM')
    return blend && a !== b ? { from: a, to: b, mix: t } : a;
  switch (parameter.interpolation.kind) {
  case 'LINEAR':
    return Math.fround(a + Math.fround(Math.fround(b - a) * t));
  case 'LOG_POSITIVE':
    return Math.fround(Math.exp(Math.log(a) + (Math.log(b) - Math.log(a)) * t));
  case 'SHORTEST_PERIODIC': {
    const period = Math.fround(parameter.interpolation.period);
    const half = Math.fround(period * 0.5);
    let delta = Math.fround(b - a);
    if (delta <= -period || delta >= period) delta = Math.fround(delta % period);
    if (delta < -half) delta = Math.fround(delta + period);
    if (delta >= half) delta = Math.fround(delta - period);
    const value = Math.fround(a + Math.fround(delta * t));
    const minimum = Math.fround(parameter.domain.minimum);
    if (minimum !== 0 && value >= minimum && value <= Math.fround(minimum + period))
      return value;
    let offset = minimum === 0 ? value : Math.fround(value - minimum);
    if (offset <= -period || offset >= period) offset = Math.fround(offset % period);
    if (offset < 0) offset = Math.fround(offset + period);
    if (offset >= period) offset = 0;
    return minimum === 0 ? offset : Math.fround(minimum + offset);
  }
  case 'SNAP':
    // Progress is inside (0, 1) here: the start value holds until it reaches 1.
    return a;
  case 'NORMALIZED_LINEAR':
    return fail('transition', 'GROUP_REQUIRED', `parameter.${parameter.id}`, 'Normalized-linear fields must be evaluated as a complete group.');
  default:
    return fail('transition', 'UNKNOWN_INTERPOLATION', `parameter.${parameter.id}`, 'The interpolation trait is unknown.');
  }
}

export function interpolateNormalizedGroup(parameters, from, to, progress, epsilon = 1e-6) {
  const t = Math.fround(progress);
  if (t <= 0) return Object.fromEntries(parameters.map((parameter) =>
    [parameter.id, validateStoredValue(parameter, from[parameter.id], `from.${parameter.id}`)]));
  if (t >= 1) return Object.fromEntries(parameters.map((parameter) =>
    [parameter.id, validateStoredValue(parameter, to[parameter.id], `to.${parameter.id}`)]));
  const values = parameters.map((parameter) => {
    const a = validateStoredValue(parameter, from[parameter.id], `from.${parameter.id}`);
    const b = validateStoredValue(parameter, to[parameter.id], `to.${parameter.id}`);
    return Math.fround(a + Math.fround(Math.fround(b - a) * t));
  });
  const norm = Math.hypot(...values);
  if (norm <= epsilon)
    fail('transition', 'DEGENERATE_NORMALIZED_PATH', '$.transition', 'A normalized interpolation path reached the catalog epsilon.');
  return Object.fromEntries(parameters.map((parameter, index) =>
    [parameter.id, Math.fround(values[index] / norm)]));
}

function transitionSourceMorph(descriptor, operatorById, from, to, edge, evaluation) {
  for (const slot of descriptor.chain) {
    if (slot.operator !== PLANAR_SOURCE_OPERATOR &&
        !(supportsExplicitSourceMorph(slot.operator) && slot.source_morph))
      continue;
    const operator = operatorById.get(slot.operator);
    if (!operator) continue;
    const sourceFrom = {};
    const sourceTo = {};
    let distinct = false;
    for (const field of operator.params) {
      const id = `${slot.label}.${field.id}`;
      const a = from[id] ?? field.default;
      const b = to[id] ?? field.default;
      sourceFrom[id] = a;
      sourceTo[id] = b;
      if (field.id !== 'edge-width' && field.id !== 'weight-mode' &&
          field.id !== 'coverage-mode' && a !== b &&
          (isCatalogFieldLive(slot, field, from) || isCatalogFieldLive(slot, field, to)))
        distinct = true;
    }
    if (distinct) return {
      instance: slot.label, from: sourceFrom, to: sourceTo,
      evaluation, duration: edge.duration, easing: edge.easing,
    };
  }
  return undefined;
}

/** @typedef {{instance: string, from: Record<string, number|string>, to: Record<string, number|string>, mix: number}} ModulationMorph */

/** @returns {ModulationMorph[]} */
function transitionModulationMorphs(descriptor, operatorById, from, to, progressFor) {
  const morphs = [];
  for (const slot of descriptor.chain) {
    if (slot.operator !== 'color.modulate.v1') continue;
    const operator = operatorById.get(slot.operator);
    if (!operator) continue;
    const field = (id) => `${slot.label}.${id}`;
    const read = (values, id) => values[field(id)] ??
      operator.params.find(parameter => parameter.id === id)?.default;
    const fromPath = read(from, 'modulation-source') === 'displacement';
    const toPath = read(to, 'modulation-source') === 'displacement';
    if (fromPath === toPath ||
        read(from, 'modulation-evaluation') !== 'direct' ||
        read(to, 'modulation-evaluation') !== 'direct' ||
        read(from, 'modulation-mechanic') !== read(to, 'modulation-mechanic')) continue;
    const source = field('modulation-source');
    const endpoint = (values) => Object.fromEntries(operator.params.map(parameter => {
      const id = field(parameter.id);
      return [id, values[id] ?? parameter.default];
    }));
    const group = descriptor.parameters.find(parameter => parameter.id === source)?.interpolation.group ?? source;
    morphs.push({ instance: slot.label, from: endpoint(from), to: endpoint(to), mix: progressFor(group) });
  }
  return morphs;
}

const PALETTE_RECIPE_FIELDS = {
  'cycling-generated': ['palette-mode', 'palette-cycle-speed', 'palette-diversity', 'palette-contrast'],
  generated: ['palette-harmony', 'palette-hue', 'palette-spread', 'palette-lightness',
    'palette-lightness-curve', 'palette-lightness-range'],
  procedural: ['palette-name'],
  gradient: ['gradient-start-r', 'gradient-start-g', 'gradient-start-b',
    'gradient-middle-r', 'gradient-middle-g', 'gradient-middle-b',
    'gradient-end-r', 'gradient-end-g', 'gradient-end-b'],
  mutating: ['palette-name', 'palette-name-b', 'palette-mutation'],
};

const PALETTE_SELECTION_FIELDS = {
  'cycling-generated': ['palette-mode'],
  generated: ['palette-harmony', 'palette-lightness-curve'],
  procedural: ['palette-name'],
  mutating: ['palette-name', 'palette-name-b'],
};

/** @typedef {ModulationMorph} PaletteMorph */

/** @returns {PaletteMorph|undefined} */
function transitionPaletteMorph(descriptor, operatorById, from, to, progressFor) {
  const operatorId = 'colorize.generated-palette.v4';
  const slot = descriptor.chain.find(entry => entry.operator === operatorId);
  const operator = operatorById.get(operatorId);
  if (!slot || !operator) return undefined;
  const key = field => `${slot.label}.${field}`;
  const value = (values, field) => values[key(field)] ??
    operator.params.find(parameter => parameter.id === field)?.default;
  const outgoing = value(from, 'palette-type');
  const incoming = value(to, 'palette-type');
  const changed = outgoing !== incoming ? 'palette-type' :
    PALETTE_SELECTION_FIELDS[outgoing]?.find(field => value(from, field) !== value(to, field));
  if (!changed) return undefined;
  const fields = new Set([
    'palette-type', 'palette-chroma',
    ...(PALETTE_RECIPE_FIELDS[outgoing] ?? []), ...(PALETTE_RECIPE_FIELDS[incoming] ?? []),
  ]);
  const endpoint = values => Object.fromEntries(
    [...fields].map(field => [key(field), value(values, field)]));
  const id = key(changed);
  const group = descriptor.parameters.find(parameter => parameter.id === id)?.interpolation.group ?? id;
  return {instance: slot.label, from: endpoint(from), to: endpoint(to), mix: progressFor(group)};
}

/** Resolves an edge's explicit segue or its legacy compiled default. */
export function presetSegue(descriptor, edge) {
  if (Object.hasOwn(edge, 'segue')) {
    if (!segueKinds.has(edge.segue))
      fail('transition', 'UNKNOWN_SEGUE', '$.segue', `Unknown segue "${edge.segue}".`);
    return edge.segue;
  }
  return descriptor.chain.some(slot => slot.operator === TILING_OPERATOR || slot.operator === KNOTWORK_OPERATOR)
    ? 'FADE' : 'LERP';
}

/** Whether simulation stops during the outgoing portion of an edge. */
export function freezesOutgoing(descriptor, edge) {
  const segue = presetSegue(descriptor, edge);
  return edge.duration > 0 && segue !== 'SNAP' && (edge.freeze_outgoing ?? polarSegue(segue));
}

/** The authored grain noise or stream viscosity, with its policy default. */
export function polarControl(edge) {
  if (edge.segue === 'CRUMBLE') return edge.noise ?? 0.65;
  if (edge.segue === 'MELT') return edge.viscosity ?? 0.55;
}

export function evaluateTransition(descriptor, bank, fromId, toId, evaluation, catalog) {
  const edge = bank.edges.find((candidate) => candidate.from === fromId && candidate.to === toId);
  if (!edge)
    fail('transition', 'ABSENT_EDGE', '$.preset_bank.edges', `No transition edge exists from "${fromId}" to "${toId}".`);
  const issue = departureIssue(edge);
  if (issue) fail('transition', issue.code, `$.transition.${issue.field}`, issue.message);
  if (!Number.isInteger(evaluation) || evaluation < 0 || evaluation > edge.duration)
    fail('transition', 'INVALID_EVALUATION', '$.transition.evaluation', 'Evaluation must be an integer in [0, duration].');
  const fromPreset = bank.presets.find((preset) => preset.preset_id === fromId);
  const toPreset = bank.presets.find((preset) => preset.preset_id === toId);
  if (!fromPreset || !toPreset)
    fail('transition', 'INVALID_EDGE_ENDPOINT', '$.preset_bank.presets', 'A transition edge names a missing preset.');
  const from = fromPreset.values;
  const to = toPreset.values;
  const raw = edge.duration === 0 ? 1 : Math.fround(evaluation / edge.duration);
  const segue = edge.duration === 0 ? 'SNAP' : presetSegue(descriptor, edge);
  const sample = {
    from: fromId, to: toId, segue, freeze_outgoing: freezesOutgoing(descriptor, edge),
    evaluation, duration: edge.duration, raw_progress: raw,
  };
  if (polarSegue(segue)) {
    const incoming = Math.floor((edge.duration - 2) / 2);
    const clear = edge.duration - incoming;
    const adopted = evaluation >= clear;
    return {
      ...sample, adopted, easing: edge.easing, eased_progress: applyEasing(edge.easing, raw),
      ...(segue === 'CRUMBLE' ? { noise: polarControl(edge) } : { viscosity: polarControl(edge) }),
      opacity: evaluation === clear ? 0 : 1,
      height_scale: 1, values: { ...(adopted ? to : from) },
    };
  }
  const eased = segue === 'SNAP' ? raw : applyEasing(edge.easing, raw);
  if (segue === 'CIRCLE') {
    return {
      ...sample, adopted: evaluation === edge.duration, easing: edge.easing, eased_progress: eased,
      antialias: edge.antialias ?? 0,
      opacity: 1, height_scale: 1, values: { ...(evaluation === 0 ? from : to) },
    };
  }
  if (segue !== 'LERP') {
    const adopted = segue === 'SNAP' ? raw > 0 : eased >= 0.5;
    const envelope = Math.fround(Math.abs(1 - 2 * eased));
    return {
      ...sample, adopted, eased_progress: eased,
      ...(segue === 'COLLAPSE' ? { easing: edge.easing } : {}),
      opacity: segue === 'FADE' ? envelope : 1,
      height_scale: segue === 'COLLAPSE' ? envelope : 1,
      values: { ...(adopted ? to : from) },
    };
  }
  const policy = descriptor.path_policies.find((candidate) => candidate.id === edge.path_policy);
  if (!policy)
    fail('transition', 'UNKNOWN_EDGE_PATH', '$.descriptor.path_policies', 'A transition edge names a missing path policy.');
  const operatorById = new Map(catalog?.operators.map(operator => [operator.id, operator]));
  const slots = new Map(descriptor.chain.map(slot => [slot.label, slot]));
  const parameterGroups = new Map();
  for (const parameter of descriptor.parameters) {
    const group = parameter.interpolation.group ?? parameter.id;
    if (!parameterGroups.has(group)) parameterGroups.set(group, []);
    parameterGroups.get(group).push(parameter);
  }
  const progressFor = (group) => {
    if (policy.kind === 'PARALLEL') return eased;
    const index = policy.groups.indexOf(group);
    return Math.fround(clampUnit(eased * policy.groups.length - index));
  };
  const values = {};
  for (const [group, parameters] of parameterGroups) {
    if (parameters.some(parameter => parameter.interpolation.kind === 'NORMALIZED_LINEAR') &&
        parameters.some(parameter => parameter.interpolation.kind !== 'NORMALIZED_LINEAR'))
      fail('transition', 'MIXED_INTERPOLATION_GROUP', '$.descriptor.parameters',
        `Group "${group}" mixes normalized and scalar interpolation.`);
    const progress = progressFor(group);
    if (parameters[0].interpolation.kind === 'NORMALIZED_LINEAR')
      Object.assign(values, interpolateNormalizedGroup(parameters, from, to, progress));
    else {
      for (const parameter of parameters) {
        const [label, fieldId] = parameter.id.split('.');
        const slot = slots.get(label);
        const definition = operatorById.get(slot?.operator)?.params.find(field => field.id === fieldId);
        const a = from[parameter.id];
        const b = to[parameter.id];
        let mix = progress;
        if (definition && slot.operator === PLANAR_SOURCE_OPERATOR && raw > 0 && raw < 1) {
          const liveFrom = isCatalogFieldLive(slot, definition, from);
          const liveTo = isCatalogFieldLive(slot, definition, to);
          if (liveFrom !== liveTo) mix = liveTo ? 1 : 0;
        }
        values[parameter.id] = interpolateValue(parameter, a, b, mix, definition?.blend === true);
      }
    }
  }
  const sourceMorph = transitionSourceMorph(descriptor, operatorById, from, to, edge, evaluation);
  const modulationMorphs = transitionModulationMorphs(descriptor, operatorById, from, to, progressFor);
  const paletteMorph = transitionPaletteMorph(descriptor, operatorById, from, to, progressFor);
  if (raw > 0 && raw < 1) {
    // Mirror ColorModulation::interpolate (core/render/pullback/modulation.h):
    // hold source controls when topology, noise variant, or noise basis differs.
    for (const slot of descriptor.chain) {
      if (slot.operator !== 'color.modulate.v1') continue;
      const operator = operatorById.get(slot.operator);
      const key = (id) => `${slot.label}.${id}`;
      const read = (src, id) => src[key(id)] ??
        operator?.params.find(parameter => parameter.id === id)?.default;
      const topologyChanged = read(from, 'modulation-source') !== read(to, 'modulation-source') ||
        read(from, 'modulation-evaluation') !== read(to, 'modulation-evaluation');
      if (topologyChanged) {
        const adoptedTopology = read(values, 'modulation-source') === read(to, 'modulation-source') &&
          read(values, 'modulation-evaluation') === read(to, 'modulation-evaluation');
        const endpoint = adoptedTopology ? to : from;
        for (const parameter of descriptor.parameters) {
          const [label, fieldId] = parameter.id.split('.');
          if (label === slot.label && fieldId !== 'modulation-amount' &&
              Object.hasOwn(endpoint, parameter.id))
            values[parameter.id] = endpoint[parameter.id];
        }
        continue;
      }
      if (read(from, 'modulation-source') === 'noise' &&
          (read(from, 'pattern-noise-variant') !== read(to, 'pattern-noise-variant') ||
           read(from, 'pattern-noise-basis') !== read(to, 'pattern-noise-basis'))) {
        const adoptedNoise = read(values, 'pattern-noise-variant') === read(to, 'pattern-noise-variant') &&
          read(values, 'pattern-noise-basis') === read(to, 'pattern-noise-basis');
        const endpoint = adoptedNoise ? to : from;
        for (const fieldId of ['pattern-scale', 'pattern-speed', 'pattern-contrast',
          'pattern-noise-basis', 'pattern-noise-variant']) {
          const id = key(fieldId);
          if (Object.hasOwn(endpoint, id)) values[id] = endpoint[id];
        }
      }
    }
  }
  if (raw > 0 && raw < 1 && modulationMorphs.length) {
    const layer = modulationMorphs.at(-1);
    const id = `${layer.instance}.modulation-source`;
    const path = layer.from[id] === 'displacement' ? from : to;
    for (const slot of descriptor.chain) {
      const gate = `${slot.label}.path-length`;
      if (slot.operator === 'warp.affine.v4' && Object.hasOwn(path, gate))
        values[gate] = path[gate];
    }
  }
  return {
    ...(modulationMorphs.length ? { modulationMorphs } : {}),
    ...(paletteMorph ? { paletteMorph } : {}),
    ...sample, adopted: evaluation === edge.duration, opacity: 1, height_scale: 1, eased_progress: eased, values,
    ...(sourceMorph ? { sourceMorph } : {}),
  };
}

const LIVE_SURFACE_OPERATORS = new Set(['sphere.displace.symmetric.v2', 'sphere.displace.rossby-haurwitz.v1',
  'sphere.displace.ripple.v2', 'sphere.displace.potential.v1']);

/** Whether the compiled policy stores an enum instead of baking the choice. */
export function hasLiveComposedTopology(slot, field, catalog, { authoredTopology = false, authoredPalette = false, hasAuthoredAffine } = {}) {
  if (field === LIVE_TOPOLOGY_FIELD || slot.operator === 'color.modulate.v1') return true;
  if (slot.operator === 'colorize.generated-palette.v4' && field === 'phase-motion') return authoredPalette;
  if (slot.operator === 'colorize.generated-palette.v4' &&
      (field === 'mapping-gap-mode' || field === 'mapping-gap-profile')) return true;
  if (slot.operator === 'warp.affine.v4' && field === 'path-length') return hasAuthoredAffine?.(slot) ?? false;
  if (slot.operator === PLANAR_SOURCE_OPERATOR)
    return ['source', 'spiral-coordinate-system'].includes(field);
  if (slot.operator === 'sample.spiral.v3' && field === 'coordinate-system') return true;
  if (LIVE_SURFACE_OPERATORS.has(slot.operator) && catalog?.operators
    .find(operator => operator.id === slot.operator)?.params
    .some(parameter => parameter.id === field && parameter.topology)) return true;
  if (authoredPalette && slot.operator.startsWith('colorize.')) return true;
  if (!authoredTopology) return false;
  if (slot.operator === CUBED_SPHERE_OPERATOR && field === 'solid') return false;
  if (['sample.spherical-noise.v1', 'sample.spherical-cells.v1', 'sample.spherical-truchet.v1',
    KNOTWORK_OPERATOR, TILING_OPERATOR].includes(slot.operator)) return true;
  if (slot.operator.startsWith('sample.')) return ['basis', 'weight-mode', 'coverage-mode'].includes(field);
  if (slot.operator === 'warp.affine.v4') return field !== 'path-length';
  return slot.operator !== 'sphere.rotate.v2';
}

/** Promotion issues on the automatic departure of a preset. */
export function promotionDepartureDiagnostics(bank, presetId, descriptor) {
  const edges = bank.edges.filter(edge => edge.from === presetId);
  if (edges.length === 0 && bank.absent_edge_fallback.automatic !== 'SNAP')
    return [{ code: 'ABSENT_AUTOMATIC_EDGE', preset_id: presetId, message: 'Absent automatic edge must fall back to SNAP' }];
  const diagnostics = [];
  if (edges.length > 1)
    diagnostics.push({ code: 'MULTIPLE_DEPARTURES', preset_id: presetId, message: `Preset ${presetId} departs by several edges` });
  const order = bank.choreography.generated_order;
  const index = order.indexOf(presetId);
  for (const edge of edges) {
    const add = (code, message) => diagnostics.push({ code, message, from: edge.from, to: edge.to });
    if (index < 0 || edge.to !== order[(index + 1) % order.length])
      add('NON_SUCCESSOR_EDGE', `Preset ${presetId} edge does not target its successor`);
    const segue = presetSegue(descriptor, edge);
    const issue = departureIssue(edge);
    if (issue) add(issue.code, issue.message);
    if (segue === 'SNAP' || edge.duration === 0) continue;
    const tiling = descriptor.chain.find(slot => slot.operator === TILING_OPERATOR && !slot.source_morph);
    if (segue === 'LERP' && tiling) {
      const solid = id => bank.presets.find(preset => preset.preset_id === id)?.values[`${tiling.label}.solid`];
      if (solid(edge.from) !== solid(edge.to))
        add('TILING_LERP_SOLID', 'Tiling needs source morph to interpolate between different solids');
    }
    if (segue === 'LERP' && descriptor.path_policies.find(policy => policy.id === edge.path_policy)?.kind !== 'PARALLEL')
      add('NON_PARALLEL_PATH', `Unmapped path policy kind: ${edge.path_policy}`);
    if (!PRESET_EASINGS.includes(edge.easing))
      add('UNMAPPED_EASING', `Unmapped easing: ${edge.easing}`);
    if (edge.duration >= bank.choreography.dwell?.[presetId])
      add('DEPARTURE_OUTLASTS_DWELL', `Preset ${presetId}'s departure must be shorter than its dwell`);
  }
  return diagnostics;
}

/** Issues that prevent a valid workbench document from becoming a composed effect. */
export function promotionDiagnostics(document, { catalog, authoredTopology = false,
  authoredPalette = false, hasAuthoredAffine } = {}) {
  const { descriptor, preset_bank: bank } = document;
  const diagnostics = [];
  const colorize = descriptor.chain.find(slot => slot.operator === 'colorize.generated-palette.v4');
  if (colorize && !authoredPalette) {
    const parameterId = `${colorize.label}.phase-motion`;
    const defaultValue = descriptor.parameters.find(parameter => parameter.id === parameterId)?.default;
    const selections = [defaultValue, ...bank.presets.map(preset => preset.values[parameterId])];
    if (selections.some(value => value !== undefined && value !== 'sine'))
      diagnostics.push({ code: 'UNSUPPORTED_PALETTE_PHASE_MOTION', parameter_id: parameterId,
        message: 'Composed palettes require sine phase motion' });
  }
  const tiling = descriptor.chain.find(slot => slot.operator === TILING_OPERATOR);
  if (tiling) {
    if (!authoredTopology)
      diagnostics.push({ code: 'AUTHORED_TILING_TOPOLOGY', message: 'Tiling promotion requires authored topology' });
    for (const [field, supported, code] of [
      ['output', value => value === 'edges', 'UNSUPPORTED_TILING_OUTPUT'],
      ['solid', supportsPromotedTilingSolid, 'UNSUPPORTED_TILING_SOLID'],
    ]) {
      const parameterId = `${tiling.label}.${field}`;
      const defaultValue = descriptor.parameters.find(parameter => parameter.id === parameterId)?.default;
      const selections = [defaultValue, ...bank.presets.map(preset => preset.values[parameterId])];
      const unsupported = selections.find(value => value !== undefined && !supported(value));
      if (unsupported !== undefined)
        diagnostics.push({ code, parameter_id: parameterId,
          message: `Composed Tiling does not support ${field} ${unsupported}` });
    }
  }
  for (const slot of descriptor.chain.filter(slot => slot.operator === CUBED_SPHERE_OPERATOR)) {
    const parameterId = `${slot.label}.solid`;
    const defaultValue = descriptor.parameters.find(parameter => parameter.id === parameterId)?.default;
    const selections = [defaultValue, ...bank.presets.map(preset => preset.values[parameterId])];
    if (selections.some(value => value !== undefined && value !== 'cube'))
      diagnostics.push({ code: 'UNSUPPORTED_CUBED_SPHERE_SOLID', parameter_id: parameterId,
        message: 'Composed cubed-sphere projection requires the cube solid' });
  }
  const dwell = Object.values(bank.choreography.dwell ?? {});
  if (dwell.length === 0) {
    diagnostics.push({ code: 'MISSING_DWELL', message: 'Composed documents must declare choreography.dwell' });
  }
  const presets = new Map(bank.presets.map(preset => [preset.preset_id, preset]));
  const order = bank.choreography.generated_order;
  const varies = id => order.some(presetId =>
    presets.get(presetId).values[id] !== presets.get(order[0]).values[id]);
  const camera = descriptor.chain.find(slot => slot.operator === 'sphere.rotate.v2');
  if (camera && !authoredTopology && varies(`${camera.label}.spin-speed`))
    diagnostics.push({ code: 'NON_UNIFORM_CAMERA_SPIN', parameter_id: `${camera.label}.spin-speed`,
      message: 'Composed camera spin must be uniform' });
  for (const parameter of descriptor.parameters) {
    if (parameter.storage !== 'enum8' || !varies(parameter.id)) continue;
    const [label, field] = parameter.id.split('.');
    const slot = descriptor.chain.find(slot => slot.label === label);
    if (!hasLiveComposedTopology(slot, field, catalog, { authoredTopology, authoredPalette, hasAuthoredAffine }))
      diagnostics.push({ code: 'NON_UNIFORM_TOPOLOGY', parameter_id: parameter.id,
        message: `Composed topology must be uniform: ${parameter.id}` });
  }
  if (order.length > 1) {
    for (const presetId of order)
      diagnostics.push(...promotionDepartureDiagnostics(bank, presetId, descriptor));
  }
  const planar = descriptor.chain.find(slot => slot.operator === PLANAR_SOURCE_OPERATOR);
  if (planar && authoredTopology)
    diagnostics.push({ code: 'AUTHORED_PLANAR_TOPOLOGY', parameter_id: `${planar.label}.source`,
      message: 'Planar source morphs require a compiled source policy' });
  return diagnostics;
}

/** @param {string} value */
const titleWords = (value) => value.split('-')
  .map((part) => (part.length === 0 ? part : part[0].toUpperCase() + part.slice(1)))
  .join(' ');

/**
 * The control names a `<label>.<field>` document parameter id may resolve to
 * on a compiled effect, most specific first.
 *
 * Composed effects register display names off their parameter families, not
 * off document labels.
 *
 * @param {string} parameterId
 * @param {object} [descriptor] Validated chain descriptor.
 * @returns {string[]} The candidate control names.
 */
export function engineControlNames(parameterId, descriptor) {
  const dot = parameterId.indexOf('.');
  if (dot < 0) return [titleWords(parameterId)];
  const label = parameterId.slice(0, dot);
  const field = parameterId.slice(dot + 1);
  const words = titleWords(field);
  const slot = descriptor?.chain?.find((entry) => entry.label === label);
  if (slot?.operator === PLANAR_SOURCE_OPERATOR) {
    if (field === 'source') return [];
    const familyField = planarSourceField(field);
    if (familyField) {
      const key = `source_${familyField.family.replaceAll('-', '_')}`;
      const name = familyField.field === 'angle-speed' ? 'Source Angle Speed' : titleWords(familyField.field);
      return [`${key}.${familyField.field}`, `${key}.${name}`];
    }
  }
  if (slot?.operator === 'color.modulate.v1' &&
      /^(sine|interference|grid)-(frequency|speed)$/.test(field)) {
    const resource = slot.resource_key ?? label;
    const repeated = descriptor.chain.filter((entry) => entry.operator === slot.operator).length > 1;
    const name = field.endsWith('-frequency') ? 'Pattern Frequency' : 'Pattern Speed';
    return [resource === 'modulation' && !repeated ? name : `${resource}.${name}`];
  }
  if (slot?.operator === 'sphere.lens.twist.v2') {
    const resource = slot.resource_key ?? label;
    const repeated = descriptor.chain.filter((entry) => entry.operator === slot.operator).length > 1;
    const name = field === 'twist-angle' ? 'Twist Angle (rad)' : words;
    return [resource === 'lens' && !repeated ? name : `${resource}.${name}`];
  }
  if (slot?.operator === 'sphere.displace.ripple.v2') {
    const name = field === 'burst-rate' ? 'Burst Rate' : `Ripple ${words}`;
    const resource = slot.resource_key ?? label;
    const repeated = descriptor.chain.filter((entry) => entry.operator === slot.operator).length > 1;
    return [resource === 'surface' && !repeated ? name : `${resource}.${name}`];
  }
  if (slot?.operator === 'warp.vortex.v2') {
    const resource = slot.resource_key ?? ({warp: 'outer_warp',
      warp1: 'outer_warp', warp2: 'inner_warp'}[label] ?? label);
    const standard = resource === 'outer_warp' || resource === 'inner_warp';
    const repeated = descriptor.chain.filter((entry) => entry.operator === slot.operator).length > 1;
    const name = field === 'speed'
      ? standard ? `Planar Warp ${resource === 'outer_warp' ? 1 : 2} Speed` : 'Planar Warp Speed'
      : field === 'center-orbit-radius' ? 'Vortex Center Orbit' : `Vortex ${words}`;
    return [standard && !repeated ? name : `${resource}.${name}`];
  }
  if (label === 'warp1' || label === 'warp2') {
    const slot = `Planar Warp ${label === 'warp1' ? 1 : 2} ${words}`;
    if (['Rotation Rate', 'Scale X', 'Scale Y', 'Shear']
      .includes(words)) return [slot, `Affine ${words}`];
    if (['Radial Scale', 'Radial Phase', 'Angular Phase'].includes(words))
      return [slot, `Polar ${words}`];
    if (['Rotation', 'Cell X', 'Cell Y', 'Offset X', 'Offset Y'].includes(words))
      return [slot, `Mirror ${words}`];
    if (['Strength', 'Frequency', 'Field Angle', 'Scale', 'Vector Angle'].includes(words))
      return [slot, `Warp ${words}`];
    return [slot, words];
  }
  if (label === 'surface') return [`Surface Noise ${words}`];
  if (label === 'camera') return [`Camera ${words}`];
  if (label === 'sample' && field === 'angle-speed') return ['Source Angle Speed'];
  if (label === 'colorize' && field === 'value-opacity-low')
    return ['Opacity at Value 0'];
  if (label === 'colorize' && field === 'value-opacity-high')
    return ['Opacity at Value 1'];
  return [words];
}

/** Native control candidates for a document field and its declared resource. */
export function promotedControlNames(parameterId, descriptor, catalog = null) {
  const split = parameterId.indexOf('.');
  if (split < 0) return engineControlNames(parameterId, descriptor);
  const label = parameterId.slice(0, split);
  const field = parameterId.slice(split + 1);
  const slot = descriptor?.chain?.find((entry) => entry.label === label);
  const operator = catalog?.operators?.find((entry) => entry.id === slot?.operator);
  const schema = operator?.params?.find((entry) => entry.id === field);
  if (slot?.operator === PLANAR_SOURCE_OPERATOR) {
    const names = engineControlNames(parameterId, descriptor);
    if (field === 'source' || planarSourceField(field)) {
      if (!schema?.name || names.length === 0) return names;
      const key = names[0].slice(0, names[0].indexOf('.'));
      return [...new Set([`${key}.${schema.name}`, ...names])];
    }
  }
  const key = slot?.resource_key ?? (slot?.operator?.startsWith('sample.') ? 'source'
    : slot?.operator?.startsWith('project.') ? 'projection'
      : slot?.operator?.startsWith('colorize.') ? 'color'
        : slot?.operator?.startsWith('warp.') && ['warp', 'warp1', 'warp2'].includes(label)
          ? label === 'warp2' ? 'inner_warp' : 'outer_warp' : label);
  const title = field.split('-').map((part) => part[0]?.toUpperCase() + part.slice(1)).join(' ');
  const human = [schema?.name, title];
  const warpSpeed = field === 'speed' && slot?.operator?.startsWith('warp.')
    ? `Planar Warp ${key === 'outer_warp' ? '1 ' : key === 'inner_warp' ? '2 ' : ''}Speed` : null;
  if (warpSpeed) human.unshift(warpSpeed);
  if (field === 'edge-width' && slot?.operator?.startsWith('warp.')) human.unshift('Warp Edge Width');
  return [...new Set([`${key}.${field}`,
    ...human.filter(Boolean).map((name) => `${key}.${name}`),
    ...(warpSpeed ? [warpSpeed] : []), ...engineControlNames(parameterId, descriptor),
    parameterId, field, ...human.filter(Boolean)])];
}

/** Resolves a modulation field to its exact compiled resource identity.
 * @param {object} descriptor Validated chain descriptor.
 * @param {string} parameterId Canonical document parameter id.
 * @returns {{resource: string, id: string}|null} Typed binding or another family.
 */
export function documentModulationBinding(descriptor, parameterId) {
  const dot = parameterId.indexOf('.');
  if (dot < 0) return null;
  const label = parameterId.slice(0, dot);
  const slot = descriptor?.chain?.find((entry) => entry.label === label);
  return slot?.operator === 'color.modulate.v1'
    ? {resource: slot.resource_key ?? label, id: parameterId.slice(dot + 1)} : null;
}

/** The one topology field a composed effect leaves live, as a dropdown. */
export const LIVE_TOPOLOGY_FIELD = 'palette-mapping';

/**
 * Field segments a composed effect bakes into its build rather than
 * registering a control for: the catalog's topology parameters, which select
 * an operator's structural variant, less the one field left live.
 *
 * @param {*} catalog The engine operator catalog.
 * @returns {Set<string>} The field segments a fixed apply skips.
 */
export function bakedTopologyFields(catalog) {
  const fields = new Set();
  for (const operator of catalog?.operators ?? []) {
    for (const parameter of operator.params ?? []) {
      if (parameter.topology === true) fields.add(parameter.id);
    }
  }
  fields.delete(LIVE_TOPOLOGY_FIELD);
  return fields;
}

/**
 * Parameter ids a composed effect holds as a compile-time constant (AshCloud's
 * CAMERA_SPIN_RATE): the compiled build registers no control, so a fixed apply
 * has nothing to write.
 */
export const BAKED_CONSTANT_IDS = new Set(['camera.spin-speed']);
