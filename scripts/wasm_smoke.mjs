// Headless Node smoke test for the shipped WASM module.
//
// Drives every effect at every resolution and checks arena/stack high-water
// marks against capacity.
//
// Usage (from the Holosphere repo root, after a wasm build):
//   node scripts/wasm_smoke.mjs [path/to/holosphere_wasm.js] [--stack-only]
// Defaults to the wasm-release build output; override with the arg or WASM_JS.
import { SHADER_DOCUMENT_EFFECTS } from './composed_effect_roster.mjs';
import { pathToFileURL } from 'node:url';
import { join, isAbsolute } from 'node:path';
import { access, readFile } from 'node:fs/promises';
import {
  compilePatternDocuments,
  loadOperatorCatalog,
} from './pattern_documents.mjs';
import { compileShaderDocument, documentModulationBinding } from './shader_workbench.mjs';
import { verifyWasmPresetTransition } from './wasm_transition_parity.mjs';
import {
  bakedTopologyFields,
  darknessProblems,
  hyperLatticePatternProblems,
  paramStreamProblems,
  promotedBindingProblems,
  stackCreepBudget,
} from './wasm_smoke_predicates.mjs';

const DEFAULT_JS = 'build/wasm-release/holosphere_wasm.js';
const smokeArgs = process.argv.slice(2);
const stackOnly = smokeArgs.includes('--stack-only');
const jsArg = smokeArgs.find((arg) => arg !== '--stack-only') || process.env.WASM_JS || DEFAULT_JS;
const jsPath = isAbsolute(jsArg) ? jsArg : join(process.cwd(), jsArg);
const EXPECTED_OPERATOR_CATALOG = await loadOperatorCatalog();

/**
 * The promoted shader documents, each with the parameter ids its presets
 * carry. Studies without an `effect_id` are skipped.
 *
 * @returns {Promise<{document: string, effect: string, parameterIds: string[], presets: object[], descriptor?: object}[]>}
 */
async function promotedDocuments() {
  const documents = [];
  for (const { name, compiled }
    of await compilePatternDocuments(EXPECTED_OPERATOR_CATALOG)) {
    if (compiled.status !== 'VALID') {
      throw new Error(`patterns/${name} does not compile: ` +
        JSON.stringify(compiled.diagnostics));
    }
    const effect = compiled.document.effect_id;
    if (typeof effect !== 'string') continue;
    const ids = new Set();
    for (const preset of compiled.document.preset_bank.presets)
      for (const id of Object.keys(preset.values)) ids.add(id);
    documents.push({ document: `patterns/${name}`, effect, parameterIds: [...ids],
      presets: compiled.document.preset_bank.presets,
      descriptor: compiled.document.descriptor });
  }
  return documents;
}

// Shared CI/just smoke window; WASM_SMOKE_FRAMES overrides it for local runs.
const FRAMES_PER_EFFECT = Number(process.env.WASM_SMOKE_FRAMES ?? 120);

// stack_high_water_mark() saturates at capacity and under-reports, so the stack
// gates on an absolute byte budget as a creep tripwire, not a bound. The default
// is calibrated on the -O3 release build; debug builds override it via
// WASM_SMOKE_STACK_CEILING.
const STACK_HWM_CEILING_BYTES = Number(process.env.WASM_SMOKE_STACK_CEILING ?? 2048);
// Chain authoring carries a separate release-stack ceiling.
const CHAIN_STACK_HWM_CEILING_BYTES = 4096;

function checkFrameStack(stack, name, fail) {
  const ceiling = name === 'ShaderChain'
    ? Math.max(STACK_HWM_CEILING_BYTES, CHAIN_STACK_HWM_CEILING_BYTES)
    : STACK_HWM_CEILING_BYTES;
  const budget = stackCreepBudget(stack, ceiling);
  if (!stack) {
    fail(`${name}: getArenaMetrics() omits the stack region`);
  } else if (stack.high_water_mark === 0) {
    fail(`${name}: stack high-water mark is 0 (canary tracking is broken)`);
  } else if (!(stack.capacity > 0)) {
    fail(`${name}: stack capacity ${stack.capacity} is not positive`);
  } else if (stack.high_water_mark >= budget) {
    fail(`${name}: stack high-water mark ${stack.high_water_mark} of ` +
      `${stack.capacity} bytes exceeds the ${budget}-byte creep budget`);
  }
}

function checkInitStack(stack, fail) {
  const budget = stackCreepBudget(stack,
    Math.max(STACK_HWM_CEILING_BYTES, CHAIN_STACK_HWM_CEILING_BYTES));
  if (!stack) {
    fail('getArenaMetrics() omits the stack region');
  } else if (typeof stack.init_high_water_mark !== 'number') {
    fail('getArenaMetrics().stack omits init_high_water_mark');
  } else if (stack.init_high_water_mark === 0) {
    fail('init stack high-water mark is 0 (init canary tracking is broken)');
  } else if (stack.init_high_water_mark >= budget) {
    fail(`init-time stack high-water mark ${stack.init_high_water_mark} of ` +
      `${stack.capacity} bytes exceeds the ${budget}-byte creep budget`);
  }
}

function checkStartupStack(Module, fail) {
  const { HolosphereEngine, ResolutionSetResult, EffectSetResult } = Module;
  const resolutions = HolosphereEngine.getSupportedResolutions();
  if (resolutions.length === 0) fail('getSupportedResolutions() returned no resolutions');
  const engine = new HolosphereEngine();
  let rendered = 0;
  try {
    for (const [w, h] of resolutions) {
      const result = engine.setResolution(w, h);
      if (result !== ResolutionSetResult.RESIZED && result !== ResolutionSetResult.ALREADY_ACTIVE) {
        fail(`setResolution(${w}, ${h}) rejected a supported resolution`);
        continue;
      }
      const effects = Object.keys(engine.getEffectSizes());
      if (effects.length === 0) fail(`getEffectSizes() returned no effects at ${w}x${h}`);
      for (const name of effects) {
        if (engine.setEffect(name) !== EffectSetResult.INSTALLED) {
          fail(`setEffect("${name}") was rejected at ${w}x${h}`);
          continue;
        }
        engine.drawFrame();
        checkFrameStack(engine.getArenaMetrics().stack, name, fail);
        rendered++;
      }
    }
    checkInitStack(engine.getArenaMetrics().stack, fail);
  } finally {
    engine.delete();
  }
  console.log(`wasm_smoke: checked startup stack for ${rendered} effect/display combinations`);
}

// The tool pages' CSP forbids 'unsafe-eval', so the probe counts every runtime
// code generation for the whole run, from before the glue's module evaluation:
// `Function` as constructor or callee, and `eval` (replacing the global binding
// turns any glue `eval(s)` into an indirect call through this proxy).
function armDynamicExecProbe() {
  const RealFunction = globalThis.Function;
  const realEval = globalThis.eval;
  const probe = {
    calls: 0,
    firstSite: null,
    disarm: () => {
      globalThis.Function = RealFunction;
      globalThis.eval = realEval;
    },
  };
  const note = (what) => {
    probe.calls++;
    probe.firstSite ??= `${what}\n${new Error().stack}`;
  };
  globalThis.Function = new Proxy(RealFunction, {
    construct: (t, args, nt) => { note('new Function()'); return Reflect.construct(t, args, nt); },
    apply: (t, self, args) => { note('Function()'); return Reflect.apply(t, self, args); },
  });
  globalThis.eval = new Proxy(realEval, {
    apply: (t, self, args) => { note('eval()'); return Reflect.apply(t, self, args); },
  });
  return probe;
}

function chainCall(engine, method, ...args) {
  const bindings = engine.getShaderChainBindings();
  if (!bindings) throw new Error('Missing chain capability');
  try {
    return bindings[method](...args);
  } finally {
    bindings.delete();
  }
}

// main() lets a fatal precondition set exitCode and return, so buffered stdout
// flushes rather than being cut off by process.exit().
async function main(probe) {
  if (!Number.isInteger(STACK_HWM_CEILING_BYTES) || STACK_HWM_CEILING_BYTES <= 0) {
    console.error(`wasm_smoke: WASM_SMOKE_STACK_CEILING must be a positive integer, ` +
      `got "${process.env.WASM_SMOKE_STACK_CEILING}"`);
    process.exitCode = 1;
    return;
  }
  if (!Number.isInteger(FRAMES_PER_EFFECT) || FRAMES_PER_EFFECT <= 0) {
    console.error(`wasm_smoke: WASM_SMOKE_FRAMES must be a positive integer, ` +
      `got "${process.env.WASM_SMOKE_FRAMES}"`);
    process.exitCode = 1;
    return;
  }
  if (process.env.CI && FRAMES_PER_EFFECT < 120) {
    console.error('wasm_smoke: CI requires at least 120 frames per effect');
    process.exitCode = 1;
    return;
  }
  try {
    await access(jsPath);
  } catch {
    console.error(`wasm_smoke: module not found at ${jsPath}\n` +
      `Build it first (cmake --preset wasm-release && cmake --build --preset wasm-release) ` +
      `or pass the path as an argument.`);
    process.exitCode = 1;
    return;
  }

  let failures = 0;
  let parameterDefinitionsSeen = 0;
  const fail = (msg) => { console.error(`  FAIL: ${msg}`); failures++; };


  const { default: createHolosphereModule } = await import(pathToFileURL(jsPath));
  {
    let abortObserved = false;
    const failedModule = {
      wasmBinary: new Uint8Array([0]),
      printErr: () => {},
      onAbort() { abortObserved = this.HS_MODULE_DEAD === true; },
    };
    let aborted = false;
    try {
      await createHolosphereModule(failedModule);
    } catch (error) {
      aborted = error instanceof WebAssembly.RuntimeError;
    }
    if (!aborted || !abortObserved || !failedModule.HS_MODULE_DEAD)
      fail('abort did not mark the module dead before notifying its observer');
  }
  // Surface engine-side hs::log output and any abort() message.
  const Module = await createHolosphereModule({
    print: (s) => console.log(`[wasm] ${s}`),
    printErr: (s) => console.error(`[wasm:err] ${s}`),
  });

  if (stackOnly) {
    checkStartupStack(Module, fail);
    if (failures > 0) process.exitCode = 1;
    return;
  }

  {
    const source = await readFile(new URL('../patterns/grid_warp.shader.json', import.meta.url), 'utf8');
    const header = await readFile(new URL('../effects/GridWarp.h', import.meta.url), 'utf8');
    const document = compileShaderDocument(source, { catalog: EXPECTED_OPERATOR_CATALOG });
    const descriptorDigest = /DESCRIPTOR_DIGEST\s*=\s*"([a-f0-9]{64})"/.exec(header)?.[1];
    if (document.status !== 'VALID' || document.descriptor_digest !== descriptorDigest) {
      fail('preset-transition: GridWarp descriptor differs from its compiled policy');
    } else {
      try {
        const quiet = () => ({ print: () => {}, printErr: () => {} });
        const [compiled, interpreter] = await Promise.all([
          createHolosphereModule(quiet()), createHolosphereModule(quiet()),
        ]);
        const result = verifyWasmPresetTransition(compiled, interpreter, document, EXPECTED_OPERATOR_CATALOG);
        console.log(`  preset-transition: one GridWarp preset, ${result.frames} ShaderChain morph frames, Fade, Collapse, Crumble and Melt previews`);
        console.log(`  GridWarp instantaneous origin RGB16 peak ${result.originDifference}`);
      } catch (error) {
        fail(`preset-transition: ${error.message}`);
      }
    }
  }

  {
    const temporalEffects = [
      ...SHADER_DOCUMENT_EFFECTS,
      'SphericalHarmonics',
    ];
    const renderSamplingProbe = async (enabled, replace = false) => {
      const isolated = await createHolosphereModule({ print: () => {}, printErr: () => {} });
      let probe = new isolated.HolosphereEngine();
      if (replace) {
        probe.setTemporalSampling(false);
        probe.delete();
        probe = new isolated.HolosphereEngine();
      }
      try {
        if (enabled !== undefined) probe.setTemporalSampling(enabled);
        probe.setResolution(96, 20);
        const pixels = new Map();
        for (const effect of temporalEffects) {
          if (probe.setEffect(effect) !== isolated.EffectSetResult.INSTALLED)
            fail(`temporal sampling: could not install ${effect}`);
          for (let frame = 0; frame < 8; frame++) probe.drawFrame();
          pixels.set(effect, probe.getPixels().slice());
        }
        return pixels;
      } finally {
        probe.delete();
      }
    };
    const [flat, temporal, defaults, replacement] = await Promise.all([
      renderSamplingProbe(false), renderSamplingProbe(true),
      renderSamplingProbe(undefined), renderSamplingProbe(undefined, true),
    ]);
    for (const effect of temporalEffects) {
      const samples = temporal.get(effect);
      if (!flat.get(effect).some((value, index) => value !== samples[index]))
        fail(`temporal sampling: disabling column timing did not change ${effect}`);
      if (samples.some((value, index) => value !== defaults.get(effect)[index]))
        fail(`temporal sampling: default engine did not use column timing for ${effect}`);
      if (samples.some((value, index) => value !== replacement.get(effect)[index]))
        fail(`temporal sampling: replacement engine inherited disabled sampling for ${effect}`);
    }
  }

  {
    const isolated = await createHolosphereModule({ print: () => {}, printErr: () => {} });
    const victim = new isolated.HolosphereEngine();
    if (victim.setEffect('ShaderChain') !== isolated.EffectSetResult.INSTALLED) {
      fail('shader-chain: accessor-deletion probe could not install ShaderChain');
      victim.delete();
    } else {
      const entry = { operator: 'sphere.rotate.v2' };
      Object.defineProperty(entry, 'instance', { enumerable: true, get() {
        victim.delete();
        return 'camera';
      } });
      let trapped = false;
      try {
        chainCall(victim, 'setShaderChain', [entry]);
      } catch (error) {
        trapped = error instanceof WebAssembly.RuntimeError;
      }
      if (!trapped || !isolated.HS_MODULE_DEAD) {
        fail('shader-chain: accessor deletion did not propagate the module trap');
      }
    }
  }

  {
    const engine = new Module.HolosphereEngine();
    const palette = new Module.PaletteOps();
    const revoked = Proxy.revocable({}, {});
    revoked.revoke();
    const throwing = { get schemaVersion() { throw new Error('payload accessor'); } };
    try {
      for (let attempt = 0; attempt < 4096; ++attempt) {
        for (const input of [throwing, revoked.proxy]) {
          if (palette.compileAndBakeV4(input).status.code === Module.PaletteCompileCode.OK
              || palette.inspectV4(input).status.code === Module.PaletteCompileCode.OK) {
            fail('payload clone: malformed palette accepted');
          }
        }
      }
      {
        if (engine.setEffect('ShaderChain') !== Module.EffectSetResult.INSTALLED)
          fail('payload clone: failed to install ShaderChain');
        for (const input of [throwing, revoked.proxy]) {
          if (chainCall(engine, 'setShaderChain', input).code !== 'MALFORMED_PAYLOAD'
              || chainCall(engine, 'setShaderChainParameters', input) !== Module.ParamSetResult.MALFORMED_PAYLOAD) {
            fail('payload clone: malformed chain accepted');
          }
        }
        chainCall(engine, 'setShaderChain', []);
      }
      {
        for (const input of [throwing, revoked.proxy]) {
          if (chainCall(engine, 'restoreSnapshot', input)
              === Module.ChainSnapshotRestoreResult.APPLIED)
            fail('payload clone: malformed snapshot accepted');
        }
        const snapshot = chainCall(engine, 'getSnapshot');
        chainCall(engine, 'restoreSnapshot', snapshot);
      }
      {
        const branch = new Module.BranchGrowthSession(16);
        try {
          for (const method of ['regrow', 'setParams']) {
            for (const input of [throwing, revoked.proxy, { seed: 7, invalid() {} }, [], 7, 'x', false]) {
              if (branch[method](input) !== Module.ParamSetResult.MALFORMED_PAYLOAD)
                fail(`payload clone: branch ${method} accepted malformed controls`);
            }
            for (const input of [{ seed: 7 }, null, undefined]) {
              if (branch[method](input) !== Module.ParamSetResult.APPLIED)
                fail(`payload clone: branch ${method} refused valid controls`);
            }
          }
        } finally {
          branch.delete();
        }
      }
      {
        const result = Module.ParamSetResult;
        const controls = { seed: 0xffffffff, stroke: 'scan', lineWidth: 2.5 };
        if (engine.setBranchingParams(controls, true) !== result.NO_EFFECT
            || engine.getBranchingStats() !== null)
          fail('branching: accepted a write or reported counters outside ForkFest');
        for (const [w, h] of Module.HolosphereEngine.getSupportedResolutions()) {
          engine.setResolution(w, h);
          if (engine.setEffect('ForkFest') !== Module.EffectSetResult.INSTALLED) {
            fail('branching: could not install ForkFest');
            continue;
          }
          engine.setAnimationsPaused(false);
          for (const input of [throwing, revoked.proxy, null, []]) {
            if (engine.setBranchingParams(input, true) !== result.MALFORMED_PAYLOAD)
              fail('branching: accepted malformed controls');
          }
          if (engine.setBranchingParams({ lineWidth: 1e30 }, true) !== result.INADMISSIBLE
              || engine.getAnimationsPaused())
            fail('branching: out-of-range write accepted or changed the pause state');
          if (engine.setBranchingParams(controls, true) !== result.APPLIED
              || !engine.getAnimationsPaused())
            fail('branching: failed to lock preset animation on a valid edit');
          for (let i = 0; i < 4; ++i) engine.drawFrame();
          const growth = engine.getBranchingStats();
          if (!(growth?.liveNodes > 0 && growth.simTimeSec > 0 && growth.noisePhase > 0)
              || !engine.getPixels().some(Boolean))
            fail('branching: expected a lit frame with active growth');
          if (engine.setBranchingParams({ ...controls, lineWidth: 1 }, false) !== result.APPLIED
              || engine.getBranchingStats()?.simTimeSec !== growth?.simTimeSec
              || engine.getParameterDefinitions().find((def) => def.name === 'Width')?.value !== 1)
            fail('branching: live edit failed to preserve growth or update the effect');
          for (const edit of [controls, { jaggedness: 0.55 }]) {
            if (engine.setBranchingParams(edit, true) !== result.APPLIED
                || engine.getBranchingStats()?.simTimeSec !== 0
                || engine.getBranchingStats()?.noisePhase !== 0)
              fail('branching: regrow failed to restart both clocks');

            if (!engine.setDisplayCaps(2, 3))
              fail('branching: could not change display caps');
            const rebuilt = Array.from({ length: 4 }, () => {
              engine.drawFrame();
              return engine.getPixels().slice();
            });
            if (engine.setEffect('ForkFest') !== Module.EffectSetResult.INSTALLED
                || engine.setBranchingParams(edit, true) !== result.APPLIED)
              fail('branching: could not regrow the reference forest');
            for (const frame of rebuilt) {
              engine.drawFrame();
              const fresh = engine.getPixels();
              if (frame.length !== w * h * 3 || frame.some((value, i) => value !== fresh[i]))
                fail(`branching: display-cap rebuild changed growth for ${JSON.stringify(edit)}`);
            }
            if (!rebuilt.some((frame) => frame.some(Boolean)))
              fail('branching: display-cap rebuild rendered no lit pixels');
            if (!engine.setDisplayCaps(0, 0))
              fail('branching: could not reset display caps');
          }
        }
      }
      if (!palette.effectPresetsV4().length) fail('payload clone: palette became unusable');
    } finally {
      palette.delete();
      engine.delete();
    }
  }

  {
    const engine = new Module.HolosphereEngine();
    try {
      if (engine.setEffect('ShaderChain') !== Module.EffectSetResult.INSTALLED) {
        fail('batch-pause: could not install ShaderChain');
      } else {
        for (const paused of [false, true]) {
          engine.setAnimationsPaused(paused);
          const result = chainCall(engine, 'setShaderChainParameters', [
            { name: 'missing-parameter', value: 2 },
          ]);
          if (result !== Module.ParamSetResult.UNKNOWN_PARAM
              || engine.getAnimationsPaused() !== paused) {
            fail('batch-pause: rejected write changed the pause state');
          }
        }
        const method = 'setShaderChainDepartureParameters';
        const edge = {
          segue: 'LERP', from: 'a', to: 'b', freeze_outgoing: false, adopted: false,
          duration: 2, evaluation: 1, opacity: 1, height_scale: 1,
        };
        const writes = (value) => [{ name: 'sample.pattern-freq', value }];
        for (const field of ['duration', 'evaluation', 'opacity', 'height_scale']) {
          const submit = (value) => chainCall(engine, method, writes(2), { ...edge, [field]: value }, null, [], null);
          for (const value of [NaN, Infinity, -Infinity]) {
            if (submit(value) !== Module.ParamSetResult.NON_FINITE)
              fail(`departure: ${field}=${value} did not report NON_FINITE`);
          }
          if (submit(Number.MAX_VALUE) !== Module.ParamSetResult.INADMISSIBLE)
            fail(`departure: out-of-range ${field} did not report INADMISSIBLE`);
        }
        for (const palette of [null, { instance: 'colorize', from: {}, to: {}, mix: 0.5 }]) {
          const label = palette ? 'departure with palette' : 'departure without palette';
          const accepted = chainCall(engine, method, writes(2), edge, null, [], palette);
          if (accepted !== Module.ParamSetResult.APPLIED)
            fail(`${label}: explicit null did not omit the planar morph`);
          const current = Array.from(engine.getParamValues());
          const invalid = { invalid() {} };
          const refused = chainCall(engine, method, writes(3), edge, invalid, [], palette);
          if (refused !== Module.ParamSetResult.MALFORMED_PAYLOAD
              || Array.from(engine.getParamValues()).some((value, index) => value !== current[index])) {
            fail(`${label}: failed planar clone applied a partial preview`);
          }
        }
        const before = Array.from(engine.getParamValues());
        const malformedName = chainCall(engine, 'setShaderChainParameters', [
          { name: 'sample.pattern-freq', value: 2 },
          { name: 'sample.pattern-freq\0junk', value: 3 },
        ]);
        if (malformedName !== Module.ParamSetResult.UNKNOWN_PARAM
            || Array.from(engine.getParamValues()).some((value, index) => value !== before[index])) {
          fail('batch names: embedded NUL applied a prefix parameter or partial batch');
        }
        engine.setAnimationsPaused(false);
        const result = chainCall(engine, 'setShaderChainParameters', [
          { name: 'sample.pattern-freq', value: 2 },
        ]);
        if (result !== Module.ParamSetResult.APPLIED
            || engine.getAnimationsPaused() !== true) {
          fail('batch-pause: applied animated write did not publish pause state');
        }
        if (engine.setEffect('ShaderChain') !== Module.EffectSetResult.INSTALLED
            || engine.getAnimationsPaused() !== true) {
          fail('batch-pause: replacement lost the batch pause state');
        }
        const held = Array.from(engine.getParamValues());
        for (let frame = 0; frame < 20; ++frame) engine.drawFrame();
        if (Array.from(engine.getParamValues()).some((value, index) => value !== held[index])) {
          fail('batch-pause: replacement resumed paused parameters');
        }
      }
    } finally {
      engine.delete();
    }
  }

  // All-black effect/resolution passes, keyed "Name@WxH".
  const darkEffects = new Set();
  const sweptEffects = new Set();

  // Enumerated from the module (generated from HS_RESOLUTIONS).
  const RESOLUTIONS = Module.HolosphereEngine.getSupportedResolutions();
  if (!RESOLUTIONS || RESOLUTIONS.length === 0) {
    console.error('wasm_smoke: getSupportedResolutions() returned no resolutions');
    process.exitCode = 1;
    return;
  }
  if (RESOLUTIONS.length < 2) {
    console.error('wasm_smoke: at least two supported resolutions are required');
    process.exitCode = 1;
    return;
  }

  // RESIZED and ALREADY_ACTIVE both indicate the requested resolution is active.
  const RS = Module.ResolutionSetResult;
  const ES = Module.EffectSetResult;
  for (const outcome of ['RESIZED', 'ALREADY_ACTIVE', 'UNSUPPORTED']) {
    if (!RS || RS[outcome] === undefined) fail(`Module.ResolutionSetResult.${outcome} is not bound`);
  }
  for (const outcome of ['INSTALLED', 'UNKNOWN_EFFECT']) {
    if (!ES || ES[outcome] === undefined) fail(`Module.EffectSetResult.${outcome} is not bound`);
  }
  if (!RS || !ES) {
    console.error('wasm_smoke: result enums missing; every call below would misread');
    process.exitCode = 1;
    return;
  }
  const resolutionOk = (r) => r === RS.RESIZED || r === RS.ALREADY_ACTIVE;

  const engine = new Module.HolosphereEngine();
  try {
    for (const [w, h] of RESOLUTIONS) {
      if (!resolutionOk(engine.setResolution(w, h))) {
        fail(`setResolution(${w}, ${h}) rejected a supported resolution`);
        continue;
      }

      const sizes = engine.getEffectSizes();
      const names = Object.keys(sizes);
      if (names.length === 0) {
        fail(`getEffectSizes() returned no effects at ${w}x${h}`);
        continue;
      }
      console.log(`\n${w}x${h}: ${names.length} effects`);

      for (const name of names) {
        sweptEffects.add(name);
        if (engine.setEffect(name) !== ES.INSTALLED) {
          fail(`setEffect("${name}") was rejected at ${w}x${h}`);
          continue;
        }
        if (engine.getParameterDefinitions().length !== engine.getParamValues().length) {
          fail(`${name}: parameter definitions and values differ immediately after installation`);
        }
        if (name === 'HyperLattice') {
          const pattern = engine.getParameterDefinitions().find((d) => d.name === 'Pattern');
          const accepted = engine.setParameter('Pattern', 6);
          const acceptedValue = engine.getParameterDefinitions().find((d) => d.name === 'Pattern')?.value;
          const rejected = engine.setParameter('Pattern', 2);
          const rejectedValue = engine.getParameterDefinitions().find((d) => d.name === 'Pattern')?.value;
          for (const problem of hyperLatticePatternProblems({
            pattern, presetIds: Array.from(engine.getPresetIds()),
            accepted, acceptedValue, rejected, rejectedValue,
          }, Module.ParamSetResult)) fail(`${w}x${h}: ${problem}`);
          const presetCount = engine.getPresetCount();
          for (let preset = 0; preset < presetCount; preset++) {
            if (!engine.selectPreset(preset)) {
              fail(`${name}: selectPreset(${preset}) of ${presetCount} failed`);
              continue;
            }
            engine.drawFrame();
            if (!engine.getPixels().some((value) => value !== 0)) {
              fail(`${name}: preset ${preset} rendered no lit pixels at ${w}x${h}`);
            }
          }
          if (!engine.selectPreset(0)) {
            fail(`${name}: could not restore preset 0 after the preset sweep`);
          }
          engine.setAnimationsPaused(false);
        }
        for (let f = 0; f < FRAMES_PER_EFFECT; f++) engine.drawFrame();

        // getPixels() aliases WASM memory; a detached view reads zero-length.
        const px = engine.getPixels();
        const expected = w * h * 3;
        if (px.length !== expected) {
          fail(`${name}: getPixels() length ${px.length}, expected ${expected} ` +
            `(detached view or wrong stride)`);
        }
        const len = engine.getBufferLength();
        if (len !== expected) {
          fail(`${name}: getBufferLength() ${len}, expected ${expected}`);
        }

        const strobe = engine.strobeColumns();
        if (strobe !== true)
          fail(`${name}: strobeColumns() returned ${typeof strobe} "${strobe}", expected true`);

        let lit = false;
        for (let i = 0; i < px.length; i++) {
          if (px[i] !== 0) { lit = true; break; }
        }
        if (!lit) darkEffects.add(`${name}@${w}x${h}`);

        const m = engine.getArenaMetrics();
        for (const region of ['scratch_arena_a', 'scratch_arena_b', 'persistent_arena']) {
          if (!m[region] || !Number.isFinite(m[region].capacity) || m[region].capacity < 0)
            fail(`${name}: ${region} is missing or has an invalid capacity`);
        }
        for (const region of Object.keys(m)) {
          const { high_water_mark: hwm, lifetime_high_water_mark: lifetime, capacity } = m[region];
          if (hwm > capacity) {
            fail(`${name}: ${region} high-water mark ${hwm} exceeds capacity ${capacity}`);
          }
          // Arena entries carry both peaks; the stack entry has no lifetime
          // mark. A re-split can leave the lifetime figure above the current
          // capacity, so it is checked against the window, not against capacity.
          if (region === 'stack') continue;
          if (typeof lifetime !== 'number') {
            fail(`${name}: ${region} omits lifetime_high_water_mark`);
          } else if (lifetime < hwm) {
            fail(`${name}: ${region} lifetime high-water mark ${lifetime} is below the windowed ${hwm}`);
          }
        }
        checkFrameStack(m.stack, name, fail);

        // The two embind param streams must stay zippable and well-formed.
        const definitions = engine.getParameterDefinitions();
        if (Array.isArray(definitions)) parameterDefinitionsSeen += definitions.length;
        for (const problem of paramStreamProblems(definitions,
          engine.getParamValues())) {
          fail(`${name}: ${problem}`);
        }

        for (const [top, bottom] of [[2, 3], [0, 0]]) {
          const presetBeforeCaps = engine.getPresetIndex();
          const requestedBeforeCaps = engine.getParameterDefinitions()
            .filter((parameter) => !parameter.readonly)
            .map((parameter) => [parameter.name, parameter.requestedValue]);
          if (engine.setDisplayCaps(top, bottom) !== true)
            fail(`${name}: setDisplayCaps(${top}, ${bottom}) was rejected`);
          if (engine.getPresetIndex() !== presetBeforeCaps)
            fail(`${name}: display caps changed the preset index`);
          const restored = new Map(engine.getParameterDefinitions()
            .map((parameter) => [parameter.name, parameter.requestedValue]));
          for (const [parameter, requested] of requestedBeforeCaps) {
            if (restored.get(parameter) !== requested)
              fail(`${name}: display caps changed requested ${parameter}`);
          }
          engine.drawFrame();
        }

        if (name === 'Raymarch') {
          const fill = definitions.find((d) => d.name === 'Fill');
          if (!fill || engine.setParameter('Twist', 1) !== Module.ParamSetResult.APPLIED ||
              engine.getParameterDefinitions().find((d) => d.name === 'Twist')?.value !== 1) {
            fail(`Raymarch: cannot sweep Fill at Twist 1 at ${w}x${h}`);
            continue;
          }
          for (let i = 0; i <= 20; ++i) {
            const value = fill.min + (fill.max - fill.min) * i / 20;
            if (engine.setParameter('Fill', value) !== Module.ParamSetResult.APPLIED) {
              fail(`Raymarch: rejected Fill ${value} at ${w}x${h}`);
              break;
            }
            engine.drawFrame();
          }
        }
      }
    }

    if (parameterDefinitionsSeen === 0) fail('No effect exposed parameter definitions');

    for (const problem of darknessProblems({
      frames: FRAMES_PER_EFFECT,
      darkKeys: darkEffects,
    })) {
      fail(problem);
    }
    console.log(`\nall-black: ${darkEffects.size} of ${sweptEffects.size * RESOLUTIONS.length} ` +
      `effect/resolution passes rendered no lit pixel` +
      (darkEffects.size ? ` (${[...darkEffects].sort().join(', ')})` : ''));

    // ── Embind write seam: setResolution / setClip / setParameter ─────────────
    {
      const [w, h] = RESOLUTIONS[0];
      if (!resolutionOk(engine.setResolution(w, h))) {
        fail(`write-seam: setResolution(${w}, ${h}) rejected a supported size`);
      }
      // A repeat of the active size is the distinguished no-op, not a resize.
      if (engine.setResolution(w, h) !== RS.ALREADY_ACTIVE) {
        fail('write-seam: repeated setResolution did not report ALREADY_ACTIVE');
      }
      // An unsupported size reports UNSUPPORTED and keeps the prior state.
      if (engine.setResolution(1, 1) !== RS.UNSUPPORTED) {
        fail('write-seam: setResolution(1, 1) did not report UNSUPPORTED');
      }

      const effectNames = Object.keys(engine.getEffectSizes());
      if (effectNames.length === 0) {
        fail(`write-seam: no effects at ${w}x${h}`);
      } else {
        // A full-canvas band reports APPLIED, or FULL_FRAME_KEPT under
        // needs_full_frame(). Any out-of-range band reports INVALID_BOUNDS
        // regardless of the effect, which must stay distinct from NO_EFFECT: the
        // pool faults on the former only.
        const C = Module.ClipSetResult;
        for (const outcome of ['APPLIED', 'NO_EFFECT', 'INVALID_BOUNDS', 'FULL_FRAME_KEPT']) {
          if (!C || C[outcome] === undefined) fail(`Module.ClipSetResult.${outcome} is not bound`);
        }
        if (engine.setEffect(effectNames[0]) !== ES.INSTALLED) {
          fail(`write-seam: setEffect("${effectNames[0]}") failed`);
        } else {
          const full = engine.setClip(0, w, 0, h);
          if (full !== C.APPLIED && full !== C.FULL_FRAME_KEPT) {
            fail('write-seam: setClip in-range full canvas rejected');
          }
          for (const [what, bounds] of [
            ['a negative bound', [-1, w, 0, h]],
            ['x1 past the canvas width', [0, w + 1, 0, h]],
            ['y1 past the canvas height', [0, w, 0, h + 1]],
            ['an inverted (x0 > x1) band', [w, 0, 0, h]],
            ['a NaN bound', [NaN, w, 0, h]],
            ['a fractional bound', [0, w - 0.5, 0, h]],
            ['a bound past the i32 range', [0, 2 ** 32, 0, h]],
          ]) {
            if (engine.setClip(...bounds) !== C.INVALID_BOUNDS) {
              fail(`write-seam: setClip did not report INVALID_BOUNDS for ${what}`);
            }
          }
          // A resolution change tears the effect down, so the clip that follows
          // reports NO_EFFECT — a benign ordering state, not a bad-bounds fault.
          const [w2, h2] = RESOLUTIONS[RESOLUTIONS.length - 1];
          if (w2 !== w || h2 !== h) {
            if (engine.setResolution(w2, h2) !== RS.RESIZED) fail(`write-seam: setResolution(${w2}, ${h2}) did not report RESIZED`);
            if (engine.getPresetCount() !== 0 || engine.getPresetIndex() !== -1)
              fail('preset: an empty engine must report no selected preset');
            if (engine.setClip(0, w2, 0, h2) !== C.NO_EFFECT) {
              fail('write-seam: setClip with no effect set did not report NO_EFFECT');
            }
            if (engine.setResolution(w, h) !== RS.RESIZED) fail(`write-seam: setResolution(${w}, ${h}) did not report RESIZED`);
            if (engine.setEffect(effectNames[0]) !== ES.INSTALLED) {
              fail(`write-seam: setEffect("${effectNames[0]}") failed after the resolution round-trip`);
            }
          }
        }

        const R = Module.ParamSetResult;
        for (const reason of
             ['APPLIED', 'NO_EFFECT', 'UNKNOWN_PARAM', 'READONLY', 'NON_FINITE']) {
          if (!R || R[reason] === undefined) {
            fail(`write-seam: Module.ParamSetResult.${reason} is not bound`);
          }
        }

        if (engine.setParameter('definitely_not_a_param', 1) !== R.UNKNOWN_PARAM) {
          fail('write-seam: setParameter(unknown name) did not report UNKNOWN_PARAM');
        }

        // setParameter reports APPLIED even when it clamps, so the readback
        // proves the clamp; no drawFrame between, so animation cannot move it.
        let clampTested = false;
        const near = (a, b) => Number.isFinite(a) && Math.abs(a - b) <= 1e-3 * (1 + Math.abs(b));
        for (const name of effectNames) {
          if (engine.setEffect(name) !== ES.INSTALLED) continue;
          const defs = engine.getParameterDefinitions();
          if (!Array.isArray(defs)) continue;
          const t = defs.find((d) => typeof d.value === 'number' && !d.readonly &&
            Number.isFinite(d.min) && Number.isFinite(d.max) && d.max > d.min);
          if (!t) continue;
          const readBack = () => {
            const d = engine.getParameterDefinitions().find((e) => e.name === t.name);
            return d ? d.value : undefined;
          };
          const span = t.max - t.min;
          if (engine.setParameter(t.name, t.max + span + 1) !== R.APPLIED) {
            fail(`write-seam: setParameter("${t.name}", above max) was rejected`);
          } else if (!near(readBack(), t.max)) {
            fail(`write-seam: setParameter above max not clamped: read ${readBack()}, want ${t.max}`);
          }
          if (engine.setParameter(t.name, t.min - span - 1) !== R.APPLIED) {
            fail(`write-seam: setParameter("${t.name}", below min) was rejected`);
          } else if (!near(readBack(), t.min)) {
            fail(`write-seam: setParameter below min not clamped: read ${readBack()}, want ${t.min}`);
          }
          if (engine.setParameter(`${t.name}\0suffix`, t.max) !== R.UNKNOWN_PARAM) {
            fail('write-seam: setParameter(NUL-bearing name) did not report UNKNOWN_PARAM');
          } else if (!near(readBack(), t.min)) {
            fail(`write-seam: setParameter(NUL-bearing name) moved the value to ${readBack()}`);
          }
          // A non-finite write names its reason and leaves the value in place.
          if (engine.setParameter(t.name, NaN) !== R.NON_FINITE) {
            fail(`write-seam: setParameter("${t.name}", NaN) did not report NON_FINITE`);
          } else if (!near(readBack(), t.min)) {
            fail(`write-seam: setParameter(NaN) moved the value to ${readBack()}`);
          }
          console.log(`  write-seam: setParameter clamp on ${name}."${t.name}" [${t.min}, ${t.max}] OK`);
          clampTested = true;
          break;
        }
        if (!clampTested) {
          fail('write-seam: found no float param to exercise the setParameter clamp');
        }
        // A readonly param write names its reason; skipped if the roster
        // exposes none.
        let readonlyTested = false;
        for (const name of effectNames) {
          if (engine.setEffect(name) !== ES.INSTALLED) continue;
          const t = engine.getParameterDefinitions().find((d) => d.readonly);
          if (!t) continue;
          if (engine.setParameter(t.name, t.value) !== R.READONLY) {
            fail(`write-seam: setParameter(readonly "${t.name}") did not report READONLY`);
          }
          readonlyTested = true;
          break;
        }
        if (!readonlyTested) {
          console.log('  write-seam: no readonly param in the roster; READONLY untested');
        }
      }
      // The clamp probe picks its target by range, not by animation, and an
      // APPLIED write to an animated param latches the engine-wide pause, which
      // survives setEffect. Clear it so the state seam below starts unpaused.
      engine.setAnimationsPaused(false);
    }

    {
      const R = Module.ChainSnapshotRestoreResult;
      for (const alias of ['Shader', 'ShaderBall', 'ShaderWorkbench']) {
        if (engine.setEffect(alias) !== ES.UNKNOWN_EFFECT)
          fail(`chain-snapshot: retired effect ${alias} was accepted`);
      }
      if (engine.setEffect('ShaderChain') !== ES.INSTALLED)
        fail('chain-snapshot: ShaderChain failed');
      const bindings = engine.getShaderChainBindings();
      try {
        const chain = bindings.getSnapshot().chain;
        chain.splice(chain.findIndex(entry => entry.operator.startsWith('colorize.')), 0,
          { instance: 'probability', operator: 'field.coverage.probability.v1' });
        chain.push({ instance: 'modulation', operator: 'color.modulate.v1' });
        if (bindings.setShaderChain(chain).code !== 'APPLIED')
          fail('chain-snapshot: modulation layer failed');
        const saved = bindings.getSnapshot();
        if (!saved.runtime.some(entry => entry.kind === 'probability-clock-v1'))
          fail('chain-snapshot: probability frame clock missing');
        engine.drawFrame();
        const expected = Array.from(engine.getPixels());
        if (bindings.restoreSnapshot(saved) !== R.APPLIED)
          fail('chain-snapshot: own snapshot restore failed');
        engine.drawFrame();
        if (Array.from(engine.getPixels()).some((value, index) => value !== expected[index]))
          fail('chain-snapshot: restore changed the next frame');
        const invalid = structuredClone(saved);
        invalid.parameters[0].value = NaN;
        const before = JSON.stringify(bindings.getSnapshot());
        if (bindings.restoreSnapshot(invalid) !== R.INVALID_VALUE
            || JSON.stringify(bindings.getSnapshot()) !== before)
          fail('chain-snapshot: invalid restore disturbed state');
        for (const mutate of [
          (snapshot) => {
            snapshot.runtime.find(entry => entry.kind === 'probability-clock-v1').state.frame = -1;
          },
          (snapshot) => {
            snapshot.runtime.find(entry => entry.kind === 'probability-clock-v1').state.seed = 0.5;
          },
          (snapshot) => {
            snapshot.runtime.find(entry => entry.kind === 'probability-clock-v1').state.frame = 2 ** 32;
          },
          (snapshot) => { snapshot.modulation[0].recipe.version = 99; },
          (snapshot) => { snapshot.modulation[0].recipe.source = 99; },
          (snapshot) => {
            const clock = snapshot.runtime.find((entry) => entry.kind === 'modulation-clock-v1');
            clock.state.initialized = false;
            clock.state.phaseTurns = 0.25;
          },
          (snapshot) => {
            const clock = snapshot.runtime.find((entry) => entry.kind === 'modulation-clock-v1');
            clock.state.source = 1;
          },
        ]) {
          const malformed = structuredClone(saved);
          mutate(malformed);
          if (bindings.restoreSnapshot(malformed) !== R.INVALID_VALUE
              || JSON.stringify(bindings.getSnapshot()) !== before)
            fail('chain-snapshot: invalid pattern recipe or clock disturbed state');
        }
        const reentrant = { ...saved, get chain() {
          engine.setEffect('ShaderChain');
          return saved.chain;
        } };
        if (bindings.restoreSnapshot(reentrant) !== R.NOT_SHADER_CHAIN)
          fail('chain-snapshot: restore followed a replaced owner');
      } finally {
        bindings.delete();
      }
    }

    // ── ShaderChain authoring route ─────────────────────────────────────────
    // setShaderChain compiles synchronously: on APPLIED the param definitions
    // are rebuilt and the generation bumped before it returns.
    {
      let catalog = null;
      try {
        catalog = JSON.parse(Module.ShaderChainBindings.getShaderChainCatalog());
      } catch {
        fail('shader-chain: getShaderChainCatalog() is not valid JSON');
      }
      if (catalog) {
        if (JSON.stringify(catalog) !== JSON.stringify(EXPECTED_OPERATOR_CATALOG)) {
          fail('shader-chain: runtime operator catalog differs from scripts/engine_catalog.json — regenerate with: cmake --build --preset wasm-release --target regenerate_engine_catalog');
        }
        if (catalog.catalog_version !== 2) {
          fail(`shader-chain: catalog_version ${catalog.catalog_version}, expected 2`);
        }
        for (const key of ['max_chain_ops', 'arena_bytes', 'max_params',
          'max_instance_id_length', 'per_op_overhead_bytes',
          'per_param_name_bytes']) {
          if (!Number.isInteger(catalog.budgets?.[key]) || catalog.budgets[key] <= 0) {
            fail(`shader-chain: catalog budgets.${key} = ${catalog.budgets?.[key]}, ` +
              `expected a positive integer`);
          }
        }
        if (!Array.isArray(catalog.operators) || catalog.operators.length < 4) {
          fail(`shader-chain: catalog lists ${catalog.operators?.length} operators, expected >= 4`);
        }
      }

      const DEFAULT_CHAIN = [
        { instance: 'camera', operator: 'sphere.rotate.v2' },
        { instance: 'project', operator: 'project.stereographic.v2' },
        { instance: 'sample', operator: 'sample.grid.v4' },
        { instance: 'colorize', operator: 'colorize.generated-palette.v4' },
      ];

      if (engine.setEffect('MindSplatter') !== ES.INSTALLED
          || engine.getShaderChainBindings() !== null)
        fail('shader-chain: a fixed effect exposed a chain capability');

      if (engine.setEffect('ShaderChain') !== ES.INSTALLED) {
        fail('shader-chain: setEffect("ShaderChain") failed');
      } else {
        const applied = chainCall(engine, 'setShaderChain', DEFAULT_CHAIN);
        if (applied.code !== 'APPLIED' || applied.entryIndex !== -1) {
          fail(`shader-chain: default chain refused: ${applied.code}@${applied.entryIndex}`);
        }
        engine.drawFrame();
        const px = engine.getPixels();
        let lit = false;
        for (let i = 0; i < px.length; i++) {
          if (px[i] !== 0) { lit = true; break; }
        }
        if (!lit) fail('shader-chain: default chain rendered an all-black frame');

        const names = new Set(engine.getParameterDefinitions().map((d) => d.name));
        for (const want of ['camera.wander', 'project.singularity-fade',
          'sample.pattern-freq', 'sample.coverage-mode', 'colorize.palette-mode']) {
          if (!names.has(want)) fail(`shader-chain: definitions omit "${want}"`);
        }
        const coverage = engine.getParameterDefinitions().find(
          (d) => d.name === 'sample.coverage-mode');
        const coverageOptions = EXPECTED_OPERATOR_CATALOG.operators
          .find((operator) => operator.id === DEFAULT_CHAIN[2].operator)
          .params.find((parameter) => parameter.id === 'coverage-mode').values;
        if (!coverage || !Array.isArray(coverage.options) ||
            coverage.options.length !== coverageOptions.length) {
          fail(`shader-chain: sample.coverage-mode did not surface its ${coverageOptions.length} catalog enum options`);
        }

        // A re-chain bumps the generation and swaps the instance namespace.
        const g0 = engine.getParamGeneration();
        const rechain = chainCall(engine, 'setShaderChain', [
          { instance: 'camera2', operator: 'sphere.rotate.v2' },
          ...DEFAULT_CHAIN.slice(1),
        ]);
        if (rechain.code !== 'APPLIED') {
          fail(`shader-chain: re-chain refused: ${rechain.code}`);
        }
        if (engine.getParamGeneration() === g0) {
          fail('shader-chain: an APPLIED re-chain did not bump getParamGeneration()');
        }
        const renamed = new Set(engine.getParameterDefinitions().map((d) => d.name));
        if (!renamed.has('camera2.wander') || renamed.has('camera.wander')) {
          fail('shader-chain: re-chain did not swap the instance parameter namespace');
        }

        // A refusal names its code and entry and leaves the prior state whole.
        const g1 = engine.getParamGeneration();
        const refused = chainCall(engine, 'setShaderChain', [
          { instance: 'camera', operator: 'sphere.rotate.v999' },
          ...DEFAULT_CHAIN.slice(1),
        ]);
        if (refused.code !== 'UNKNOWN_OPERATOR' || refused.entryIndex !== 0) {
          fail(`shader-chain: unknown operator reported ${refused.code}@${refused.entryIndex}`);
        }
        if (engine.getParamGeneration() !== g1) {
          fail('shader-chain: a refused chain moved getParamGeneration()');
        }
        if (!new Set(engine.getParameterDefinitions().map((d) => d.name)).has('camera2.wander')) {
          fail('shader-chain: a refused chain disturbed the registered definitions');
        }
        engine.drawFrame();
        const after = engine.getPixels();
        let stillLit = false;
        for (let i = 0; i < after.length; i++) {
          if (after[i] !== 0) { stillLit = true; break; }
        }
        if (!stillLit) fail('shader-chain: render went black after a refused chain');

        // The boundary rejects malformed payloads without trapping.
        for (const [what, payload] of [
          ['a non-array payload', 42],
          ['a null entry', [null]],
          ['a non-string instance', [{ instance: 7, operator: 'sphere.rotate.v2' }]],
          ['a missing operator field', [{ instance: 'camera' }]],
        ]) {
          if (chainCall(engine, 'setShaderChain', payload).code !== 'MALFORMED_PAYLOAD') {
            fail(`shader-chain: ${what} did not report MALFORMED_PAYLOAD`);
          }
        }
        console.log('  shader-chain: catalog + setShaderChain apply/rebind/refusal/malformed OK');
      }
      engine.setAnimationsPaused(false);
    }

    // Stable effect and preset ids, independent of C++ names and array order.
    {
      if (engine.setEffect('mobius-grid') !== ES.INSTALLED) {
        fail('stable-identity: setEffect("mobius-grid") failed');
      } else {
        const ids = Array.from(engine.getPresetIds());
        if (ids.join(',') !== 'mobius-grid,mobius-grid-2') {
          fail(`stable-identity: unexpected Mobius preset IDs ${ids}`);
        }
        if (!engine.selectPresetById('mobius-grid-2') ||
            engine.getPresetIndex() !== 1) {
          fail('stable-identity: mobius-grid-2 selection failed');
        }
        if (engine.selectPresetById('missing-preset')) {
          fail('stable-identity: unknown preset was accepted');
        }
      }
      engine.setAnimationsPaused(false);
    }

    // ── Promoted documents bind to their compiled effect ─────────────────────
    // Promoted fields resolve through registered controls or typed document bindings.
    {
      const [w, h] = RESOLUTIONS[0];
      const documents = await promotedDocuments();
      const controls = new Map();
      const documentBindings = new Map();
      if (!resolutionOk(engine.setResolution(w, h))) {
        fail(`promoted-bindings: setResolution(${w}, ${h}) rejected a supported size`);
      } else {
        for (const { effect } of documents) {
          if (controls.has(effect)) continue;
          const installed = engine.setEffect(effect);
          if (installed !== ES.INSTALLED) {
            const outcome = Object.keys(ES).find((key) => ES[key] === installed);
            fail(`promoted-bindings: setEffect("${effect}") reported ` +
              `${outcome ?? installed} at ${w}x${h}`);
            continue;
          }
          controls.set(effect,
            new Set(engine.getParameterDefinitions().map((d) => d.name)));
          const snapshots = new Map();
          for (const document of documents.filter((entry) => entry.effect === effect))
            for (const preset of document.presets) {
              if (!engine.selectPresetById(preset.preset_id)) {
                fail(`promoted-bindings: could not select ${effect}/${preset.preset_id}`);
                continue;
              }
              const definitions = engine.getDocumentParameterDefinitions();
              snapshots.set(preset.preset_id, definitions);
              const generation = engine.getParamGeneration();
              for (const [id, value] of Object.entries(preset.values)) {
                const binding = documentModulationBinding(document.descriptor, id);
                const field = binding && definitions.find((entry) =>
                  entry.resource === binding.resource && entry.id === binding.id);
                if (!field || field.readonly) continue;
                const result = engine.setDocumentParameter(binding.resource, binding.id, value);
                const actual = engine.getDocumentParameterDefinitions().find((entry) =>
                  entry.resource === binding.resource && entry.id === binding.id)?.value;
                if (result !== Module.ParamSetResult.APPLIED || actual !== Math.fround(value))
                  fail(`promoted-bindings: ${effect}/${preset.preset_id}/${id} failed typed write/read`);
              }
              if (engine.getParamGeneration() !== generation)
                fail(`promoted-bindings: numeric writes rebound ${effect}'s GUI schema`);
            }
          documentBindings.set(effect, snapshots);
        }
      }
      for (const problem of promotedBindingProblems({
        documents,
        controls,
        documentBindings,
        catalog: EXPECTED_OPERATOR_CATALOG,
        bakedFields: bakedTopologyFields(EXPECTED_OPERATOR_CATALOG),
      })) {
        fail(`promoted-bindings: ${problem}`);
      }
      console.log(`  promoted-bindings: ${documents.length} documents checked ` +
        `against their compiled effect's controls`);

      engine.setEffect('millefiori');
      const typed = (resource, id) => engine.getDocumentParameterDefinitions()
        .find((entry) => entry.resource === resource && entry.id === id);
      const readNoise = typed('field', 'pattern-speed').value;
      const readGrid = typed('field', 'grid-speed').value;
      const results = Module.ParamSetResult;
      if (engine.setDocumentParameter('field', 'grid-speed', 0.03) !== results.APPLIED ||
          typed('field', 'grid-speed').value !== Math.fround(0.03) ||
          typed('field', 'pattern-speed').value !== readNoise)
        fail('document-parameters: grid-speed wrote the wrong source member');
      for (const [resource, id] of [['field', 'pattern-speed'],
        ['field', 'modulation-source'], ['modulate', 'grid-speed']]) {
        if (engine.setDocumentParameter(resource, id, 0) !== results.READONLY)
          fail(`document-parameters: ${resource}.${id} accepted a readonly write`);
      }
      if (engine.setDocumentParameter('field', 'pattern-speed', readNoise) !== results.READONLY)
        fail('document-parameters: a readonly no-op write reported success');
      if (engine.setDocumentParameter('missing', 'grid-speed', 0) !== results.UNKNOWN_PARAM ||
          engine.setDocumentParameter('field', 'missing', 0) !== results.UNKNOWN_PARAM ||
          engine.setDocumentParameter('field', 'grid-speed', NaN) !== results.NON_FINITE ||
          engine.setDocumentParameter('field', 'grid-frequency', -1) !== results.INADMISSIBLE ||
          typed('field', 'grid-speed').value !== Math.fround(0.03))
        fail('document-parameters: a refused write changed current state');
      engine.setDocumentParameter('field', 'grid-speed', readGrid);
      engine.setEffect('RingShower');
      if (engine.getDocumentParameterDefinitions().length !== 0 ||
          engine.setDocumentParameter('field', 'grid-speed', 0) !== results.UNKNOWN_PARAM)
        fail('document-parameters: effect replacement retained a stale resource');
      engine.setResolution(288, 144);
      engine.setEffect('millefiori');
      if (typed('field', 'grid-speed').value !== readGrid ||
          engine.setDocumentParameter('field', 'grid-speed', 0.04) !== results.APPLIED ||
          typed('field', 'grid-speed').value !== Math.fround(0.04))
        fail('document-parameters: resolution replacement did not bind current state');
      engine.setResolution(w, h);
      engine.setAnimationsPaused(false);
      console.log('  document-parameters: typed active writes, readonly recipes and replacement lifetime OK');

      for (const [effect, resource, id, value, slider] of [
        ['Involution', 'modulate', 'sine-axis-x', 0.25, true],
        ['Millefiori', 'field', 'grid-axis-y', 17.4, false],
      ]) {
        engine.setEffect(effect);
        if (slider && engine.setParameter(`${resource}.modulation-source`, 1) !== results.APPLIED)
          fail(`display-caps: ${effect} refused the modulation source edit`);
        const edited = slider
          ? engine.setParameter(`${resource}.${id}`, value)
          : engine.setDocumentParameter(resource, id, value);
        if (edited !== results.APPLIED)
          fail(`display-caps: ${effect} refused ${resource}.${id}`);
        const before = engine.getDocumentParameterDefinitions();
        for (const caps of [[2, 3], [0, 0]]) {
          if (!engine.setDisplayCaps(...caps))
            fail(`display-caps: ${effect} refused cap geometry`);
          if (JSON.stringify(engine.getDocumentParameterDefinitions()) !== JSON.stringify(before))
            fail(`display-caps: ${effect} lost edited modulation state`);
          engine.drawFrame();
        }
      }
      engine.setAnimationsPaused(false);
    }

    // ── Embind state seam: getParamGeneration / setAnimationsPaused ───────────
    {
      const effectNames = Object.keys(engine.getEffectSizes());
      if (effectNames.length === 0) {
        fail('state-seam: no effects to drive');
      } else {
        // The generation joins a definitions snapshot to a later value read: it
        // holds across frames, reads, param writes and rejected loads, and
        // advances on each accepted load. Settle any pending chain schema
        // refresh before measuring.
        engine.drawFrame();
        engine.getParameterDefinitions();
        engine.getParamValues();
        const g0 = engine.getParamGeneration();
        if (!Number.isInteger(g0) || g0 < 1) {
          fail(`state-seam: getParamGeneration() = ${g0}, expected a positive integer ` +
            `after the sweep's effect loads`);
        }
        engine.drawFrame();
        engine.getParameterDefinitions();
        engine.getParamValues();
        engine.setParameter('definitely_not_a_param', 1);
        if (engine.getParamGeneration() !== g0) {
          fail(`state-seam: getParamGeneration() moved ${g0} -> ` +
            `${engine.getParamGeneration()} without an effect load`);
        }
        if (engine.setEffect('definitely_not_an_effect') !== ES.UNKNOWN_EFFECT) {
          fail('state-seam: setEffect(unknown) did not report UNKNOWN_EFFECT');
        }
        if (engine.getParamGeneration() !== g0) {
          fail(`state-seam: a rejected setEffect bumped the generation to ` +
            `${engine.getParamGeneration()} (want ${g0})`);
        }
        for (let load = 1; load <= 2; load++) {
          const beforeLoad = engine.getParamGeneration();
          if (engine.setEffect(effectNames[0]) !== ES.INSTALLED) {
            fail(`state-seam: setEffect("${effectNames[0]}") failed`);
            break;
          }
          const afterLoad = engine.getParamGeneration();
          if (afterLoad <= beforeLoad) {
            fail(`state-seam: generation ${afterLoad} after load ` +
              `${load} did not advance past ${beforeLoad}`);
          }
          const definitions = engine.getParameterDefinitions();
          const values = engine.getParamValues();
          if (definitions.length !== values.length) {
            fail('state-seam: installed effect definitions and values differ in length');
          }
          if (engine.getParamGeneration() !== afterLoad) {
            fail('state-seam: reading installed effect parameters changed the generation');
          }
        }

        const [w, h] = RESOLUTIONS[1];
        const beforeResolution = engine.getParamGeneration();
        if (engine.setResolution(w, h) !== RS.RESIZED) {
          fail(`state-seam: setResolution(${w}, ${h}) did not report RESIZED`);
        } else {
          if (engine.getParamGeneration() !== beforeResolution + 1) {
            fail(`state-seam: resolution teardown left generation at ` +
              `${engine.getParamGeneration()}, expected ${beforeResolution + 1}`);
          }
          if (engine.getParameterDefinitions().length !== 0 ||
              engine.getParamValues().length !== 0) {
            fail('state-seam: resolution teardown left a non-empty parameter stream');
          }
          const noEffectGeneration = engine.getParamGeneration();
          if (engine.setResolution(w, h) !== RS.ALREADY_ACTIVE) {
            fail('state-seam: no-op setResolution did not report ALREADY_ACTIVE');
          }
          if (engine.getParamGeneration() !== noEffectGeneration) {
            fail('state-seam: no-op setResolution changed the generation');
          }
          if (engine.setEffect(effectNames[0]) !== ES.INSTALLED) {
            fail(`state-seam: setEffect("${effectNames[0]}") after resolution failed`);
          } else if (engine.getParamGeneration() <= noEffectGeneration) {
            fail(`state-seam: post-resolution load generation ` +
              `${engine.getParamGeneration()} did not advance past ${noEffectGeneration}`);
          }
        }

        // Pick the first effect whose animated params move over a frame window.
        // A manual animated write must engage pause, survive an effect reload,
        // and resume only after setAnimationsPaused(false).
        const animatedValues = () => engine.getParameterDefinitions()
          .filter((d) => d.animated).map((d) => d.value);
        const PAUSE_FRAMES = 20;
        const anyMoved = (before, after) => after.some((v, i) => v !== before[i]);
        let pauseTested = false;
        for (const name of effectNames) {
          if (engine.setEffect(name) !== ES.INSTALLED) continue;
          engine.drawFrame();
          const before = animatedValues();
          if (before.length === 0) continue;
          for (let f = 0; f < PAUSE_FRAMES; f++) engine.drawFrame();
          if (!anyMoved(before, animatedValues())) continue;

          const manual = engine.getParameterDefinitions().find((d) => d.animated);
          if (engine.setParameter(manual.name, manual.value) !==
              Module.ParamSetResult.APPLIED) {
            fail(`state-seam: manual animated write on ${name}.${manual.name} failed`);
          }
          if (engine.getAnimationsPaused() !== true) {
            fail(`state-seam: an animated write on ${name}.${manual.name} left ` +
              'getAnimationsPaused() false — the implicit pause is unreadable');
          }
          const held = animatedValues();
          for (let f = 0; f < PAUSE_FRAMES; f++) engine.drawFrame();
          const stillHeld = animatedValues();
          const moved = stillHeld.filter((v, i) => v !== held[i]).length;
          if (moved > 0) {
            fail(`state-seam: setAnimationsPaused(true) on ${name} left ${moved} ` +
              `animated param(s) moving`);
          }

          if (engine.setEffect(name) !== ES.INSTALLED) {
            fail(`state-seam: setEffect("${name}") while paused failed`);
            break;
          }
          const reloadedHeld = animatedValues();
          for (let f = 0; f < PAUSE_FRAMES; f++) engine.drawFrame();
          if (anyMoved(reloadedHeld, animatedValues())) {
            fail(`state-seam: setEffect("${name}") lost the paused state`);
          }
          if (engine.getAnimationsPaused() !== true) {
            fail(`state-seam: setEffect("${name}") left getAnimationsPaused() false ` +
              'while the effect was still frozen');
          }

          engine.setAnimationsPaused(false);
          for (let f = 0; f < PAUSE_FRAMES; f++) engine.drawFrame();
          if (!anyMoved(reloadedHeld, animatedValues())) {
            fail(`state-seam: setAnimationsPaused(false) on ${name} did not resume animation`);
          }
          if (engine.getAnimationsPaused() !== false) {
            fail(`state-seam: setAnimationsPaused(false) on ${name} left ` +
              'getAnimationsPaused() true');
          }
          console.log(`  state-seam: paramGeneration + setAnimationsPaused freeze/resume on ${name} OK`);
          pauseTested = true;
          break;
        }
        if (!pauseTested) {
          fail('state-seam: no effect had a moving animated param to exercise ' +
            'setAnimationsPaused');
        }
      }
    }

    // ── Pole LOD seam: setPoleLod / getPoleLod ────────────────────────────────
    {
      const effectNames = Object.keys(engine.getEffectSizes());
      if (effectNames.length === 0) {
        fail('pole-lod: no effects to drive');
      } else if (engine.setEffect(effectNames[0]) !== ES.INSTALLED) {
        fail(`pole-lod: setEffect("${effectNames[0]}") failed`);
      } else {
        const original = engine.getPoleLod();
        if (!Number.isFinite(original) || original < 0) {
          fail(`pole-lod: getPoleLod() = ${original}, expected a finite non-negative default`);
        }
        try {
          // 1.5 is exact in float32, so the readback needs no epsilon.
          engine.setPoleLod(1.5);
          if (engine.getPoleLod() !== 1.5) {
            fail(`pole-lod: getPoleLod() = ${engine.getPoleLod()} after setPoleLod(1.5)`);
          }
          engine.drawFrame();
          if (engine.getPixels().length === 0) {
            fail('pole-lod: getPixels() is empty after a decimated frame');
          }
          // Out-of-domain inputs clamp, never trap (setPoleLod in engine_bindings.h).
          engine.setPoleLod(-1);
          if (engine.getPoleLod() !== 0) {
            fail(`pole-lod: setPoleLod(-1) left ${engine.getPoleLod()}, expected the 0 clamp`);
          }
          engine.setPoleLod(1e9);
          if (engine.getPoleLod() !== 8) {
            fail(`pole-lod: setPoleLod(1e9) left ${engine.getPoleLod()}, expected the 8 ceiling`);
          }
        } finally {
          // Later steps must see the value the sweep ran at.
          engine.setPoleLod(original);
        }
        console.log(`  pole-lod: setPoleLod/getPoleLod readback + decimated frame on ${effectNames[0]} OK`);
      }
    }

    // Run before any other MeshOps call: its lazy 16 MB allocation grows memory
    // while the engine pixel view is still held.
    {
      const effectNames = Object.keys(engine.getEffectSizes());
      const registry = Module.MeshOps && Module.MeshOps.getRegistry();
      const growSolid = registry && registry.length ? registry[0].name : null;
      if (effectNames.length === 0) {
        fail('growth-seam: no effects to render a frame with');
      } else if (!growSolid) {
        fail('growth-seam: MeshOps reported no solid to allocate the tooling block with');
      } else if (engine.setEffect(effectNames[0]) !== ES.INSTALLED) {
        fail(`growth-seam: setEffect("${effectNames[0]}") failed`);
      } else {
        engine.drawFrame();
        const held = engine.getPixels();
        const before = Array.from(held);
        if (held.byteLength === 0) {
          fail('growth-seam: the freshly fetched pixel view is already detached');
        }
        const grower = Module.MeshOps.fromSolidName(growSolid);
        if (!grower) fail(`growth-seam: fromSolidName("${growSolid}") returned null`);
        else grower.delete();
        // Leave the arenas as the MeshOps section below expects to find them.
        Module.MeshOps.clearToolingMemory();

        if (held.byteLength !== 0) {
          fail('growth-seam: the 16 MB tooling allocation left the held pixel view ' +
            'attached — the detachment contract is no longer exercised, so a ' +
            'regression in it would ship unseen');
        }
        const refetched = engine.getPixels();
        if (refetched.byteLength === 0) {
          fail('growth-seam: the re-fetched pixel view is detached');
        } else if (refetched.length !== before.length) {
          fail(`growth-seam: re-fetched view length ${refetched.length}, ` +
            `expected ${before.length}`);
        } else {
          let mismatch = -1;
          for (let i = 0; i < before.length; i++) {
            if (refetched[i] !== before[i]) { mismatch = i; break; }
          }
          if (mismatch >= 0) {
            fail(`growth-seam: re-fetched pixels diverge at index ${mismatch}: ` +
              `${refetched[mismatch]} != ${before[mismatch]}`);
          } else {
            console.log(`  growth-seam: held view detached by the tooling allocation; ` +
              `re-fetch is live and byte-identical (${before.length} channels)`);
          }
        }

        const reader = Module.MeshOps.fromSolidName(growSolid);
        if (!reader) {
          fail(`growth-seam: could not recreate "${growSolid}" for vertex readback`);
        } else {
          const pixelsBeforeReadback = engine.getPixels();
          const vertices = reader.getVertices();
          if (!vertices || vertices.length === 0) {
            fail('growth-seam: getVertices() returned no data');
          }
          if (pixelsBeforeReadback.byteLength === 0) {
            fail('growth-seam: getVertices() detached the held pixel view');
          }
          reader.delete();
          Module.MeshOps.clearToolingMemory();
        }
      }
    }

    // The render path repaints the canary after every effect load, so
    // construction depth shows only in init_high_water_mark, a running max over
    // every load.
    const stack = engine.getArenaMetrics().stack;
    checkInitStack(stack, fail);
    if (stack) {
      console.log(`\nstack: ${stack.high_water_mark}/${stack.capacity} bytes peak ` +
        `(effect init peak ${stack.init_high_water_mark})`);
    }
  } finally {
    engine.delete();
  }

  // ── MeshOps tooling bindings ────────────────────────────────────────────────
  console.log('\nMeshOps:');

  const MeshOps = Module.MeshOps;
  if (!MeshOps) {
    fail('Module.MeshOps binding is missing');
  } else {
    // Rejected mesh calls return null; MeshOpResult supplies the reason.
    const MR = Module.MeshOpResult;
    for (const reason of
         ['OK', 'UNKNOWN_NAME', 'CONNECTIVITY_OVERFLOW', 'FACE_DEGREE_OVERFLOW',
          'ARENA_EXHAUSTED', 'NON_FINITE_ARG', 'ANGLE_OUT_OF_DOMAIN',
          'STALE_WRAPPER', 'ARENA_UNAVAILABLE']) {
      if (!MR || MR[reason] === undefined) {
        fail(`Module.MeshOpResult.${reason} is not bound`);
      }
    }
    if (typeof MeshOps.getLastResult !== 'function') {
      fail('MeshOps.getLastResult binding is missing');
    }
    // A saturated argument leaves getLastResult() at OK; getLastAdjusted()
    // reports the adjustment.
    if (typeof MeshOps.getLastAdjusted !== 'function') {
      fail('MeshOps.getLastAdjusted binding is missing');
    }

    const registry = MeshOps.getRegistry();
    const solidName = registry && registry.length ? registry[0].name : null;
    if (!solidName) {
      fail('MeshOps.getRegistry() returned no solids');
    } else {
      const bogus = MeshOps.fromSolidName('definitely_not_a_solid');
      if (bogus) { fail('fromSolidName(unknown) should return null'); bogus.delete(); }
      if (MeshOps.getLastResult() !== MR.UNKNOWN_NAME) {
        fail('fromSolidName(unknown) did not report UNKNOWN_NAME');
      }

      const solid = MeshOps.fromSolidName(solidName);
      if (MeshOps.getLastResult() !== MR.OK) {
        fail(`fromSolidName("${solidName}") did not report OK`);
      }
      if (!solid) {
        fail(`fromSolidName("${solidName}") returned null`);
      } else {
        const verts = solid.getVertices();
        if (!verts || verts.length === 0 || verts.length % 3 !== 0) {
          fail(`${solidName} getVertices(): ${verts && verts.length} floats (want nonzero multiple of 3)`);
        }
        // getFaces() returns parallel flat buffers: { indices, counts }.
        const faces = solid.getFaces();
        if (!faces || !faces.counts || faces.counts.length === 0) {
          fail(`${solidName} getFaces() returned no faces`);
        } else if (faces.indices.length !== faces.counts.reduce((sum, n) => sum + n, 0)) {
          fail(`${solidName} getFaces(): indices length ${faces.indices.length} ` +
            `disagrees with the counts sum`);
        }

        // Conway operator path: dual() runs apply()/finalize into the tooling arena.
        const dual = solid.dual();
        if (!dual) {
          fail(`${solidName}.dual() returned null`);
        } else {
          if (dual.getVertices().length === 0) fail('dual getVertices() empty');
          if (dual.classifyFaces().length === 0) fail('dual classifyFaces() empty');
          dual.delete();
        }

        // Parameterized operators: double-arg truncate and relax, finite-arg hankin.
        const isValidMesh = (w) => {
          if (!w) return false;
          const v = w.getVertices();
          const f = w.getFaces();
          return v.length > 0 && v.length % 3 === 0 &&
            f && f.counts && f.counts.length > 0 &&
            f.indices.length === f.counts.reduce((sum, n) => sum + n, 0);
        };

        // MESHOP_1U(truncate): marshals a [0,1]-clamped arg and finalizes a new mesh.
        const trunc = solid.truncate(0.3);
        if (!isValidMesh(trunc)) fail(`${solidName}.truncate(0.3) did not produce a valid mesh`);
        if (trunc) trunc.delete();

        for (const fraction of [-1e300, 1e300]) {
          const saturated = solid.truncate(fraction);
          if (MeshOps.getLastResult() !== MR.OK || !MeshOps.getLastAdjusted())
            fail(`${solidName}.truncate(${fraction}) did not report successful saturation`);
          if (!isValidMesh(saturated))
            fail(`${solidName}.truncate(${fraction}) did not produce a valid mesh`);
          if (saturated) saturated.delete();
        }
        for (const twist of [-1e300, 1e300]) {
          const saturated = solid.snub(0.5, twist);
          if (MeshOps.getLastResult() !== MR.OK || !MeshOps.getLastAdjusted())
            fail(`${solidName}.snub(0.5, ${twist}) did not report successful saturation`);
          if (!isValidMesh(saturated) || !saturated.getVertices().every(Number.isFinite))
            fail(`${solidName}.snub(0.5, ${twist}) did not produce a finite mesh`);
          if (saturated) saturated.delete();
        }
        const roundedFraction = solid.snub(1 - Number.EPSILON / 2, 0);
        if (MeshOps.getLastResult() !== MR.OK || !MeshOps.getLastAdjusted())
          fail(`${solidName}.snub(1 - epsilon/2, 0) did not report representable-domain saturation`);
        if (!isValidMesh(roundedFraction))
          fail(`${solidName}.snub(1 - epsilon/2, 0) did not produce a valid mesh`);
        if (roundedFraction) roundedFraction.delete();

        // relax(double) rejects non-finite counts and clamps finite ones. Read
        // getLastAdjusted() before another operation resets the outcome.
        const relaxed = solid.relax(1);
        if (MeshOps.getLastAdjusted()) {
          fail(`${solidName}.relax(1) reported an in-domain count as adjusted`);
        }
        if (!isValidMesh(relaxed)) fail(`${solidName}.relax(1) did not produce a valid mesh`);
        if (relaxed) relaxed.delete();
        const relaxedCap = solid.relax(1e9);
        if (!MeshOps.getLastAdjusted()) {
          fail(`${solidName}.relax(1e9) clamped without reporting it through getLastAdjusted()`);
        }
        if (!isValidMesh(relaxedCap)) fail(`${solidName}.relax(1e9) did not clamp to a valid mesh`);
        if (relaxedCap) relaxedCap.delete();

        const hankinBad = solid.hankin(NaN);
        if (hankinBad) { fail(`${solidName}.hankin(NaN) should return null`); hankinBad.delete(); }
        if (MeshOps.getLastResult() !== MR.NON_FINITE_ARG) {
          fail(`${solidName}.hankin(NaN) did not report NON_FINITE_ARG`);
        }
        // A finite angle outside [0, pi/2] is rejected, not clamped.
        const hankinWide = solid.hankin(Math.PI);
        if (hankinWide) { fail(`${solidName}.hankin(π) should return null`); hankinWide.delete(); }
        if (MeshOps.getLastResult() !== MR.ANGLE_OUT_OF_DOMAIN) {
          fail(`${solidName}.hankin(π) did not report ANGLE_OUT_OF_DOMAIN`);
        }
        for (const angle of [-1e300, 1e300]) {
          const rejected = solid.hankin(angle);
          if (rejected) { fail(`${solidName}.hankin(${angle}) should return null`); rejected.delete(); }
          if (MeshOps.getLastResult() !== MR.ANGLE_OUT_OF_DOMAIN)
            fail(`${solidName}.hankin(${angle}) did not report ANGLE_OUT_OF_DOMAIN`);
        }

        solid.delete();
      }

      // Tooling arena high-water marks must stay within capacity after the ops.
      const tm = MeshOps.getArenaMetrics();
      for (const region of ['tooling_arena', 'tooling_scratch_a', 'tooling_scratch_b']) {
        if (!tm[region]) {
          fail(`MeshOps.getArenaMetrics() omits ${region}`);
        } else if (!(tm[region].capacity > 0)) {
          fail(`MeshOps ${region} capacity is ${tm[region].capacity} after the ops ran`);
        }
      }
      for (const region of Object.keys(tm)) {
        const { high_water_mark: hwm, capacity } = tm[region];
        if (hwm > capacity) fail(`MeshOps ${region} high-water mark ${hwm} exceeds capacity ${capacity}`);
      }

      // A wrapper held across clearToolingMemory() aliases reclaimed storage;
      // using it must reject (null + STALE_WRAPPER), never abort the module.
      const stale = MeshOps.fromSolidName(solidName);
      if (!stale) {
        fail(`fromSolidName("${solidName}") returned null before the wipe`);
      } else {
        MeshOps.clearToolingMemory();
        // Read getLastResult() before another operation resets the outcome.
        for (const [what, call] of
             [['getVertices', () => stale.getVertices()], ['getFaces', () => stale.getFaces()],
              ['classifyFaces', () => stale.classifyFaces()], ['dual', () => stale.dual()]]) {
          const result = call();
          if (result) fail(`stale wrapper ${what}() should return null`);
          if (MeshOps.getLastResult() !== MR.STALE_WRAPPER) {
            fail(`stale wrapper ${what}() did not report STALE_WRAPPER`);
          }
        }
        stale.delete();
      }

      // The clearToolingMemory generation trap: the wipe reclaims the tooling
      // arenas; a fresh build afterwards must still succeed.
      MeshOps.fromSolidName('not_a_registered_solid');
      if (MeshOps.getLastResult() !== MR.UNKNOWN_NAME)
        fail('mesh recovery fixture did not set a refusal');
      MeshOps.clearToolingMemory();
      if (MeshOps.getLastResult() !== MR.OK || MeshOps.getLastAdjusted())
        fail('clearToolingMemory did not reset the operation result channel');
      const post = MeshOps.fromSolidName(solidName);
      if (!post) {
        fail('fromSolidName after clearToolingMemory() returned null');
      } else {
        if (post.getVertices().length === 0) fail('post-wipe getVertices() empty');
        post.delete();
      }
      console.log(`  MeshOps: ${solidName} + dual, truncate, relax(+clamp), hankin reject, classifyFaces, clearToolingMemory, MeshOpResult reasons OK`);

      // ── getRecipe: recipe payload + reconstruction parity ──────────────────
      // Replaying a recipe from its seed through the op bindings must reproduce
      // fromSolidName(entry) exactly.
      if (typeof MeshOps.getRecipe !== 'function') {
        fail('MeshOps.getRecipe binding is missing');
      } else {
        if (MeshOps.getRecipe('definitely_not_a_solid') !== null) {
          fail('getRecipe(unknown) should return null');
        }
        for (const bare of ['cube', 'octahedron']) {
          if (MeshOps.getRecipe(bare) !== null) {
            fail(`getRecipe("${bare}") should return null (no recipe)`);
          }
        }

        for (const entryName of [
          'truncatedIcosidodecahedron_bevel5_relax_hk77',
          'icosahedron_truncate25_hk60_ambo_relax100_hk60',
        ]) {
          const step = MeshOps.getRecipe(entryName)?.ops.find(s => s.op === 'relax');
          if (step?.param !== 0 || step.bakeIterations !== 100) {
            fail(`${entryName}: expected a bake-backed relax step with a 100-iteration limit`);
          }
        }

        // Applies one recipe step through the wrapper's op bindings; params are
        // engine-native (radians for hankin, raw t, relax iteration count), so
        // they pass through verbatim.
        const applyStep = (wrapper, step) => {
          switch (step.op) {
            case 'kis': case 'ambo': case 'gyro': case 'dual':
            case 'meta': case 'needle': case 'zip':
              return wrapper[step.op]();
            case 'truncate': case 'bevel': case 'chamfer': case 'expand':
              return wrapper[step.op](step.param);
            case 'hankin': return wrapper.hankin(step.param);
            case 'relax': return wrapper.relax(step.param);
            case 'snub': return wrapper.snub(step.param, step.twist);
            default: return null;
          }
        };

        const RECIPE_ENTRIES = ['dodecahedron_hk62_ambo_hk62', 'octahedron_hk17_ambo_hk73'];
        for (const entryName of RECIPE_ENTRIES) {
          const recipe = MeshOps.getRecipe(entryName);
          if (!recipe) { fail(`getRecipe("${entryName}") returned null`); continue; }

          if (typeof recipe.seed !== 'string' || recipe.seed.length === 0) {
            fail(`${entryName}: recipe.seed "${recipe.seed}" is not a non-empty string`);
            continue;
          }
          if (!registry.some((e) => e.name === recipe.seed)) {
            fail(`${entryName}: recipe.seed "${recipe.seed}" not found in getRegistry()`);
            continue;
          }
          if (!Array.isArray(recipe.ops) || recipe.ops.length === 0) {
            fail(`${entryName}: recipe.ops is not a non-empty array`);
            continue;
          }
          let shapeOk = true;
          for (let i = 0; i < recipe.ops.length; i++) {
            const s = recipe.ops[i];
            if (typeof s.op !== 'string' || !Number.isFinite(s.param) || !Number.isFinite(s.twist) || s.bakeIterations !== 0) {
              fail(`${entryName}: ops[${i}] malformed: ${JSON.stringify(s)}`);
              shapeOk = false;
            }
          }
          if (!shapeOk) continue;

          // Reconstruction parity against the whole-generator truth.
          let cur = MeshOps.fromSolidName(recipe.seed);
          if (!cur) { fail(`${entryName}: fromSolidName("${recipe.seed}") returned null`); continue; }
          let broken = false;
          for (let i = 0; i < recipe.ops.length; i++) {
            const next = applyStep(cur, recipe.ops[i]);
            cur.delete();
            cur = next;
            if (!cur) {
              fail(`${entryName}: ops[${i}] ${JSON.stringify(recipe.ops[i])} returned null`);
              broken = true;
              break;
            }
          }
          if (broken) continue;

          const truth = MeshOps.fromSolidName(entryName);
          if (!truth) {
            fail(`${entryName}: fromSolidName returned null`);
            cur.delete();
            continue;
          }
          const rv = cur.getVertices(), tv = truth.getVertices();
          const rf = cur.getFaces(), tf = truth.getFaces();
          if (rv.length !== tv.length) {
            fail(`${entryName}: reconstructed vertex count ${rv.length / 3} != ${tv.length / 3}`);
          } else if (rf.counts.length !== tf.counts.length) {
            fail(`${entryName}: reconstructed face count ${rf.counts.length} != ${tf.counts.length}`);
          } else if (rf.indices.length !== tf.indices.length) {
            fail(`${entryName}: reconstructed index count ${rf.indices.length} != ${tf.indices.length}`);
          } else {
            let mismatch = -1;
            for (let i = 0; i < rv.length; i++) {
              if (rv[i] !== tv[i]) { mismatch = i; break; }
            }
            if (mismatch >= 0) {
              fail(`${entryName}: reconstructed vertex buffer diverges at float ${mismatch}: ` +
                `${rv[mismatch]} != ${tv[mismatch]}`);
            }
          }
          cur.delete();
          truth.delete();
        }
        MeshOps.clearToolingMemory();
        console.log(`  getRecipe: null cases + payload + reconstruction parity (${RECIPE_ENTRIES.join(', ')}) OK`);
      }

      // ── Operator roster: one topology signature per bound operator ──────────
      // Two MESHOP_LIST names bound to one method compile clean. Each row pins
      // the operator's topology on a cube, per the element formulas in
      // core/mesh/conway.h. kis/needle and truncate/zip share all three counts,
      // so the histograms separate them; on a self-dual seed truncate and zip
      // coincide.
      const OP_SEED = 'cube';
      // "<degree>x<count>", ascending by degree.
      const histogram = (degrees) => {
        const h = new Map();
        for (const n of degrees) h.set(n, (h.get(n) ?? 0) + 1);
        return [...h.keys()].sort((a, b) => a - b).map((k) => `${k}x${h.get(k)}`).join(' ');
      };
      const signature = (w) => {
        const V = w.getVertices().length / 3;
        const f = w.getFaces();
        const incidence = new Array(V).fill(0);
        for (const i of f.indices) incidence[i]++;
        return `V=${V} F=${f.counts.length} I=${f.indices.length} ` +
          `faces[${histogram(f.counts)}] verts[${histogram(incidence)}]`;
      };

      // Fraction args stay at 0.25: truncate(0.5) merges each edge's two cut
      // vertices and collapses to ambo, a different topology.
      const FRACTION = 0.25;
      const OP_SIGNATURES = [
        ['dual', (s) => s.dual(), 'V=6 F=8 I=24 faces[3x8] verts[4x6]'],
        ['kis', (s) => s.kis(), 'V=14 F=24 I=72 faces[3x24] verts[4x6 6x8]'],
        ['ambo', (s) => s.ambo(), 'V=12 F=14 I=48 faces[3x8 4x6] verts[4x12]'],
        ['gyro', (s) => s.gyro(), 'V=38 F=24 I=120 faces[5x24] verts[3x32 4x6]'],
        ['meta', (s) => s.meta(), 'V=26 F=48 I=144 faces[3x48] verts[4x12 6x8 8x6]'],
        ['needle', (s) => s.needle(), 'V=14 F=24 I=72 faces[3x24] verts[3x8 8x6]'],
        ['zip', (s) => s.zip(), 'V=24 F=14 I=72 faces[4x6 6x8] verts[3x24]'],
        ['truncate', (s) => s.truncate(FRACTION), 'V=24 F=14 I=72 faces[3x8 8x6] verts[3x24]'],
        ['bevel', (s) => s.bevel(FRACTION), 'V=48 F=26 I=144 faces[4x12 6x8 8x6] verts[3x48]'],
        ['chamfer', (s) => s.chamfer(FRACTION), 'V=32 F=18 I=96 faces[4x6 6x12] verts[3x32]'],
        ['expand', (s) => s.expand(FRACTION), 'V=24 F=26 I=96 faces[3x8 4x18] verts[4x24]'],
        ['snub', (s) => s.snub(FRACTION, 0), 'V=24 F=38 I=120 faces[3x32 4x6] verts[5x24]'],
      ];

      // The table only catches an aliased name while its rows stay distinct.
      const distinct = new Set(OP_SIGNATURES.map(([, , want]) => want));
      if (distinct.size !== OP_SIGNATURES.length) {
        fail(`operator roster: ${OP_SIGNATURES.length} operators share ${distinct.size} ` +
          `expected signatures — the table cannot see a name aliased onto another method`);
      }

      const opSeed = MeshOps.fromSolidName(OP_SEED);
      if (!opSeed) {
        fail(`operator roster: fromSolidName("${OP_SEED}") returned null`);
      } else {
        const seedSig = signature(opSeed);
        const wantSeed = 'V=8 F=6 I=24 faces[4x6] verts[3x8]';
        if (seedSig !== wantSeed) {
          fail(`operator roster: seed ${OP_SEED} is ${seedSig}, expected ${wantSeed} — ` +
            `the expected operator signatures are derived from that seed`);
        } else {
          for (const [opName, apply, want] of OP_SIGNATURES) {
            const out = apply(opSeed);
            if (!out) {
              fail(`operator roster: ${OP_SEED}.${opName}() returned null`);
              continue;
            }
            const got = signature(out);
            if (got !== want) {
              fail(`operator roster: ${opName}(${OP_SEED}) is ${got}, expected ${want}`);
            }
            out.delete();
          }
          console.log(`  operator roster: ${OP_SIGNATURES.length} operator topologies pinned on ${OP_SEED}`);
        }
        opSeed.delete();
      }
      MeshOps.clearToolingMemory();
    }
  }

  // ── Color / palette / geometry exports ──────────────────────────────────────
  console.log('\nColor / palette / geometry:');

  const approx = (a, b, eps = 1e-3) => Number.isFinite(a) && Math.abs(a - b) <= eps;
  const isVec = (v) => v && Number.isFinite(v.x) && Number.isFinite(v.y) && Number.isFinite(v.z);
  const approxVec = (v, x, y, z, eps = 1e-4) =>
    isVec(v) && Math.abs(v.x - x) <= eps && Math.abs(v.y - y) <= eps && Math.abs(v.z - z) <= eps;

  // sRGB transfer and its inverse: pinned endpoints plus a round-trip.
  {
    const s2l = Module.srgb_to_linear_float, l2s = Module.linear_to_srgb_float;
    if (!approx(s2l(0), 0) || !approx(s2l(1), 1)) fail(`srgb_to_linear_float endpoints off: ${s2l(0)}, ${s2l(1)}`);
    if (!approx(l2s(0), 0) || !approx(l2s(1), 1)) fail(`linear_to_srgb_float endpoints off: ${l2s(0)}, ${l2s(1)}`);
    const mid = s2l(0.5);
    if (!(mid > 0 && mid < 1)) fail(`srgb_to_linear_float(0.5) = ${mid}, expected interior (0,1)`);
    if (!approx(l2s(s2l(0.5)), 0.5, 2e-3)) fail(`sRGB transfer round-trip broken: ${l2s(s2l(0.5))}`);
  }

  // 16-bit linear interp LUT: 0 at black, saturating near 65535 at white, monotone.
  {
    const f0 = Module.srgb_to_linear_interp(0), f1 = Module.srgb_to_linear_interp(1),
      fm = Module.srgb_to_linear_interp(0.5);
    if (f0 !== 0) fail(`srgb_to_linear_interp(0) = ${f0}, expected 0`);
    if (!(f1 > 60000 && f1 <= 65535)) fail(`srgb_to_linear_interp(1) = ${f1}, expected near 65535`);
    if (!(fm > f0 && fm < f1)) fail(`srgb_to_linear_interp not monotone: ${f0} ${fm} ${f1}`);
  }

  // OKLab: white maps to L~1, a~0, b~0; an asymmetric color round-trips through both.
  {
    const white = Module.linear_rgb_to_oklab(1, 1, 1);
    if (!white || !approx(white.L, 1) || !approx(white.a, 0, 3e-3) || !approx(white.b, 0, 3e-3)) {
      fail(`linear_rgb_to_oklab(1,1,1) = ${JSON.stringify(white)}, expected ~{L:1,a:0,b:0}`);
    }
    // Round-trip an asymmetric linear color: catches r/g/b transposition either way.
    const lab = Module.linear_rgb_to_oklab(0.6, 0.3, 0.1);
    const rgb = lab && Module.oklab_to_linear_rgb(lab.L, lab.a, lab.b);
    if (!rgb || !approx(rgb.r, 0.6, 2e-3) || !approx(rgb.g, 0.3, 2e-3) || !approx(rgb.b, 0.1, 2e-3)) {
      fail(`OKLab round-trip broke: (0.6,0.3,0.1) -> ${JSON.stringify(rgb)}`);
    }
  }

  // HSV sextant path: s=0 is value-driven gray; a saturated hue-0 is red-dominant.
  {
    const gray = Module.hsv_to_rgb(0, 0, 200);
    if (!gray || gray.r !== gray.g || gray.g !== gray.b || !(gray.r > 150)) {
      fail(`hsv_to_rgb(0,0,200) = ${JSON.stringify(gray)}, expected value-driven gray`);
    }
    const black = Module.hsv_to_rgb(0, 0, 0);
    if (!black || black.r !== 0 || black.g !== 0 || black.b !== 0) {
      fail(`hsv_to_rgb(0,0,0) = ${JSON.stringify(black)}, expected (0,0,0)`);
    }
    const red = Module.hsv_to_rgb(0, 255, 255);
    if (!red || !(red.r > red.g && red.r > red.b)) {
      fail(`hsv_to_rgb(0,255,255) = ${JSON.stringify(red)}, expected red-dominant`);
    }
  }

  // Procedural cosine palette: an r-only cosine leaves g/b dark, pinning the channel target.
  {
    const c = Module.procedural_palette_linear(0, 0, 0, 0.5, 0, 0, 0, 0, 0, 0, 0, 0, 0);
    if (!c || !(c.r > 0) || c.g !== 0 || c.b !== 0) {
      fail(`procedural_palette_linear r-only = ${JSON.stringify(c)}, expected r>0, g=b=0`);
    }
  }

  // named_procedural_palettes mirrors the palettes.h X-macro. MAUVE_FADE's
  // per-channel-asymmetric rows catch a channel or coefficient transposition.
  {
    const pals = Module.named_procedural_palettes();
    if (!Array.isArray(pals) || pals.length === 0) {
      fail(`named_procedural_palettes() returned ${JSON.stringify(pals)}, expected a non-empty array`);
    } else {
      const seen = new Set();
      for (const p of pals) {
        if (typeof p.name !== 'string' || p.name.length === 0) {
          fail(`named_procedural_palettes(): entry with no name: ${JSON.stringify(p)}`);
          continue;
        }
        if (seen.has(p.name)) fail(`named_procedural_palettes() repeats "${p.name}"`);
        seen.add(p.name);
        for (const k of ['a', 'b', 'c', 'd']) {
          const v = p[k];
          if (!Array.isArray(v) || v.length !== 3 || !v.every(Number.isFinite)) {
            fail(`${p.name}: coefficient ${k} = ${JSON.stringify(v)}, expected 3 finite floats`);
          }
        }
      }
      const PINNED = {
        DARK_RAINBOW: {
          a: [0.367, 0.367, 0.367], b: [0.5, 0.5, 0.5],
          c: [1, 1, 1], d: [0, 0.33, 0.67],
        },
        MAUVE_FADE: {
          a: [0.583, 0, 0.583], b: [1, 0, 1],
          c: [0.191, 0.348, 0.191], d: [0.175, 0.045, 0.15],
        },
      };
      for (const [name, want] of Object.entries(PINNED)) {
        const p = pals.find((e) => e.name === name);
        if (!p) {
          fail(`named_procedural_palettes() omits ${name}`);
          continue;
        }
        for (const k of ['a', 'b', 'c', 'd']) {
          const got = p[k];
          if (!Array.isArray(got) || got.some((v, i) => !approx(v, want[k][i], 1e-6))) {
            fail(`${name}.${k} = ${JSON.stringify(got)}, expected ${JSON.stringify(want[k])}`);
          }
        }
      }
      console.log(`  named_procedural_palettes: ${pals.length} entries, ` +
        `${Object.keys(PINNED).join(' + ')} coefficients pinned`);
    }
  }

  // Lissajous is unit-by-construction; t=0 is (0,1,0) for any m1,m2,a.
  {
    const p0 = Module.lissajous(3, 2, 0.5, 0);
    if (!approxVec(p0, 0, 1, 0)) fail(`lissajous(t=0) = ${JSON.stringify(p0)}, expected (0,1,0)`);
    // m1=1,m2=2,a=0,t=π/4 -> (cos π/4, 0, sin π/4); distinguishes m1/m2/a and target axes.
    const pq = Module.lissajous(1, 2, 0, Math.PI / 4);
    if (!approxVec(pq, Math.SQRT1_2, 0, Math.SQRT1_2)) {
      fail(`lissajous(1,2,0,π/4) = ${JSON.stringify(pq)}, expected (0.7071, 0, 0.7071)`);
    }
  }

  // Mobius: identity fixes every point; f(z) = 1/z is a 180° turn about x.
  {
    const v = { x: 0.48, y: 0.6, z: 0.64 };
    const id = Module.mobius_transform(v.x, v.y, v.z, 1, 0, 0, 0, 0, 0, 1, 0);
    if (!approxVec(id, v.x, v.y, v.z, 1e-3)) {
      fail(`mobius_transform identity = ${JSON.stringify(id)}, expected ${JSON.stringify(v)}`);
    }
    // a=0, b=1, c=1, d=0 in the eight-float coefficient order.
    const inv = Module.mobius_transform(v.x, v.y, v.z, 0, 0, 1, 0, 1, 0, 0, 0);
    if (!approxVec(inv, v.x, -v.y, -v.z, 1e-3)) {
      fail(`mobius_transform 1/z = ${JSON.stringify(inv)}, expected (${v.x}, ${-v.y}, ${-v.z})`);
    }
    // Stereographic z=1.2+1.6i, then (az+b)/(cz+d) and inverse projection.
    // Distinct nonzero components expose coefficient and real/imaginary swaps.
    const mapped = Module.mobius_transform(v.x, v.y, v.z,
      0.8, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7);
    if (!approxVec(mapped, 0.9255043973, 0.0062079669, -0.3786859803, 1e-3)) {
      fail(`mobius_transform asymmetric coefficients = ${JSON.stringify(mapped)}`);
    }
  }

  // PaletteOps V4: 256*3 sRGB bytes and engine-authored diagnostics.
  {
    const po = new Module.PaletteOps();
    try {
      const recipe = {
        schemaVersion: 4, keyCount: 3, input: { offset: 0, span: 1 },
        domain: 0, easing: 1, colorPath: 0,
        hue: {
          mode: 0, harmony: 5, direction: 0, baseTurns: 0,
          spreadTurns: 0.07, sweepTurns: 1, customTurns: [0, 0, 0, 0, 0, 0],
        },
        lightness: { curve: 1, center: 0.52, range: 0.72, custom: [0, 0, 0, 0, 0, 0] },
        chroma: {
          curve: 0, basis: 0, center: 0.62, range: 0,
          headroom: 0.94, custom: [0, 0, 0, 0, 0, 0],
        },
        hueTorsion: 0, falloffStart: 0.9,
      };
      for (const schemaVersion of [3, undefined, '4']) {
        const rejected = po.compileAndBakeV4({ schemaVersion });
        if (rejected.status.code !== Module.PaletteCompileCode.INVALID_SCHEMA ||
            rejected.status.field !== Module.PaletteRecipeField.SCHEMA_VERSION)
          fail(`palette schema version ${schemaVersion} was not rejected at SCHEMA_VERSION`);
      }
      const missingInput = po.compileAndBakeV4({ schemaVersion: 4 });
      if (missingInput.status.code !== Module.PaletteCompileCode.INVALID_SCHEMA ||
          missingInput.status.field !== Module.PaletteRecipeField.INPUT_OFFSET)
        fail('valid palette schema with missing input was not rejected at INPUT_OFFSET');
      for (const [path, value, field] of [
        ['domain', 0.99, Module.PaletteRecipeField.PALETTE_DOMAIN], ['easing', 1.9, Module.PaletteRecipeField.EASING], ['colorPath', 0.5, Module.PaletteRecipeField.COLOR_PATH],
        ['hue.mode', 2.7, Module.PaletteRecipeField.HUE_MODE], ['hue.harmony', 1.5, Module.PaletteRecipeField.HARMONY], ['hue.direction', 0.5, Module.PaletteRecipeField.HUE_DIRECTION],
        ['lightness.curve', 0.5, Module.PaletteRecipeField.LIGHTNESS_CURVE], ['chroma.curve', 0.5, Module.PaletteRecipeField.CHROMA_CURVE], ['chroma.basis', 0.5, Module.PaletteRecipeField.CHROMA_BASIS],
      ]) {
        const invalid = structuredClone(recipe);
        const keys = path.split('.');
        const leaf = keys.pop();
        const owner = keys.reduce((object, key) => object[key], invalid);
        owner[leaf] = value;
        const rejected = po.compileAndBakeV4(invalid);
        if (rejected.status.code !== Module.PaletteCompileCode.INVALID_ENUM || rejected.status.field !== field)
          fail(`fractional palette ${path} was not rejected as INVALID_ENUM at field ${field}`);
      }
      const result = po.inspectV4(recipe);
      const lut = Uint8Array.from(result.lut ?? []);
      if (result.status.code !== Module.PaletteCompileCode.OK) {
        fail(`inspectV4 returned status ${result.status.code}`);
      }
      if (lut.length !== 256 * 3) {
        fail(`inspectV4 LUT length ${lut.length}, expected ${256 * 3}`);
      } else if (lut[0] === lut[765] && lut[1] === lut[766] && lut[2] === lut[767]) {
        fail(`inspectV4 gradient is flat end-to-end: [${lut[0]},${lut[1]},${lut[2]}]`);
      }
      if (!result.diagnostics || result.diagnostics.length !== 256 * 6)
        fail(`inspectV4 diagnostics length ${result.diagnostics?.length}, expected ${256 * 6}`);

      recipe.input = { offset: 0.2, span: 0.4 };
      const windowed = po.compileAndBakeV4(recipe);
      const windowedLut = Uint8Array.from(windowed.lut ?? []);
      if (windowedLut.length !== 256 * 3) {
        fail(`windowed compileAndBakeV4 LUT length ${windowedLut.length}, expected ${256 * 3}`);
      } else {
        for (const [destination, source] of [[0, 51], [255, 153]]) {
          for (let channel = 0; channel < 3; ++channel) {
            if (windowedLut[destination * 3 + channel] !== lut[source * 3 + channel])
              fail(`palette input window endpoint ${destination}, channel ${channel} did not map to source ${source}`);
          }
        }
      }
      if (Math.abs(windowed.canonicalRecipe.input.offset - 0.2) > 1e-6 ||
          Math.abs(windowed.canonicalRecipe.input.span - 0.4) > 1e-6)
        fail(`palette input window was not preserved by canonicalization`);
    } finally {
      po.delete();
    }
  }
  console.log('  color/palette/geometry: transfer, interp, OKLab, HSV, procedural, lissajous, mobius, palette V4 OK');

  if (probe.calls > 0) {
    fail(`the glue generated code ${probe.calls} time(s) — it needs ` +
      `'unsafe-eval', which the tool pages' CSP does not grant. Check the ` +
      `-sDYNAMIC_EXECUTION=0 / -sEMBIND_AOT=1 link options. First site:\n${probe.firstSite}`);
  } else {
    console.log('\nCSP: the glue generated no code across the whole run (no eval / new Function)');
  }

  if (failures > 0) {
    console.error(`\nwasm_smoke: ${failures} failure(s)`);
    process.exitCode = 1;
    return;
  }
  console.log('\nwasm_smoke: OK');
}

// The probe replaces two globals; restore them on every exit, a throw included.
const dynamicExecProbe = armDynamicExecProbe();
try {
  await main(dynamicExecProbe);
} finally {
  dynamicExecProbe.disarm();
}
