import {
  PLANAR_SOURCE_OPERATOR, PRESET_EASINGS, applyEasing, declarationFromCatalogField, evaluateTransition,
} from './shader_workbench.mjs';

const CAMERA_WALK_SEED = 1337;
const DOCUMENT_CHANNEL_TOLERANCE = 2;

/** Largest absolute RGB16 channel-code difference between two renders. */
export function peakChannelDifference(compiled, interpreter) {
  if (compiled.length === 0 || compiled.length !== interpreter.length)
    throw new Error('Compared framebuffers must have the same nonzero length');
  let peak = 0;
  for (let index = 0; index < compiled.length; ++index)
    peak = Math.max(peak, Math.abs(compiled[index] - interpreter[index]));
  return peak;
}

function transitionWrite({ id: name, storage, domain }, value) {
  if (storage !== 'enum8') return { name, value };
  if (typeof value === 'string') return { name, value: domain.values.indexOf(value) };
  return { name, value: {
    from: domain.values.indexOf(value.from), to: domain.values.indexOf(value.to), mix: value.mix,
  } };
}

const transitionWrites = (descriptor, values) =>
  descriptor.parameters.map(parameter => transitionWrite(parameter, values[parameter.id]));

function numericSourceMorph(descriptor, { from, to, ...morph }) {
  const endpoint = values => Object.fromEntries(descriptor.parameters
    .filter(({ id }) => Object.hasOwn(values, id))
    .map(parameter => {
      const { name, value } = transitionWrite(parameter, values[parameter.id]);
      return [name, value];
    }));
  return { ...morph, from: endpoint(from), to: endpoint(to) };
}

/** Checks GridWarp preset identity and renders an edited ShaderChain transition. */
export function verifyWasmPresetTransition(compiledModule, interpreterModule, compiled, catalog) {
  const { document, preset_bank_digest: bankDigest } = compiled;
  const { descriptor: fixed, effect_id: effectId, preset_bank: authored } = document;
  const [origin] = authored.presets;
  const from = origin.preset_id;
  const to = 'preview-spiral';
  const sample = fixed.chain.find(slot => slot.operator === 'sample.grid.v4');
  const prefix = sample.label + '.';
  const sourceId = prefix + 'source';
  const mappingId = 'colorize.palette-mapping';
  const planar = catalog.operators.find(op => op.id === PLANAR_SOURCE_OPERATOR);
  const parameters = planar.params.filter(field => field.id === 'source' ||
    field.id.startsWith('grid-') || field.id.startsWith('spiral-'))
    .map(field => declarationFromCatalogField(sample.label, field, planar.id));
  const replaced = new Set(parameters.filter(({ id }) => id.startsWith(prefix + 'grid-'))
    .map(({ id }) => prefix + id.slice(prefix.length + 5)));
  const descriptor = { ...fixed,
    chain: fixed.chain.map(slot => slot === sample ? { ...slot, operator: planar.id } : slot),
    parameters: [...fixed.parameters.filter(({ id }) => !replaced.has(id)), ...parameters],
  };
  const values = Object.fromEntries(Object.entries(origin.values).filter(([id]) => !replaced.has(id)));
  for (const { id, default: value } of parameters) {
    const legacyId = prefix + id.slice(prefix.length + 5);
    values[id] = id.startsWith(prefix + 'grid-') ? origin.values[legacyId] : value;
  }
  values[sourceId] = 'grid';
  const target = { ...origin, preset_id: to, values: {
    ...values, [sourceId]: 'spiral', [mappingId]: 'bell',
  } };
  const edge = { from, to, duration: 8, easing: 'EASE_IN_OUT_SIN', path_policy: 'parallel' };
  const bank = { ...authored, presets: [{ ...origin, values }, target], edges: [edge] };
  const active = new compiledModule.HolosphereEngine();
  const interpreter = new interpreterModule.HolosphereEngine();
  let bindings;
  const require = (test, message) => {
    if (!test) throw new Error(message);
  };
  try {
    for (const [engine, module, effect] of [
      [active, compiledModule, effectId], [interpreter, interpreterModule, 'ShaderChain'],
    ]) {
      const result = engine.setResolution(96, 20);
      require(result === module.ResolutionSetResult.RESIZED || result === module.ResolutionSetResult.ALREADY_ACTIVE,
        'Could not configure the parity resolution');
      require(engine.setEffect(effect) === module.EffectSetResult.INSTALLED, `Could not install ${effect}`);
    }
    require(active.getPresetBankDigestForEffect(effectId) === bankDigest &&
      active.getPresetBankDigest() === bankDigest, 'Wasm preset bank differs from the document');
    require(JSON.stringify(active.getPresetIds()) === JSON.stringify(['grid-warp']) &&
      authored.presets.length === 1 && authored.edges.length === 0,
      'GridWarp must ship with one preset and no edges');
    require(!active.startPresetTransition(0, 1), 'GridWarp accepted an extra preset');

    bindings = interpreter.getShaderChainBindings();
    require(bindings, 'ShaderChain bindings unavailable');
    const program = descriptor.chain.map(({ label: instance, operator }) => ({ instance, operator }));
    require(bindings.setShaderChain(program).code === 'APPLIED', 'Could not install the authored chain');
    require(bindings.setShaderChainParameters(transitionWrites(descriptor, values)) ===
      interpreterModule.ParamSetResult.APPLIED, 'Could not apply the chain origin');

    const snapshot = bindings.getSnapshot();
    const camera = snapshot.runtime.find(entry => entry.kind === 'spatial-walk-v2' && entry.instance === 'camera');
    require(camera, 'Chain camera clock unavailable');
    camera.state.noiseSeed = CAMERA_WALK_SEED;
    snapshot.animationsPaused = false;
    snapshot.paletteBank.chroma = values['colorize.palette-chroma'];
    require(bindings.restoreSnapshot(snapshot) === interpreterModule.ChainSnapshotRestoreResult.APPLIED,
      'Could not align the chain camera clock');
    interpreter.setAnimationsPaused(false);
    active.setTemporalSampling(false);
    interpreter.setTemporalSampling(false);
    active.drawFrame();
    interpreter.drawFrame();
    const originDifference = peakChannelDifference(active.getPixels(), interpreter.getPixels());
    require(originDifference <= DOCUMENT_CHANNEL_TOLERANCE,
      `GridWarp origin RGB16 peak ${originDifference} exceeds ${DOCUMENT_CHANNEL_TOLERANCE}`);
    interpreter.setTemporalSampling(true);
    for (let frame = 1; frame <= edge.duration; ++frame) {
      const sample = evaluateTransition(descriptor, bank, from, to, frame, catalog);
      require(sample.sourceMorph, `Chain source endpoints unavailable at frame ${frame}`);
      require(bindings.setShaderChainDepartureParameters(transitionWrites(descriptor, sample.values), sample,
        numericSourceMorph(descriptor, sample.sourceMorph), [], null) ===
        interpreterModule.ParamSetResult.APPLIED, `Chain refused transition frame ${frame}`);
      require(!interpreter.getAnimationsPaused(), `Transition write paused animations at frame ${frame}`);
      interpreter.drawFrame();
    }
    interpreter.setTemporalSampling(false);
    const quarter = evaluateTransition(descriptor, bank, from, to, edge.duration / 4, catalog);
    const fixedWrites = transitionWrites(descriptor, quarter.values);
    const morph = numericSourceMorph(descriptor, quarter.sourceMorph);
    const renderMorph = (easing, evaluation, duration) => {
      require(bindings.restoreSnapshot(snapshot) === interpreterModule.ChainSnapshotRestoreResult.APPLIED,
        'Could not restore the source morph origin');
      require(bindings.setShaderChainDepartureParameters(fixedWrites, quarter,
        { ...morph, easing, evaluation, duration }, [], null) ===
        interpreterModule.ParamSetResult.APPLIED, `Chain refused ${easing} on a source morph`);
      interpreter.drawFrame();
      return interpreter.getPixels().slice();
    };
    const linearDuration = 1 << 24;
    const references = PRESET_EASINGS.map(easing =>
      renderMorph('LINEAR', Math.round(applyEasing(easing, 0.25) * linearDuration), linearDuration));
    for (const [index, easing] of PRESET_EASINGS.entries()) {
      const pixels = renderMorph(easing, morph.evaluation, morph.duration);
      const peaks = references.map(reference => peakChannelDifference(pixels, reference));
      for (const [other, peak] of peaks.entries())
        require(index === other || peaks[index] < peak,
          `${easing} morph peak ${peaks[index]} is not below ${PRESET_EASINGS[other]} peak ${peak}`);
    }
    const midpoint = evaluateTransition(descriptor, bank, from, to, Math.floor(edge.duration / 2), catalog);
    const originRender = (parameter, value) => {
      require(bindings.restoreSnapshot(snapshot) === interpreterModule.ChainSnapshotRestoreResult.APPLIED,
        'Could not restore the origin clock');
      require(bindings.setShaderChainDepartureParameters([transitionWrite(parameter, value)], midpoint, null, [], null) ===
        interpreterModule.ParamSetResult.APPLIED, 'Chain refused an origin test write');
      interpreter.drawFrame();
      return interpreter.getPixels().slice();
    };
    for (const id of [sourceId, mappingId]) {
      const parameter = descriptor.parameters.find(parameter => parameter.id === id);
      const held = originRender(parameter, values[id]);
      const blended = originRender(parameter, midpoint.values[id]);
      const incoming = originRender(parameter, target.values[id]);
      require(peakChannelDifference(blended, held) > DOCUMENT_CHANNEL_TOLERANCE &&
        peakChannelDifference(blended, incoming) > DOCUMENT_CHANNEL_TOLERANCE,
        `${id} blend rendered as a held endpoint`);
    }
    for (const segue of ['FADE', 'COLLAPSE']) {
      const preview = { ...bank, edges: [{ ...edge, segue }] };
      for (const frame of [2, 4, 6, 8]) {
        const sample = evaluateTransition(descriptor, preview, from, to, frame, catalog);
        const result = bindings.setShaderChainDepartureParameters(
          transitionWrites(descriptor, sample.values), sample, null, [], null);
        require(result === interpreterModule.ParamSetResult.APPLIED, `Chain refused ${segue} frame ${frame}`);
        interpreter.drawFrame();
        const pixels = interpreter.getPixels();
        require(pixels.some(Boolean) === (frame !== 4), `Unexpected ${segue} visibility at frame ${frame}`);
        if (frame !== 4) {
          const cap = 96 * 3 * 2;
          const polesLit = pixels.subarray(0, cap).some(Boolean) || pixels.subarray(-cap).some(Boolean);
          require(polesLit === (segue === 'FADE' || frame === 8), `Unexpected ${segue} poles at frame ${frame}`);
        }
      }
    }
    interpreter.setTemporalSampling(true);
    for (const segue of ['CRUMBLE', 'MELT']) {
      for (const frozen of [true, false]) {
        const preview = { ...bank, edges: [{ ...edge, segue, easing: 'LINEAR', freeze_outgoing: frozen }] };
        const restore = () => require(
          bindings.restoreSnapshot(snapshot) === interpreterModule.ChainSnapshotRestoreResult.APPLIED,
          `Could not restore the ${segue} origin`);
        const write = frame => {
          const sample = evaluateTransition(descriptor, preview, from, to, frame, catalog);
          const result = bindings.setShaderChainDepartureParameters(
            transitionWrites(descriptor, sample.values), sample, null, [], null);
          require(result === interpreterModule.ParamSetResult.APPLIED, `Chain refused ${segue} frame ${frame}`);
        };
        const draw = () => {
          interpreter.drawFrame();
          return interpreter.getPixels().slice();
        };
        restore();
        const frames = [];
        for (let frame = 0; frame <= edge.duration; ++frame) {
          write(frame);
          frames.push(draw());
        }
        require((peakChannelDifference(frames[0], frames[2]) === 0) === frozen,
          `${segue} outgoing motion differs from the selected policy`);
        require(frames[3].some(Boolean) && peakChannelDifference(frames[2], frames[3]) > 0 &&
          !frames[5].some(Boolean) && frames[6].some(Boolean) && frames[7].some(Boolean) && frames[8].some(Boolean),
          `Unexpected ${segue} descent or handoff`);
        preview.edges[0].easing = 'EASE_IN_OUT_SIN';
        restore();
        for (let frame = 0; frame <= 3; ++frame) write(frame);
        require(peakChannelDifference(frames[3], draw()) > 0, `${segue} ignored easing during descent`);
        preview.edges[0].easing = 'LINEAR';
        for (const step of [3, 5, 6, 7]) {
          restore();
          for (let frame = 0; frame <= step; ++frame) write(frame);
          require(peakChannelDifference(frames[step], draw()) === 0,
            `${segue} seek differs from playback at ${step}`);
          require(peakChannelDifference(frames[step], draw()) === 0,
            `${segue} paused redraw moved at ${step}`);
        }
      }
    }
    const writes = transitionWrites(descriptor, values);
    const { INADMISSIBLE, NON_FINITE } = interpreterModule.ParamSetResult;
    for (const [opacity, height, expected] of [
      [-1, 1, INADMISSIBLE], [1, 1.1, INADMISSIBLE], [NaN, 1, NON_FINITE], [1, NaN, NON_FINITE],
    ]) {
      const result = bindings.setShaderChainDepartureParameters(writes,
        { ...quarter, opacity, height_scale: height }, null, [], null);
      require(result === expected, `Unexpected preview result for opacity=${opacity}, height=${height}`);
    }
    return { frames: edge.duration, originDifference };
  } finally {
    bindings?.delete();
    interpreter.delete();
    active.delete();
  }
}
