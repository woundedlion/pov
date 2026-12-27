import { readFile, writeFile } from 'node:fs/promises';
import { exitAfterStderr, isMain } from './exit.mjs';
import { presetAssignments } from './generate_composed_presets.mjs';
import { loadOperatorCatalog } from './pattern_documents.mjs';
import { PLANAR_SOURCE_OPERATOR } from './shader_workbench.mjs';

const OUTPUT = new URL('../tests/composed_effect/generated_catalog_assignments.h', import.meta.url);
const FAMILIES = {
  'sphere.rotate.v2': 'Pullback::RotationParams',
  'sphere.displace.curl.v2': 'Pullback::Surface::AuthoredSurfaceNoiseParams',
  'sphere.displace.direct.v2': 'Pullback::Surface::AuthoredDirectSurfaceParams',
  'sphere.displace.ripple.v2': 'Pullback::SphereAnimation::BurstRippleParams',
  'sphere.displace.potential.v1': 'Pullback::Surface::PotentialParams',
  'sphere.displace.rossby-haurwitz.v1': 'Pullback::Surface::RossbyHaurwitzParams',
  'sphere.displace.symmetric.v2': 'Pullback::Surface::SymmetricParams',
  'sphere.lens.glitch.v2': 'Pullback::Lens::GlitchParams',
  'sphere.lens.twist.v2': 'Pullback::Lens::TwistLensParams',
  'sphere.lens.mobius.v3': 'Pullback::Lens::MobiusGeneratorParams',
  'sphere.lens.kaleidoscope.v2': 'Pullback::Lens::KaleidoscopeParams',
  'project.stereographic.v2': 'Pullback::AtlasProjectionParams',
  'project.folded-sinusoidal.v2': 'Pullback::AtlasProjectionParams',
  'project.equirectangular.v2': 'Pullback::AtlasProjectionParams',
  'project.gnomonic.v2': 'Pullback::AtlasProjectionParams',
  'project.peirce.v3': 'Pullback::AtlasProjectionParams',
  'project.peirce-square-fast.v3': 'Pullback::AtlasProjectionParams',
  'project.bonne.v3': 'Pullback::AtlasProjectionParams',
  'project.airocean.v3': 'Pullback::AtlasProjectionParams',
  'project.tetrahedral.v1': 'Pullback::AtlasProjectionParams',
  'project.cubic.v1': 'Pullback::AtlasProjectionParams',
  'project.octahedral.v1': 'Pullback::AtlasProjectionParams',
  'project.dodecahedral.v1': 'Pullback::AtlasProjectionParams',
  'project.icosahedral.v1': 'Pullback::AtlasProjectionParams',
  'project.cubed-sphere.v1': 'Pullback::AtlasProjectionParams',
  'warp.affine.v4': 'Pullback::Warp::AffineParams',
  'warp.wave-shear.v2': 'Pullback::Warp::AuthoredWaveShearParams',
  'warp.vortex.v2': 'Pullback::Warp::VortexParams',
  'warp.vector-noise.v2': 'Pullback::Warp::AuthoredVectorNoiseParams',
  'warp.mirror-tile.v2': 'Pullback::Warp::MirrorParams',
  'warp.polar-chart.v2': 'Pullback::Warp::AuthoredPolarParams',
  'warp.curl-flow.v2': 'Pullback::Warp::AuthoredCurlFlowParams',
  'sample.grid.v4': 'Pullback::Source::AuthoredGridSampleParams',
  'sample.twin-wave.v3': 'Pullback::Source::AuthoredTwinWaveSampleParams',
  'sample.bands.v1': 'Pullback::Source::AuthoredBandsSampleParams',
  'sample.spiral.v3': 'Pullback::Source::AuthoredSpiralSampleParams',
  'sample.tessellation.v3': 'Pullback::Source::AuthoredSampleParams<Pullback::Source::TessellationSourceParams>',
  'sample.projected-noise.v2': 'Pullback::Source::AuthoredProjectedNoiseSampleParams',
  'sample.spherical-noise.v1': 'Pullback::Source::SphericalNoiseSourceParams',
  'sample.spherical-lissajous.v1': 'Pullback::Interp::Op::SphericalLissajousParams',
  'sample.spherical-cells.v1': 'Pullback::Source::SphericalCellsSourceParams',
  'sample.spherical-truchet.v1': 'Pullback::Source::SphericalTruchetSourceParams',
  'sample.spherical-knotwork.v1': 'Pullback::Source::SphericalKnotworkSourceParams',
  'sample.spherical-tiling.v1': 'Pullback::Source::SphericalTilingSourceParams',
  'field.transfer.ridge.v2': 'Pullback::Transfer::NoValueParams',
  'field.transfer.iso-contour.v2': 'Pullback::Transfer::IsoValueParams',
  'field.transfer.smooth-bands.v2': 'Pullback::Transfer::SmoothBandsParams',
  'field.transfer.fragment-coordinate.v1': 'Pullback::Transfer::FragmentCoordinateParams',
  'field.coverage.value-cutout.v2': 'Pullback::ValueCoverage::CutoutValueParams',
  'field.coverage.probability.v1': 'Pullback::Interp::Op::ProbabilityCoverageParams',
  'colorize.generated-palette.v4': 'Pullback::Color::AuthoredColorParams',
  'color.modulate.v1': 'Pullback::Modulation::Params<Pattern::SourceKind::NOISE, Pattern::Evaluation::BAKED_CUBE, true>',
};

const PLANAR_FAMILIES = {
  source_grid: 'GridSourceParams',
  source_twin_wave: 'TwinWaveSourceParams',
  source_bands: 'BandsSourceParams',
  source_spiral: 'SpiralSourceParams',
  source_tessellation: 'TessellationSourceParams',
  source_projected_noise: 'ProjectedNoiseSourceParams',
};

function planarAssignments(operator, catalog) {
  const document = { descriptor: { chain: [{ label: 'sample', operator: operator.id }] } };
  const values = Object.fromEntries(operator.params.map(field => [`sample.${field.id}`, field.default]));
  const selector = operator.params.find(field => field.id === 'source');
  const choices = selector.values.map(source =>
    presetAssignments(document, { 'sample.source': source }, { catalog }).get('source.source'));
  const families = [
    ['source', `Pullback::Source::PlanarSelectorParams<${choices.join(', ')}>`],
    ...Object.entries(PLANAR_FAMILIES).map(([key, type]) => [key, `Pullback::Source::${type}`]),
  ];
  const declarations = families.map(([key, type]) => `  ${type} ${key};`);
  const emit = ([member, literal]) => `  ${member} = ${literal};`;
  return ['', `/** @brief Compiles catalog assignments for ${operator.id}. */`,
    'inline void catalog_assignments_sample_planar_v1() {', ...declarations,
    ...[...presetAssignments(document, values, { catalog })].map(emit),
    ...choices.map(choice => emit(['source.source', choice])),
    ...families.map(([key]) => `  (void)${key};`), '}'];
}

/** Emits non-template setters that typecheck catalog assignments except the affine path-length selector. */
export function catalogAssignmentFixture(catalog) {
  const names = catalog.operators.map(operator => operator.id);
  if (new Set(names).size !== names.length || names.some(id => id !== PLANAR_SOURCE_OPERATOR && !FAMILIES[id]) ||
      Object.keys(FAMILIES).some(id => !names.includes(id)))
    throw new Error('The native assignment fixture and operator catalog differ');
  const lines = [
    '/*',
    ' * Required Notice: Copyright 2025 Gabriel Levy. All rights reserved.',
    ' * Licensed under the PolyForm Noncommercial License 1.0.0',
    ' */',
    '#pragma once', '',
    '/** @file generated_catalog_assignments.h',
    ' * @brief Native compilation of generated catalog parameter assignments. */', '',
    '#include "tests/composed_effect/context.h"', '',
    'namespace hs_test::composed_effect_tests {', '',
    '// Generated by scripts/generate_catalog_assignment_fixture.mjs.',
    '// clang-format off',
  ];
  for (const operator of catalog.operators) {
    if (operator.id === PLANAR_SOURCE_OPERATOR) {
      lines.push(...planarAssignments(operator, catalog));
      continue;
    }
    const document = { descriptor: { chain: [
      { label: 'authored', resource_key: 'native', operator: operator.id },
    ] } };
    const values = Object.fromEntries(operator.params.map(field => [`authored.${field.id}`, field.default]));
    const emit = assignments => {
      for (const [member, literal] of assignments) {
        if (!member.startsWith('native.')) throw new Error(`Unbound generated member: ${member}`);
        lines.push(`  params.${member.slice('native.'.length)} = ${literal};`);
      }
    };
    lines.push('', `/** @brief Compiles catalog assignments for ${operator.id}. */`,
      `inline void catalog_assignments_${operator.id.replaceAll(/[.-]/g, '_')}() {`,
      `  ${FAMILIES[operator.id]} params;`);
    emit(presetAssignments(document, values, { authoredTopology: true, authoredPalette: true }));
    for (const field of operator.params.filter(field => field.topology))
      for (const choice of field.values)
        emit(presetAssignments(document, { [`authored.${field.id}`]: choice }, { authoredTopology: true, authoredPalette: true }));
    lines.push('  (void)params;', '}');
  }
  lines.push('', '// clang-format on', '', '} // namespace hs_test::composed_effect_tests', '');
  return lines.join('\n');
}

if (isMain(import.meta.url)) {
  if (process.argv.slice(2).some(arg => arg !== '--check')) {
    console.error('usage: generate_catalog_assignment_fixture.mjs [--check]');
    await exitAfterStderr(2);
  }
  const generated = catalogAssignmentFixture(await loadOperatorCatalog());
  if (process.argv.includes('--check')) {
    const committed = (await readFile(OUTPUT, 'utf8')).replaceAll('\r\n', '\n');
    if (committed !== generated) {
      console.error('Regenerate with: node scripts/generate_catalog_assignment_fixture.mjs');
      await exitAfterStderr(1);
    }
  } else await writeFile(OUTPUT, generated);
}
