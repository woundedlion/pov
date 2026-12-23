import { test } from 'node:test';
import assert from 'node:assert/strict';
import { cp, mkdtemp, mkdir, readFile, rm, writeFile } from 'node:fs/promises';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import {
  checkProfiles,
  checkProfileLinks,
  checkIndexCells,
  checkIsrShares,
  profileDirectories,
  PROFILES_DIR,
  reportsIn,
  validateReport,
} from './check_profiles.mjs';
import { checkProfilerBundle, shippingViews } from './shipping_profiles.mjs';
import { loadPhantasmEffectRoster } from './effect_roster.mjs';


test('profile links validate supplements, anchors and missing targets', async t => {
  const root = await mkdtemp(join(tmpdir(), 'holosphere-profile-links-'));
  t.after(() => rm(root, { recursive: true, force: true }));
  await mkdir(join(root, 'memory'));
  await writeFile(join(root, 'memory', 'arena.md'), '# Arena\n## Peak usage\n');
  await writeFile(join(root, 'README.md'), '[valid](memory/arena.md#peak-usage)\n');
  const errors = [];
  await checkProfileLinks(root, errors);
  assert.deepEqual(errors, []);
  await writeFile(join(root, 'README.md'), '[bad](memory/arena.md#missing) [gone](hyperlattice_missing.md)\n');
  await checkProfileLinks(root, errors);
  assert.ok(errors.some(error => error.includes('missing link anchor')));
  assert.ok(errors.some(error => error.includes('missing link target')));
});

test('index cells compare paired and local peak and spill values', () => {
  const green = '\u{1f7e2}';
  const report = `README cells: peak ${green} 12.30 (2), spilled ${green} 0/10 (0.00%).\nCaptured 2026-08-24 12:30.\n`;
  const index = '| Effect | Ship peak ms | O3 peak ms | Ship spilled | O3 spilled | Captured |\n' +
    `| [A](shipping/a.md) / [O3](O3/a.md) | ${green} 12.3 (2) | ${green} 99 | ${green} 0/10 (0%) | ${green} 0/1 (0%) | ship 2026-08-24 12:30<br>O3 2026-08-24 12:30 |\n`;
  const errors = [];
  checkIndexCells(index, 'shipping/a.md', report, 'main', errors);
  assert.deepEqual(errors, []);
  checkIndexCells(index, 'O3/a.md', report, 'main', errors);
  assert.equal(errors.length, 2);
  const local = `| Effect | Peak ms | Spilled | Captured |\n| [A](a.md) | ${green} 12.3 (2) | ${green} 1/10 (10%) | 2026-08-24 12:30 |\n`;
  checkIndexCells(local, 'a.md', report, 'shipping', errors);
  assert.ok(errors.some(error => error.includes('spill differs')));
});

test('table-linked measurements require README cells in the report', () => {
  const errors = [];
  const index = '| Effect | Peak ms | Spilled |\n| [A](a.md) | 12.3 | 0/10 |\n';
  checkIndexCells(index, 'a.md', '# A\n', 'shipping', errors);
  assert.equal(errors.length, 1);
  assert.ok(errors[0].includes('no "README cells:" line'));
  checkIndexCells('[A](a.md)\n', 'a.md', '# A\n', 'prose', errors);
  assert.equal(errors.length, 1);
});

const validReport = `# Example on-device profile — Teensy 4.0 (2026-08-24, **-O3**)

## Setup

Hardware details.

## Frame cadence

Measured cadence.

## Summary ranking

Measured ranking.

## Harness

Harness details.
`;

test('validateReport accepts the checked-in timing report contract', async () => {
  const errors = [];
  const directories = await profileDirectories(PROFILES_DIR, errors);
  let reportCount = 0;
  for (const directory of directories) {
    const reports = await reportsIn(PROFILES_DIR, directory, errors);
    for (const { key, date, file } of reports) {
      const report = await readFile(join(PROFILES_DIR, directory, file), 'utf8');
      validateReport(report, directory, key, date, file, errors);
      ++reportCount;
    }
  }
  assert.ok(directories.includes('O3'));
  assert.ok(directories.includes('shipping'));
  assert.ok(reportCount > 0);
  assert.deepEqual(errors, []);
});

const isrRows = '```\n'
  + 'isr_wake        2301.7/f 0.563/1.680/12.975 us  3.09%\n'
  + 'isr_pack         287.7/f 6.231/6.836/9.918 us  1.57%\n'
  + 'isr_dma_submit   287.7/f 0.691/0.953/1.030 us  0.21%\n'
  + '```\n\n';

test('checkIsrShares rejects nested ISR counters summed into a total', () => {
  const errors = [];
  checkIsrShares(`${isrRows}ISR CPU shares total 4.87%, leaving about 59.4 ms.\n`,
    'summed', errors);
  checkIsrShares(`${isrRows}Wake plus children is 4.87% of CPU time.\n`,
    'unphrased', errors);
  checkIsrShares('`isr_wake` 3.04%, `isr_pack` 1.55%, `isr_dma_submit` 0.21% of '
    + 'CPU, about 4.8% of the interrupt budget.\n', 'inline', errors);
  assert.deepEqual(errors.map(error => error.split(' ')[0]),
    ['summed', 'unphrased', 'inline']);
});

test('checkIsrShares accepts the inclusive wake share', () => {
  const errors = [];
  checkIsrShares(`${isrRows}Inclusive \`isr_wake\` share is 3.09% (pack and `
    + 'submit are nested inside it), leaving about 60.6 ms per interval.\n',
  'inclusive', errors);
  checkIsrShares('`isr_wake` 3.04% of CPU, inclusive of the nested `isr_pack` '
    + '1.55% and `isr_dma_submit` 0.21%.\n', 'inline', errors);
  assert.deepEqual(errors, []);
});

test('validateReport rejects a truncated report', () => {
  const errors = [];
  validateReport('# Example on-device profile', 'O3', 'example', '2026-08-24',
    'profile_example_teensy_2026-08-24.md', errors);
  assert.ok(errors.some(error => error.includes('title date')));
  assert.ok(errors.some(error => error.includes('## Frame cadence')));
});

test('validateReport rejects a plausible two-line report', () => {
  const errors = [];
  const report =
    '# Example on-device profile — Teensy 4.0 (2026-08-24, **-O3**)\n\n';
  validateReport(report, 'O3', 'example', '2026-08-24',
    'profile_example_teensy_2026-08-24.md', errors);
  assert.ok(errors.some(error => error.includes('## Setup')));
  assert.ok(errors.some(error => error.includes('## Harness')));
});

test('validateReport does not accept a subheading as a required section', () => {
  const errors = [];
  validateReport(validReport.replace('## Setup', '### Setup'), 'O3',
    'example', '2026-08-24', 'profile_example_teensy_2026-08-24.md', errors);
  assert.ok(errors.some(error => error.includes('missing ## Setup')));
});

test('validateReport binds the heading date to the filename', () => {
  const errors = [];
  validateReport(validReport.replace('2026-08-24', '2026-08-23'), 'O3',
    'example', '2026-08-24', 'profile_example_teensy_2026-08-24.md', errors);
  assert.ok(errors.some(error => error.includes('title date')));
});

test('reportsIn rejects an empty profile set', async t => {
  const root = await mkdtemp(join(tmpdir(), 'holosphere-profiles-'));
  t.after(() => rm(root, { recursive: true, force: true }));
  await mkdir(join(root, 'O3'));
  await writeFile(join(root, 'O3', 'README.md'), '# Global-O3 profiles\n');
  const errors = [];
  const reports = await reportsIn(root, 'O3', errors);
  assert.equal(reports.length, 0);
  assert.deepEqual(errors, ['O3 has no profile reports']);
});

test('reportsIn keeps both reports when two share an effect key', async t => {
  const root = await mkdtemp(join(tmpdir(), 'holosphere-profiles-'));
  t.after(() => rm(root, { recursive: true, force: true }));
  await mkdir(join(root, 'O3'));
  await writeFile(join(root, 'O3', 'README.md'), '# Global-O3 profiles\n');
  for (const date of ['2026-08-23', '2026-08-24']) {
    await writeFile(join(root, 'O3', `profile_example_teensy_${date}.md`),
      validReport);
  }
  const errors = [];
  const reports = await reportsIn(root, 'O3', errors);
  assert.deepEqual(reports.map(report => report.file), [
    'profile_example_teensy_2026-08-23.md',
    'profile_example_teensy_2026-08-24.md',
  ]);
  assert.deepEqual(errors, ['O3 has multiple reports for example']);
});

test('reportsIn separates supplemental variants and rejects duplicate variants', async t => {
  const root = await mkdtemp(join(tmpdir(), 'holosphere-profiles-'));
  t.after(() => rm(root, { recursive: true, force: true }));
  await mkdir(join(root, 'O3'));
  for (const name of [
    'example_teensy_2026-08-24',
    'example_preset3_teensy_2026-08-24',
    'example_octet_preset5_teensy_2026-08-23',
    'example_octet_preset5_teensy_2026-08-24',
  ]) {
    await writeFile(join(root, 'O3', `profile_${name}.md`), validReport);
  }
  const errors = [];
  const reports = await reportsIn(root, 'O3', errors);
  assert.equal(reports.length, 4);
  assert.ok(reports.every(report => report.key === 'example'));
  assert.deepEqual(new Set(reports.map(report => report.variant)),
    new Set(['', 'preset3', 'octet_preset5']));
  assert.deepEqual(errors, ['O3 has multiple reports for example_octet_preset5']);
});

test('GridSpace comparison retains its cited path without providing canonical coverage', async t => {
  const root = await mkdtemp(join(tmpdir(), 'holosphere-profiles-'));
  t.after(() => rm(root, { recursive: true, force: true }));
  await mkdir(join(root, 'shipping'));
  const comparison = 'profile_gridspace_teensy_2026-10-17.md';
  await writeFile(join(root, 'shipping', comparison), validReport);
  const errors = [];
  const reports = await reportsIn(root, 'shipping', errors);
  assert.deepEqual(errors, []);
  assert.deepEqual(reports.filter(report => !report.variant), []);
  await writeFile(join(root, 'shipping', 'profile_gridspace_teensy_2026-10-22.md'), validReport);
  const paired = await reportsIn(root, 'shipping', errors);
  assert.deepEqual(errors, []);
  assert.deepEqual(paired.filter(report => !report.variant).map(report => report.file),
    ['profile_gridspace_teensy_2026-10-22.md']);
});

test('profileDirectories derives timing sets from their local indexes', async t => {
  const root = await mkdtemp(join(tmpdir(), 'holosphere-profiles-'));
  t.after(() => rm(root, { recursive: true, force: true }));
  for (const directory of ['shipping', 'O3', 'retired']) {
    await mkdir(join(root, directory));
    await writeFile(join(root, directory, 'README.md'), `# ${directory}\n`);
  }
  await mkdir(join(root, 'memory'));
  await writeFile(join(root, 'memory', 'arena.md'), '# Arena\n');
  const errors = [];
  assert.deepEqual(await profileDirectories(root, errors),
    ['O3', 'retired', 'shipping']);
  assert.deepEqual(errors, []);
});

test('profileDirectories reports a report loose in the archive root', async t => {
  const root = await mkdtemp(join(tmpdir(), 'holosphere-profiles-'));
  t.after(() => rm(root, { recursive: true, force: true }));
  await writeFile(join(root, 'profile_example_teensy_2026-08-24.md'), validReport);
  await writeFile(join(root, 'notes.md'), '# Notes\n');
  const errors = [];
  assert.deepEqual(await profileDirectories(root, errors), []);
  assert.deepEqual(errors,
    ['profile_example_teensy_2026-08-24.md is a profile report outside a timing set']);
});

test('profileDirectories reports an unindexed set of reports', async t => {
  const root = await mkdtemp(join(tmpdir(), 'holosphere-profiles-'));
  t.after(() => rm(root, { recursive: true, force: true }));
  await mkdir(join(root, 'orphan'));
  await writeFile(join(root, 'orphan', 'profile_example_teensy_2026-08-24.md'),
    validReport);
  const errors = [];
  assert.deepEqual(await profileDirectories(root, errors), []);
  assert.deepEqual(errors,
    ['orphan has profile reports but no README.md index']);
});

test('every Phantasm effect has a canonical shipping capture', async () => {
  const reports = await reportsIn(PROFILES_DIR, 'shipping', []);
  const canonical = reports.filter(report => !report.variant);
  const roster = await loadPhantasmEffectRoster();
  assert.ok(roster.length > 0);
  assert.equal(canonical.length, roster.length);
  assert.ok(canonical.some(report => report.key === 'galaxies'));
  assert.ok(canonical.some(report => report.key === 'gridworms'));
  assert.ok(canonical.some(report => report.key === 'involution'));
  const result = await checkProfiles();
  assert.equal(result.phantasmCount, roster.length);
  assert.deepEqual(result.errors, []);
});

test('checkProfiles accepts current reports without retired archives', async t => {
  const root = await mkdtemp(join(tmpdir(), 'holosphere-profile-gate-'));
  t.after(() => rm(root, { recursive: true, force: true }));
  await cp(PROFILES_DIR, root, { recursive: true });
  await rm(join(root, 'retired'), { recursive: true, force: true });
  const index = join(root, 'README.md');
  const indexText = await readFile(index, 'utf8');
  const retiredSection = /\r?\n## Retired effect profiles\r?\n[\s\S]*?(?=\r?\n## |$)/;
  await writeFile(index, indexText.replace(retiredSection, ''));
  const result = await checkProfiles(root);
  assert.deepEqual(result.errors, []);
  assert.equal(result.retiredCount, 0);
});

test('checkProfiles validates cross-roster and index contracts', async t => {
  assert.deepEqual((await checkProfiles()).errors, []);
  const reports = await reportsIn(PROFILES_DIR, 'shipping', []);
  const first = reports.find(report => !report.variant);
  const supplement = reports.find(report => report.variant);
  const canonical = reports.find(report =>
    report.key === supplement.key && !report.variant);
  assert.ok(canonical);
  const cases = [
    ['missing shipping directory', async root => {
      await rm(join(root, 'shipping'), { recursive: true });
    }, 'shipping profile directory is missing'],
    ['missing O3 directory', async root => {
      await rm(join(root, 'O3'), { recursive: true });
    }, 'O3 profile directory is missing'],
    ['missing shipping report', async root => {
      await rm(join(root, 'shipping', first.file));
    }, 'shipping profiles is missing: ' + first.key],
    ['missing Galaxies shipping report', async root => {
      const reports = await reportsIn(root, 'shipping', []);
      const galaxies = reports.find(report => report.key === 'galaxies' && !report.variant);
      await rm(join(root, 'shipping', galaxies.file));
    }, 'shipping profiles is missing: galaxies'],
    ['supplement cannot replace canonical shipping report', async root => {
      await rm(join(root, 'shipping', canonical.file));
    }, 'shipping profiles is missing: ' + canonical.key],
    ['supplement names an unknown effect', async root => {
      await writeFile(join(root, 'shipping',
        'profile_example_preset3_teensy_2026-08-24.md'), validReport);
    }, 'shipping profile names a non-Phantasm effect: example'],
    ['supplement has a wrong title', async root => {
      await writeFile(join(root, 'shipping', supplement.file), validReport);
    }, 'shipping/' + supplement.file + ' title does not match its filename'],
    ['supplement missing main index link', async root => {
      const path = join(root, 'README.md');
      const text = await readFile(path, 'utf8');
      await writeFile(path, text.replaceAll('shipping/' + supplement.file, 'removed.md'));
    }, 'main shipping index is missing: ' + supplement.file],
    ['supplement missing local index link', async root => {
      const path = join(root, 'shipping', 'README.md');
      const text = await readFile(path, 'utf8');
      await writeFile(path, text.replaceAll(supplement.file, 'removed.md'));
    }, 'shipping index is missing: ' + supplement.file],
    ['orphan shipping report', async root => {
      await writeFile(join(root, 'shipping',
        'profile_example_teensy_2026-08-24.md'), validReport);
    }, 'shipping profiles has orphans: example'],
    ['non-Phantasm reference', async root => {
      await writeFile(join(root, 'O3',
        'profile_example_teensy_2026-08-24.md'), validReport);
    }, 'O3 profile names a non-Phantasm effect: example'],
    ['registered retired effect', async root => {
      await mkdir(join(root, 'retired'), { recursive: true });
      await writeFile(join(root, 'retired', 'README.md'), '# Retired profiles\n');
      await cp(join(root, 'shipping', first.file), join(root, 'retired', first.file));
    }, 'retired profile still names a registered effect: ' + first.key],
    ['shipping effect in excluded archive', async root => {
      await cp(join(root, 'shipping', first.file), join(root, 'excluded', first.file));
    }, 'excluded profile must name a registered non-Phantasm effect: ' + first.key],
    ['unknown effect in excluded archive', async root => {
      await writeFile(join(root, 'excluded',
        'profile_example_teensy_2026-08-24.md'), validReport);
    }, 'excluded profile must name a registered non-Phantasm effect: example'],
    ['missing main index link', async root => {
      const path = join(root, 'README.md');
      const text = await readFile(path, 'utf8');
      await writeFile(path, text.replaceAll('shipping/' + first.file, 'removed.md'));
    }, 'main shipping index is missing: ' + first.file],
    ['missing local index link', async root => {
      const path = join(root, 'shipping', 'README.md');
      const text = await readFile(path, 'utf8');
      await writeFile(path, text.replaceAll(first.file, 'removed.md'));
    }, 'shipping index is missing: ' + first.file],
    ['full-image delta sign differs from the CSV', async root => {
      const path = join(root, 'README.md');
      const text = await readFile(path, 'utf8');
      await writeFile(path, text.replace(/\(Δ [+-]/, sign =>
        sign.endsWith('+') ? '(Δ -' : '(Δ +'));
    }, 'main profile index full-image measurements differ from CSV'],
    ['shipping peak differs from the full sweep', async root => {
      const path = join(root, 'shipping', 'README.md');
      const text = await readFile(path, 'utf8');
      await writeFile(path, text.replace(/\(Δ [+-]/, '(Δ 999'));
    }, 'shipping index full-image measurements differ from CSV'],
    ['effect page differs from the full sweep', async root => {
      const { file } = reports.find(report => report.variant === 'full_image');
      const path = join(root, 'shipping', file);
      const text = await readFile(path, 'utf8');
      await writeFile(path, text.replace(/on frame \d+/, 'on frame 999999'));
    }, 'shipping/' + reports.find(report => report.variant === 'full_image').file + ' differs'],
    ['main count', async root => {
      const path = join(root, 'README.md');
      const text = await readFile(path, 'utf8');
      await writeFile(path, text.replace(/\*\*\d+ effects in the Phantasm image/,
        '**999 effects in the Phantasm image'));
    }, 'main profile index states 999'],
    ['shipping count', async root => {
      const path = join(root, 'shipping', 'README.md');
      const text = await readFile(path, 'utf8');
      await writeFile(path, text.replace(/covering the\s+\d+\s+effects/,
        'covering the 999 effects'));
    }, 'shipping profile index states 999'],
  ];
  for (const [name, mutate, expected] of cases) {
    await t.test(name, async subtest => {
      const root = await mkdtemp(join(tmpdir(), 'holosphere-profile-gate-'));
      subtest.after(() => rm(root, { recursive: true, force: true }));
      await cp(PROFILES_DIR, root, { recursive: true });
      await mutate(root);
      const result = await checkProfiles(root);
      assert.ok(result.errors.some(error => error.startsWith(expected)),
        JSON.stringify(result.errors));
    });
  }
});


test('measurement heading drift fails instead of bypassing report comparison', () => {
  const report = 'README cells: peak 12.3, spilled 0/10.\n';
  for (const [heading, link] of [['Peak (ms)', 'a.md'], ['Ship peak (ms)', 'shipping/a.md']]) {
    const errors = [];
    const index = `| Effect | ${heading} | Spilled |\n| [A](${link}) | 99 | 1/10 |\n`;
    checkIndexCells(index, link, report, 'index', errors);
    assert.equal(errors.length, 1);
    assert.match(errors[0], /has no .*peak\/spilled measurement columns/);
  }
});

test('index setup and capture fields reject drift and missing metadata', () => {
  const report = 'README cells: peak 12.3, spilled 0/10.\n' +
    'README setup frame 1: 20.5 ms. Captured 2026-08-24 12:30 local.\n';
  const row = '| [A](shipping/a.md) | 12.3 | 20.5 | 0/10 | ship 2026-08-24 12:30 |\n';
  const header = '| Effect | Ship peak steady ms | Ship setup frame 1 ms | Ship spilled | Captured |\n';
  const check = (index, text = report) => {
    const errors = [];
    checkIndexCells(index, 'shipping/a.md', text, 'main', errors);
    return errors;
  };
  assert.deepEqual(check(header + row), []);
  for (const captured of ['| Captured | 2026-08-24 12:30, local |',
    'Raw capture mtimes: after `2026-08-24T12:30:01` (local).']) {
    assert.deepEqual(check(header + row, report.replace('Captured 2026-08-24 12:30 local.', captured)), []);
  }
  assert.ok(check((header + row).replace('Ship setup frame 1 ms', 'Initialization'))
    .some(error => error.includes('no setup-frame measurement column')));
  assert.ok(check(header + row.replace('20.5', '20.6')).some(error => error.includes('setup frame 1 differs')));
  assert.ok(check(header + row.replace('12:30', '12:31')).some(error => error.includes('captured timestamp differs')));
  assert.ok(check(header + row.replace('2026-08-24', '2026-02-30')).some(error => error.includes('invalid captured')));
  assert.ok(check(header + row, report.replace('Captured ', 'Recorded '))
    .some(error => error.includes('no capture timestamp metadata')));
  assert.ok(check(header + row, report.replace('README setup frame 1:', 'Setup:'))
    .some(error => error.includes('no "README setup frame 1:"')));
  assert.ok(check((header + row).replace('Captured', 'Date'))
    .some(error => error.includes('no captured column')));
});

test('only named legacy captures may lack timestamp metadata; their date format remains checked', () => {
  const link = 'O3/profile_shapeshifter_teensy_2026-09-25.md';
  const report = 'README cells: peak 12.3, spilled 0/10.\n';
  const index = `| Effect | O3 peak ms | O3 spilled | Captured |\n| [A](${link}) | 12.3 | 0/10 | 2026-09-25 07:29 |\n`;
  const errors = [];
  checkIndexCells(index, link, report, 'legacy', errors);
  assert.deepEqual(errors, []);
  checkIndexCells(index.replace('07:29', '25:99'), link, report, 'legacy', errors);
  assert.ok(errors.some(error => error.includes('invalid captured')));
  const newer = link.replace('2026-09-25', '2026-09-26');
  checkIndexCells(index.replaceAll(link, newer), newer, report, 'current', errors);
  assert.ok(errors.some(error => error.includes('no capture timestamp metadata')));
});

test('shipping pages omit the frame delta only when the slot ended before the prior peak', async () => {
  const table = 'Header\nSeparator\n| [A](shipping/a.md) | [scope](shipping/profile_a_teensy_2026-12-20.md) |' +
    ' 1 | 2 | 3 | 4 | 5 | 6 | 7 | COM3 | 8 | ship 2026-12-20 |';
  const render = (priorFrame, delta) => shippingViews(PROFILES_DIR, table, table,
    'phantasm-full-image-2026-12-22.csv', '2026-12-22',
    [['A', 'COM3', '2', '3', '3', '-1', '2', '-1', '4', '0', '2', '0', priorFrame, delta]]);
  const page = 'profile_a_full_image_teensy_2026-12-22.md';
  assert.match((await render('4', 'n/a')).pages.get(page), /ended before the previous peak frame/);
  assert.match((await render('3', '-1')).pages.get(page), /changed by -1 ms/);
  await assert.rejects(render('3', 'n/a'), /incomplete full-image data/);
  await assert.rejects(render('4', '-1'), /incomplete full-image data/);
});

test('Daydream Profiler matches the published firmware, comparison and live frames', () => {
  const entries = ['Example,COM4,2,3,3,-1,2,-1,4,0,2,0,2,-2'.split(',')];
  const report = 'HEX SHA-256 `abc`';
  const row = {
    effect: 'Example', port: 'COM4', peak_us: 2000, frame: 3, setup_us: 4000,
    frames: 2, p99_us: 2000, spills: 0, trace: [1000, 2000],
    prior: { frame: 2, peak_us: 3000, p99_us: 3000, spills: 0 },
  };
  const bundle = { current: { image: { hex: 'abc' }, frames: 2 }, effects: [row] };
  checkProfilerBundle(bundle, entries, report);
  assert.throws(() => checkProfilerBundle(bundle, entries, 'old'), /firmware/);
  for (const patch of [{ trace: [] }, { peak_us: 999 }, { prior: null }, { port: 'COM3' }]) {
    const stale = { ...bundle, effects: [{ ...row, ...patch }] };
    assert.throws(() => checkProfilerBundle(stale, entries, report), /CSV for Example/);
  }
});
