import assert from 'node:assert/strict';
import { spawnSync } from 'node:child_process';
import {
  existsSync, mkdirSync, mkdtempSync, readdirSync, readFileSync, rmSync,
  writeFileSync,
} from 'node:fs';
import { tmpdir } from 'node:os';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { test } from 'node:test';

const SCRIPT = fileURLToPath(new URL('../tools/stage_remote_engine.mjs', import.meta.url));

function setupFixture(t) {
  const root = mkdtempSync(join(tmpdir(), 'stage-remote-engine-'));
  t.after(() => rmSync(root, { recursive: true, force: true }));
  const runDir = join(root, 'run');
  const holosphere = join(root, 'holosphere');
  const daydream = join(root, 'daydream');
  mkdirSync(runDir, { recursive: true });
  mkdirSync(join(holosphere, 'scripts'), { recursive: true });
  mkdirSync(join(daydream, 'scripts'), { recursive: true });
  mkdirSync(join(daydream, 'generated', 'shader', 'patterns'), { recursive: true });
  mkdirSync(join(daydream, 'docs', 'screenshots'), { recursive: true });

  writeFileSync(
    join(daydream, 'scripts', 'install-engine-bundle.mjs'),
    [
      "import { mkdirSync, readFileSync, realpathSync, writeFileSync } from 'node:fs';",
      "import { dirname, join } from 'node:path';",
      "import { fileURLToPath } from 'node:url';",
      '',
      'export function runtimePath(rel) {',
      "  return rel.startsWith('generated/') || rel.startsWith('docs/screenshots/');",
      '}',
      '',
      'export function verifyEngineBundle(bundlePath) {',
      "  const data = JSON.parse(readFileSync(bundlePath, 'utf8'));",
      '  if (process.env.HOLOSPHERE_BUNDLE_PIN !== data.pin) {',
      "    throw new Error('Pin mismatch');",
      '  }',
      '  return { entries: data.entries };',
      '}',
      '',
      'if (process.argv[1] && realpathSync(fileURLToPath(import.meta.url)) === realpathSync(process.argv[1])) {',
      "  const data = JSON.parse(readFileSync(process.argv[2], 'utf8'));",
      '  for (const [rel, content] of Object.entries(data.files ?? {})) {',
      '    const target = join(process.cwd(), rel);',
      '    mkdirSync(dirname(target), { recursive: true });',
      '    writeFileSync(target, content);',
      '  }',
      '}',
      '',
    ].join('\n'),
  );

  writeFileSync(
    join(holosphere, 'scripts', 'wasm_smoke.mjs'),
    [
      "import { readFileSync } from 'node:fs';",
      "const wasmJs = readFileSync(process.argv[2], 'utf8');",
      "if (wasmJs.includes('FAIL_SMOKE')) {",
      "  process.stderr.write('smoke failed\\n');",
      '  process.exit(1);',
      '}',
      '',
    ].join('\n'),
  );

  return { root, runDir, holosphere, daydream };
}

function runStage(fixture, bundleData, pin = 'pin-1') {
  const bundlePath = join(fixture.root, 'bundle.json');
  mkdirSync(dirname(bundlePath), { recursive: true });
  writeFileSync(bundlePath, JSON.stringify(bundleData));
  return spawnSync(
    process.execPath,
    [SCRIPT, fixture.runDir, bundlePath, fixture.holosphere, fixture.daydream, pin],
    { encoding: 'utf8', env: process.env },
  );
}

test('stage_remote_engine installs verified files, runs smoke, and records backup snapshot', (t) => {
  const fixture = setupFixture(t);
  const wasmPath = join(fixture.daydream, 'generated', 'holosphere_wasm.js');
  const patternPath = join(fixture.daydream, 'generated', 'shader', 'patterns', 'new.json');
  writeFileSync(wasmPath, 'old-wasm');

  const result = runStage(fixture, {
    pin: 'pin-1',
    entries: ['generated/holosphere_wasm.js', 'generated/shader/patterns/new.json'],
    files: {
      'generated/holosphere_wasm.js': 'new-wasm',
      'generated/shader/patterns/new.json': '{"v":2}',
    },
  });

  assert.equal(result.status, 0, result.stderr);
  assert.equal(readFileSync(wasmPath, 'utf8'), 'new-wasm');
  assert.equal(readFileSync(patternPath, 'utf8'), '{"v":2}');

  const backups = readdirSync(fixture.runDir).filter((name) => name.startsWith('previous-'));
  assert.equal(backups.length, 1);
  const backupDir = join(fixture.runDir, backups[0]);
  const snapshot = JSON.parse(readFileSync(join(backupDir, 'files.json'), 'utf8'));
  const byPath = new Map(snapshot.map((entry) => [entry.path, entry.existed]));
  assert.equal(byPath.get('generated/holosphere_wasm.js'), true);
  assert.equal(byPath.get('generated/shader/patterns/new.json'), false);
  assert.equal(
    readFileSync(join(backupDir, 'files', 'generated', 'holosphere_wasm.js'), 'utf8'),
    'old-wasm',
  );
});

test('stage_remote_engine rolls back existing and new files when smoke fails', (t) => {
  const fixture = setupFixture(t);
  const wasmPath = join(fixture.daydream, 'generated', 'holosphere_wasm.js');
  const extraPath = join(fixture.daydream, 'generated', 'new_extra.js');
  writeFileSync(wasmPath, 'old-wasm');

  const result = runStage(fixture, {
    pin: 'pin-1',
    entries: ['generated/holosphere_wasm.js', 'generated/new_extra.js'],
    files: {
      'generated/holosphere_wasm.js': 'FAIL_SMOKE',
      'generated/new_extra.js': 'extra',
    },
  });

  assert.notEqual(result.status, 0);
  assert.match(result.stderr, /Restored the previous Daydream engine files\./);
  assert.equal(readFileSync(wasmPath, 'utf8'), 'old-wasm');
  assert.equal(existsSync(extraPath), false);
});

test('stage_remote_engine rejects duplicate bundle paths and case collisions with managed files', (t) => {
  const dupFixture = setupFixture(t);
  const dupResult = runStage(dupFixture, {
    pin: 'pin-1',
    entries: ['generated/Foo.js', 'generated/foo.js'],
    files: {},
  });
  assert.notEqual(dupResult.status, 0);
  assert.match(dupResult.stderr, /Duplicate paths in the engine bundle manifest/);

  const caseFixture = setupFixture(t);
  const existingPath = join(caseFixture.daydream, 'generated', 'shader', 'patterns', 'Alpha.json');
  writeFileSync(existingPath, 'keep');
  const caseResult = runStage(caseFixture, {
    pin: 'pin-1',
    entries: ['generated/shader/patterns/alpha.json'],
    files: {
      'generated/shader/patterns/alpha.json': 'overwrite',
    },
  });
  assert.notEqual(caseResult.status, 0);
  assert.match(caseResult.stderr, /Case collision at engine path/);
  assert.equal(readFileSync(existingPath, 'utf8'), 'keep');
});
