import { spawnSync } from 'node:child_process';
import {
  copyFileSync, lstatSync, mkdirSync, mkdtempSync, readdirSync, rmSync,
  writeFileSync,
} from 'node:fs';
import { dirname, join } from 'node:path';
import { pathToFileURL } from 'node:url';

const [runDirectory, bundle, holosphere, daydream, pin] = process.argv.slice(2);
const installer = join(daydream, 'scripts/install-engine-bundle.mjs');
const { runtimePath, verifyEngineBundle } = await import(pathToFileURL(installer));
process.env.HOLOSPHERE_BUNDLE_PIN = pin;
const { entries } = verifyEngineBundle(bundle, daydream);
if (new Set(entries.map((path) => path.toLowerCase())).size !== entries.length) {
  throw new Error('Duplicate paths in the engine bundle manifest');
}

function entryAt(path) {
  const entry = lstatSync(path, { throwIfNoEntry: false });
  if (entry?.isSymbolicLink()) throw new Error('Linked engine path: ' + path);
  return entry;
}

function * managedFiles(relative) {
  const directory = join(daydream, relative);
  const entry = entryAt(directory);
  if (!entry) return;
  if (!entry.isDirectory()) throw new Error('Expected engine directory: ' + directory);
  for (const item of readdirSync(directory)) {
    const child = relative + '/' + item;
    const stat = entryAt(join(daydream, child));
    if (stat.isDirectory()) yield * managedFiles(child);
    else if (runtimePath(child)) yield child;
  }
}

function fileAt(relative) {
  const parts = relative.split('/');
  let parent = daydream;
  for (const part of parts.slice(0, -1)) {
    parent = join(parent, part);
    const stat = entryAt(parent);
    if (stat && !stat.isDirectory()) throw new Error('Expected engine directory: ' + parent);
  }
  const path = join(parent, parts.at(-1));
  const stat = entryAt(path);
  if (stat && !stat.isFile()) throw new Error('Expected engine file: ' + path);
  return stat;
}

function run(script, args, cwd) {
  const child = spawnSync(process.execPath, [script, ...args], { cwd, stdio: 'inherit' });
  if (child.error) throw child.error;
  if (child.status !== 0) throw new Error(script + ' failed (' + (child.status ?? child.signal) + ')');
}

for (const relative of ['generated', 'generated/shader', 'docs']) {
  const directory = join(daydream, relative);
  const stat = entryAt(directory);
  if (stat && !stat.isDirectory()) throw new Error('Expected engine directory: ' + directory);
}

const affected = new Map();
for (const path of [
  ...entries,
  ...managedFiles('generated/shader/patterns'),
  ...managedFiles('docs/screenshots'),
]) {
  const folded = path.toLowerCase();
  if (affected.has(folded) && affected.get(folded) !== path) {
    throw new Error('Case collision at engine path: ' + path);
  }
  affected.set(folded, path);
}

const backup = mkdtempSync(join(runDirectory, 'previous-'));
const snapshot = [];
for (const path of affected.values()) {
  const existed = Boolean(fileAt(path));
  if (existed) {
    const destination = join(backup, 'files', path);
    mkdirSync(dirname(destination), { recursive: true });
    copyFileSync(join(daydream, path), destination);
  }
  snapshot.push({ path, existed });
}
writeFileSync(join(backup, 'files.json'), JSON.stringify(snapshot, null, 2));

try {
  run(installer, [bundle, '.'], daydream);
  run(join(holosphere, 'scripts/wasm_smoke.mjs'), [join(daydream, 'generated/holosphere_wasm.js')], holosphere);
} catch (error) {
  const errors = [error];
  for (const { path, existed } of snapshot) {
    try {
      if (existed) copyFileSync(join(backup, 'files', path), join(daydream, path));
      else rmSync(join(daydream, path), { force: true });
    } catch (restoreError) {
      errors.push(restoreError);
    }
  }
  if (errors.length > 1) {
    throw new AggregateError(errors, 'Rollback incomplete. Recovery files: ' + backup, { cause: error });
  }
  console.error('Restored the previous Daydream engine files.');
  throw error;
}
