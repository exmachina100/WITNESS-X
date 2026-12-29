import {readFile} from 'node:fs/promises';
import {initSync, fillSurfaceJson} from '../pkg/witness_x_surfacing_adapter.js';
const wasmBytes = await readFile(new URL('../pkg/witness_x_surfacing_adapter_bg.wasm', import.meta.url));
initSync({module: wasmBytes});
import {runCases} from './wasm-cases.mjs';
console.log(runCases(fillSurfaceJson));
import {proposeCornerApproximationJson} from '../pkg/witness_x_surfacing_adapter.js';
import {runApproximationCases,runCurvatureApproximationCases} from './approximation-cases.mjs';
const boxFixture=await readFile(new URL('../tests/fixtures/top_box_requests.jsonl', import.meta.url),'utf8');
console.log(runApproximationCases(fillSurfaceJson, proposeCornerApproximationJson, boxFixture));
console.log(runCurvatureApproximationCases(fillSurfaceJson,proposeCornerApproximationJson));

import {previewClosedTrimRingJson} from '../pkg/witness_x_surfacing_adapter.js';
import {runClosedTrimRingCases} from './closed-trim-ring-cases.mjs';
const closedFixture=await readFile(new URL('../tests/fixtures/closed_trim_ring_requests.jsonl', import.meta.url),'utf8');
console.log(runClosedTrimRingCases(previewClosedTrimRingJson,closedFixture));
