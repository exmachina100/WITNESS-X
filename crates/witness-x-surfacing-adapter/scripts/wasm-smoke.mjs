import {readFile} from 'node:fs/promises';
import {initSync, fillSurfaceJson} from '../pkg/witness_x_surfacing_adapter.js';
const wasmBytes = await readFile(new URL('../pkg/witness_x_surfacing_adapter_bg.wasm', import.meta.url));
initSync({module: wasmBytes});
import {runCases} from './wasm-cases.mjs';
console.log(runCases(fillSurfaceJson));
