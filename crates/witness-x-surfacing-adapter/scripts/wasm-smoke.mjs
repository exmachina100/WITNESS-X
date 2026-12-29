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

import {previewRankedQuadsJson} from '../pkg/witness_x_surfacing_adapter.js';
import {runRankedQuadCases} from './ranked-quad-cases.mjs';
const rankedFixture=await readFile(new URL('../tests/fixtures/ranked_quad_request.json',import.meta.url),'utf8');
console.log(runRankedQuadCases(previewRankedQuadsJson,rankedFixture));

import {previewSpatialHolesJson} from '../pkg/witness_x_surfacing_adapter.js';
import {runSpatialHolesCases} from './spatial-holes-cases.mjs';
const holesFixture=await readFile(new URL('../tests/fixtures/spatial_holes_requests.jsonl', import.meta.url),'utf8');
console.log(runSpatialHolesCases(previewSpatialHolesJson,holesFixture));

import {runFanMultispanTrimCases} from './fan-multispan-trim-cases.mjs';
const fanFixture=await readFile(new URL('../tests/fixtures/fan_multispan_trim_request.json', import.meta.url),'utf8');
console.log(runFanMultispanTrimCases(fillSurfaceJson,fanFixture));

import {Disposable3dxSession} from '../pkg/witness_x_surfacing_adapter.js';
import {runDisposable3dxCases} from './disposable-3dx-cases.mjs';
console.log(runDisposable3dxCases(Disposable3dxSession,boxFixture));

import {runUniformSpanCases} from './uniform-span-cases.mjs';
console.log(runUniformSpanCases(fillSurfaceJson));

import {previewMixedNetworkGuidesJson} from '../pkg/witness_x_surfacing_adapter.js';
import {runFullFaceBridgeCases} from './full-face-bridge-cases.mjs';
console.log(runFullFaceBridgeCases(fillSurfaceJson,boxFixture));
import {runCornerDispatchCases} from './corner-dispatch-cases.mjs';
console.log(runCornerDispatchCases(Disposable3dxSession,boxFixture));
import {runFreeFanCases} from './free-fan-cases.mjs';
console.log(runFreeFanCases(fillSurfaceJson));
import {runMixedNetworkGuideCases} from './mixed-network-guide-cases.mjs';
console.log(runMixedNetworkGuideCases(previewMixedNetworkGuidesJson));
import {runAlignedQuadCases} from './aligned-quad-cases.mjs';
console.log(runAlignedQuadCases(fillSurfaceJson));
import {runClosedTrimDispatchCases} from './closed-trim-dispatch-cases.mjs';
console.log(runClosedTrimDispatchCases(Disposable3dxSession,closedFixture));
import {runRegenerateCases} from './regenerate-dispatch-cases.mjs';
console.log(runRegenerateCases(Disposable3dxSession));
