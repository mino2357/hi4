#!/usr/bin/env node
/* WebAssembly（リリースの作成）の速さを Node で測る（S-01 の「測ること」）．先に `cargo build --release -p hi4-wasm --target wasm32-unknown-unknown`．
   使い方： node tools/dev/bench_wasm.js [セルの数 750] [ステップの数 10000] */
'use strict';
const fs=require('fs'),path=require('path');
const file=path.resolve(__dirname,'../../target/wasm32-unknown-unknown/release/hi4_wasm.wasm');
const n=+(process.argv[2]||750),steps=+(process.argv[3]||10000);
WebAssembly.instantiate(fs.readFileSync(file),{}).then(({instance})=>{const f=instance.exports.hi4_bench_pipe;f(n,200);
 const t0=process.hrtime.bigint(),t=f(n,steps),s=Number(process.hrtime.bigint()-t0)/1e9;
 console.log('wasm (node '+process.version+'): cells='+n+' steps='+steps+' time='+s.toFixed(3)+'s sim_t='+t.toExponential(6)+'s ns_per_cell_stage='+(s*1e9/(n*steps*3)).toFixed(1))});
