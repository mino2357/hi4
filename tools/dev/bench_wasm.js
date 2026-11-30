#!/usr/bin/env node
/* WebAssembly（リリースの作成）の速さを Node で測る（S-01，S-03 の「測ること」）．先に `cargo build --release -p hi4-wasm --target wasm32-unknown-unknown`．
   使い方： node tools/dev/bench_wasm.js [セルの数 750] [ステップの数 10000] [mode 0〜4，11〜14（反応あり）．省くと全部．0 以外はステップを 1/5 にする] */
'use strict';
const fs=require('fs'),path=require('path');
const file=path.resolve(__dirname,'../../target/wasm32-unknown-unknown/release/hi4_wasm.wasm');
const n=+(process.argv[2]||750),steps=+(process.argv[3]||10000);
const modes=process.argv[4]!==undefined?[+process.argv[4]]:[0,1,2,3,4,11,12,13,14];
const names=['比熱が一定の空気','6 成分の空気 300 K','既燃ガス 1150 K','既燃ガス 2000 K','新気と既燃ガスの境目'];
WebAssembly.instantiate(fs.readFileSync(file),{}).then(({instance})=>{const f=instance.exports.hi4_bench_pipe_mode;
 for(const m of modes){const st=m===0?steps:Math.floor(steps/5);f(n,20,m);
  const t0=process.hrtime.bigint(),t=f(n,st,m),s=Number(process.hrtime.bigint()-t0)/1e9;
  console.log('wasm (node '+process.version+') mode='+m+'（'+names[m%10]+(m>10?'，反応あり':'')+'）: cells='+n+' steps='+st+' time='+s.toFixed(3)+'s sim_t='+t.toExponential(6)+'s ns_per_cell_stage='+(s*1e9/(n*st*3)).toFixed(1))}
 if(process.argv[4]===undefined){const g=instance.exports.hi4_bench_system;for(const r of [0,1,10,11]){const st=Math.floor(steps/5);g(200,20,r);
  const t0=process.hrtime.bigint(),t=g(200,st,r),s=Number(process.hrtime.bigint()-t0)/1e9;
  console.log('wasm (node '+process.version+') 系（管 4 本 × 200 セル，容積 0 は '+(r>=10?'合流部':'容積')+'，既燃ガス 1150 K，反応 '+(r%10?'あり':'なし')+'）: steps='+st+' time='+s.toFixed(3)+'s sim_t='+t.toExponential(6)+'s ns_per_pipe_cell_stage='+(s*1e9/(800*st*3)).toFixed(1))}}});
