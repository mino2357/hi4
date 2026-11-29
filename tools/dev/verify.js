#!/usr/bin/env node
/* 実装の完了の判定（CLAUDE.md の実装の段階の決まり 6）：文書の点検 → 照合 → clippy → テスト → WebAssembly の作成．1 つでも落ちたら終了コード 1． */
'use strict';
const {spawnSync}=require('child_process'),root=require('path').resolve(__dirname,'../..');
const steps=[['文書の点検','npm',['run','-s','check']],['照合','node',['tools/dev/trace.js']],
 ['clippy','cargo',['clippy','--workspace','--all-targets','--','-D','warnings']],
 ['テスト','cargo',['test','--release','--workspace']],
 ['WebAssembly の作成','cargo',['build','--release','-p','hi4-wasm','--target','wasm32-unknown-unknown']]];
for(const[name,cmd,args]of steps){console.log('== '+name);const r=spawnSync(cmd,args,{cwd:root,stdio:'inherit'});if(r.status!==0){console.log('[verify] '+name+' で落ちた');process.exit(1)}}
console.log('verify OK');
