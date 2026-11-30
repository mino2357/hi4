#!/usr/bin/env node
/* 実装の完了の判定（CLAUDE.md の実装の段階の決まり 6）：文書の点検 → 照合 → clippy → テスト → WebAssembly の作成．1 つでも落ちたら終了コード 1．
   テストは，テスト用のプロファイル（test-opt：release の最適化 ＋ debug_assert ＋ 桁あふれの検査）で作り，テストの実行ファイルを同時に走らせる． */
'use strict';
const {spawnSync,spawn}=require('child_process'),root=require('path').resolve(__dirname,'../..');
function run(name,cmd,args){console.log('== '+name);const r=spawnSync(cmd,args,{cwd:root,stdio:'inherit'});if(r.status!==0){console.log('[verify] '+name+' で落ちた');process.exit(1)}}
async function tests(){
  console.log('== テスト');
  const t0=Date.now();
  const b=spawnSync('cargo',['test','--profile','test-opt','--workspace','--no-run','--message-format=json'],{cwd:root,encoding:'utf8',maxBuffer:1<<28,stdio:['ignore','pipe','inherit']});
  if(b.status!==0){console.log('[verify] テストの作成 で落ちた');process.exit(1)}
  const exes=b.stdout.split('\n').filter(l=>l.startsWith('{')).map(l=>JSON.parse(l)).filter(m=>m.reason==='compiler-artifact'&&m.profile&&m.profile.test&&m.executable).map(m=>({name:m.target.name+(m.target.kind.includes('lib')?'（lib）':''),exe:m.executable}));
  const res=await Promise.all(exes.map(e=>new Promise(ok=>{const s=Date.now();let out='';const p=spawn(e.exe,[],{cwd:root});p.stdout.on('data',d=>out+=d);p.stderr.on('data',d=>out+=d);p.on('close',c=>ok({...e,code:c,out,sec:(Date.now()-s)/1000}))})));
  let bad=false;
  for(const r of res){const line=(r.out.match(/test result:.*$/m)||['（結果の行が無い）'])[0];console.log((r.code===0?'  ok  ':'  NG  ')+r.name.padEnd(22)+' '+r.sec.toFixed(1).padStart(6)+' s  '+line);if(r.code!==0){bad=true;console.log(r.out)}}
  console.log('  テストの時間（作るのを含む）'+((Date.now()-t0)/1000).toFixed(1)+' s');
  if(bad){console.log('[verify] テスト で落ちた');process.exit(1)}
}
(async()=>{
  run('文書の点検','npm',['run','-s','check']);
  run('照合','node',['tools/dev/trace.js']);
  run('clippy','cargo',['clippy','--workspace','--all-targets','--','-D','warnings']);
  await tests();
  run('WebAssembly の作成','cargo',['build','--release','-p','hi4-wasm','--target','wasm32-unknown-unknown']);
  console.log('verify OK');
})();
