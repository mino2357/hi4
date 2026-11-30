#!/usr/bin/env node
/* スマートフォンのブラウザで WebAssembly の速さを測るページ（単一の HTML．WebAssembly を base64 で中に入れる）．
   先に `cargo build --release -p hi4-wasm --target wasm32-unknown-unknown`．使い方： node tools/dev/bench_page.js 出力.html */
'use strict';
const fs=require('fs'),path=require('path');
const wasm=fs.readFileSync(path.resolve(__dirname,'../../target/wasm32-unknown-unknown/release/hi4_wasm.wasm')).toString('base64');
const out=process.argv[2];if(!out){console.log('使い方： node tools/dev/bench_page.js 出力.html');process.exit(1)}
fs.writeFileSync(out,`<title>hi4 速さの測定</title>
<meta name="claude:viewport-fit-sides" content="cover">
<style>
:root{--bg:#f6f8fa;--fg:#17212b;--mute:#566575;--line:#cfd8e1;--accent:#0b5c8a;--surf:#fff}
@media (prefers-color-scheme:dark){:root:not([data-theme="light"]){--bg:#0f1419;--fg:#e4eaf0;--mute:#9babb9;--line:#2e3a46;--accent:#6cb8e6;--surf:#18212a;color-scheme:dark}}
:root[data-theme="dark"]{--bg:#0f1419;--fg:#e4eaf0;--mute:#9babb9;--line:#2e3a46;--accent:#6cb8e6;--surf:#18212a;color-scheme:dark}
body{background:var(--bg);color:var(--fg);font-family:"Hiragino Sans","Noto Sans JP",system-ui,sans-serif;line-height:1.7;padding-left:max(16px,env(safe-area-inset-left,0px));padding-right:max(16px,env(safe-area-inset-right,0px));padding-block:24px}
main{max-width:36rem;margin:0 auto;display:flex;flex-direction:column;gap:14px}
h1{font-size:1.3rem;margin:0}p{margin:0}.m{color:var(--mute);font-size:.9rem}
button{font:inherit;padding:10px 18px;border-radius:8px;border:1px solid var(--accent);background:var(--accent);color:var(--bg);cursor:pointer;align-self:flex-start}
button:disabled{opacity:.5}
pre{background:var(--surf);border:1px solid var(--line);border-radius:8px;padding:12px;white-space:pre-wrap;font-size:.85rem;margin:0;user-select:all}
</style>
<main>
<h1>hi4 段階 1c：WebAssembly の速さ</h1>
<p class="m">管 1 本（セル 750 個，長さ 7.5 m，閉じた管，中央に圧力の山）を進め，セル 1 つ・段 1 つあたりの時間を測ります．比熱が一定の空気（1 万ステップ）と，6 成分の気体の 4 つ（空気 300 K，既燃ガス 1150 K，既燃ガス 2000 K，新気と既燃ガスの境目．各 200 ステップ）を，反応なしと反応ありで．2〜3 分かかります．画面を消さずに待ってください．</p>
<button id="go">測る</button>
<pre id="out">（まだ測っていない）</pre>
<p class="m">結果の枠を長押しして全部を選び，コピーして送ってください．</p>
</main>
<script>
const b64="${wasm}";
const bytes=Uint8Array.from(atob(b64),c=>c.charCodeAt(0));
const out=document.getElementById('out'),go=document.getElementById('go');
go.addEventListener('click',async()=>{go.disabled=true;out.textContent='測っています…';await new Promise(r=>setTimeout(r,50));
 try{const {instance}=await WebAssembly.instantiate(bytes,{});const f=instance.exports.hi4_bench_pipe_mode;
  const names=['比熱が一定の空気','6 成分の空気 300 K','既燃ガス 1150 K','既燃ガス 2000 K','新気と既燃ガスの境目'];
  const ref={0:'1.231656e-1',1:'2.563348e-3',2:'1.359203e-3',3:'1.040445e-3',4:'1.452999e-3',11:'2.563348e-3',12:'1.359203e-3',13:'1.043186e-3',14:'1.452999e-3'};
  const modes=[0,1,2,3,4,11,12,13,14];
  const lines=[];
  for(const m of modes){const st=m===0?10000:200;f(750,20,m);
   const t0=performance.now();const t=f(750,st,m);const s=(performance.now()-t0)/1000;
   lines.push('mode='+m+'（'+names[m%10]+(m>10?'，反応あり':'')+'）: steps='+st+' time='+s.toFixed(3)+'s ns_per_cell_stage='+(s*1e9/(750*st*3)).toFixed(1)+' sim_t='+t.toExponential(6)+'（Node '+ref[m]+'）');
   out.textContent='測っています…（'+lines.length+' / 9）\n'+lines.join('\n');await new Promise(r=>setTimeout(r,30))}
  out.textContent='wasm (browser) cells=750\n'+lines.join('\n')+'\nUA='+navigator.userAgent+'\ncores='+(navigator.hardwareConcurrency||'?')}
 catch(e){out.textContent='測れなかった：'+e}
 go.disabled=false});
</script>
`);console.log(out+' を書いた（'+Math.round(fs.statSync(out).size/1024)+' KB）');
