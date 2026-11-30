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
<h1>hi4 段階 1a：WebAssembly の速さ</h1>
<p class="m">管 1 本（セル 750 個，長さ 7.5 m，閉じた管，中央に圧力の山）を 1 万ステップ進め，セル 1 つ・段 1 つあたりの時間を測ります．20〜40 秒かかります．画面を消さずに待ってください．</p>
<button id="go">測る</button>
<pre id="out">（まだ測っていない）</pre>
<p class="m">結果の枠を長押しして全部を選び，コピーして送ってください．</p>
</main>
<script>
const b64="${wasm}";
const bytes=Uint8Array.from(atob(b64),c=>c.charCodeAt(0));
const out=document.getElementById('out'),go=document.getElementById('go');
go.addEventListener('click',async()=>{go.disabled=true;out.textContent='測っています…';await new Promise(r=>setTimeout(r,50));
 try{const {instance}=await WebAssembly.instantiate(bytes,{});const f=instance.exports.hi4_bench_pipe;f(750,200);
  const runs=[];let simt=0;for(let k=0;k<2;k++){const t0=performance.now();const t=f(750,10000);simt=t;const s=(performance.now()-t0)/1000;runs.push(s);out.textContent='測っています…（'+(k+1)+' / 2 回）';await new Promise(r=>setTimeout(r,30))}
  const s=Math.min(...runs);
  out.textContent='wasm (browser): cells=750 steps=10000 time='+s.toFixed(3)+'s ns_per_cell_stage='+(s*1e9/(750*10000*3)).toFixed(1)+' sim_t='+simt.toExponential(6)+'s（ネイティブ 1.232994e-1，Node 1.231656e-1 なら正しく計算した）\\nruns='+runs.map(x=>x.toFixed(3)).join(',')+'\\nUA='+navigator.userAgent+'\\ncores='+(navigator.hardwareConcurrency||'?')}
 catch(e){out.textContent='測れなかった：'+e}
 go.disabled=false});
</script>
`);console.log(out+' を書いた（'+Math.round(fs.statSync(out).size/1024)+' KB）');
