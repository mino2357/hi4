#!/usr/bin/env node
/* 式のつながりをたどるページ：式の断片（docs/model/）から，1 つの HTML を作る（手で書き写さない）．
   使い方： node tools/dev/model_graph.js 出力.html
   式を選ぶと，その式が使う量を定める式（上）と，その式が定める量を使う式（下）が線でつながって並ぶ． */
'use strict';
const fs=require('fs'),path=require('path'),M=require('./model.js'),root=path.resolve(__dirname,'../..');
const esc=s=>s.replace(/&/g,'&amp;').replace(/</g,'&lt;').replace(/>/g,'&gt;');
const tex=s=>s.replace(/&/g,'&amp;').replace(/</g,'\\lt ').replace(/>/g,'\\gt ');
const inl=s=>s.split(/(\$[^$]+\$)/).map(p=>/^\$[^$]+\$$/.test(p)?'\\('+tex(p.slice(1,-1))+'\\)':esc(p).replace(/`([^`]+)`/g,'<code>$1</code>')).join('');
function build(){const {files,reqs}=M.readAll(),A=M.analyze(files,reqs);
 const Q={};for(const q of Object.values(A.qs))Q[q.id]={t:inl(q.tex),m:inl(q.mean),u:q.unit,k:q.kind,n:q.node};
 /* 要求：題と状態，本文が名指しする式 */
 const R={},byEq={},rdir=path.join(root,'docs/requirements');
 for(const f of fs.readdirSync(rdir).filter(f=>/^R-\d\d\.md$/.test(f)).sort()){const s=fs.readFileSync(path.join(rdir,f),'utf8'),id=f.slice(0,4);
  R[id]={t:esc((/^title: (.*)$/m.exec(s)||[])[1]||''),s:(/^status: (.*)$/m.exec(s)||[])[1]||''};
  for(const m of s.matchAll(/E-([A-Z]{1,2})(\d\d)(?:〜E-\1(\d\d))?/g)){const a=+m[2],b=m[3]?+m[3]:a;for(let k=a;k<=b;k++){const e='E-'+m[1]+String(k).padStart(2,'0');(byEq[e]=byEq[e]||new Set()).add(id)}}}
 const E=A.eqs.map(e=>{const blk=files[e.file].split(/^### /m).find(b=>b.startsWith(e.id+'：'))||'',m=/```math\n([\s\S]*?)\n```/.exec(blk);
  return {id:e.id,t:inl(e.title),n:e.node,f:e.file,d:e.defines,u:e.uses,k:e.kind,a:e.assumes,v:e.variant,x:tex(m?m[1]:''),r:[...(byEq[e.id]||[])].sort()}});
 const K=A.ks.map(k=>({id:k.id,r:k.crit,ty:k.type,tg:k.target,tx:inl(k.text),tol:k.tol}));
 /* 部品ごとの説明：式のファイルの，題と，最初の式までの文 */
 const F={};for(const f of Object.keys(files).filter(f=>/^eq-/.test(f))){const body=files[f].replace(/^---\n[\s\S]*?\n---\n/,''),head=body.split(/^### /m)[0],h1=(/^# (.*)$/m.exec(head)||[])[1]||'';
  F[f]={h:inl(h1.replace(/^式：/,'')),p:head.replace(/^# .*$/m,'').trim().split(/\n\s*\n/).filter(Boolean).map(inl)}}
 const N=(files['tree.md']||'').split('\n').map(l=>/^(\s*)- (.+)$/.exec(l)).filter(Boolean).map(m=>({n:m[2].trim(),d:m[1].length/2}));
 const C={};for(const e of E){if(CMAP[e.n]===undefined)throw new Error('節点 '+e.n+' の分類が無い（model_graph.js の CMAP に加える）');C[e.n]=CMAP[e.n]}
 return {Q,E,K,R,F,N,C,CL,count:{q:Object.keys(Q).length,e:E.length,k:K.length}}}
/* 流れに沿った分類（図の「分け方」に使う）．節点 → 分類．管と容積の式は吸気と排気で共通なので，別の分類にする */
const CL=['吸気','コンプレッサー','筒内','排気','タービン','管（吸気と排気で共通）','全体（回転，指標）'];
const CMAP={'インタークーラ':0,'スロットルと再循環弁':0,'EGR':0,'コンプレッサ':1,'過給圧':1,
 '幾何':2,'弁':2,'筒内の気体':2,'燃焼':2,'筒内の壁':2,'噴射':2,'ノック':2,'化学':2,'燃料':2,
 'センサ':3,'音':3,'タービン':4,'ウェイストゲート':4,'軸':4,'簡易計算':4,
 '流れ':5,'熱物性':5,'壁':5,'管端':5,'容積':5,'合流部':5,'オリフィス':5,'回転系':6,'運転と指標':6,'損失の分解':6};
const PAGE=fs.readFileSync(path.join(__dirname,'model_graph.tpl.html'),'utf8');
function write(out){const D=build(),json=JSON.stringify(D).replace(/</g,'\\u003c');
 fs.writeFileSync(out,PAGE.replace('/*DATA*/null',()=>json));console.log(out+' を書いた（式 '+D.count.e+' 本，量 '+D.count.q+' 個，'+Math.round(fs.statSync(out).size/1024)+' KB）')}
if(require.main===module){const out=process.argv[2];if(!out){console.log('使い方： node tools/dev/model_graph.js 出力.html');process.exit(1)}write(out)}
module.exports={build,write};
