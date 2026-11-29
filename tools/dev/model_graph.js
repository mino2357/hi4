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
if(require.main===module&&process.argv[2]!=='--md'){const out=process.argv[2];if(!out){console.log('使い方： node tools/dev/model_graph.js 出力.html');process.exit(1)}write(out)}
module.exports={build,write};
/* Markdown の 1 ファイル：node tools/dev/model_graph.js --md 出力.md
   流れの分類 → 部品 → 式の順．式ごとに，数式，定める量と使う量，上流と下流の式へのリンク，確かめること，もとの要求．最後に量の一覧 */
function markdown(out,check){const {files,reqs}=M.readAll(),A=M.analyze(files,reqs),D=build(),o=[];
 const defs={},uses={};for(const e of A.eqs){for(const q of e.defines)(defs[q]=defs[q]||[]).push(e.id);for(const q of e.uses)(uses[q]=uses[q]||[]).push(e.id)}
 const lk=id=>'[`'+id+'`](#'+id+')',qq=q=>A.qs[q]?A.qs[q].tex:q,R={};for(const r in D.R)R[r]=D.R[r];
 const math=e=>{const blk=files[e.file].split(/^### /m).find(b=>b.startsWith(e.id+'：'))||'',m=/```math\n([\s\S]*?)\n```/.exec(blk);return m?m[1]:''};
 const nodes=(files['tree.md']||'').split('\n').map(l=>/^\s*- (.+)$/.exec(l)).filter(Boolean).map(m=>m[1].trim());
 o.push('# hi4 の式の地図','','`docs/model/` から `npm run graph -- --md 出力.md` で作った 1 ファイル（手で書き換えない）．式の正本は `docs/model/eq-*.md`．',
  '','量 '+Object.keys(A.qs).length+' 個，式 '+A.eqs.length+' 本，確かめること '+A.ks.length+' 行．','',
  '式ごとに：**定める量**（この式が値を決める量），**使う量**（← の後は，その量を定める式），**上流**（この式が使う量を定める式），**下流**（この式が定める量を使う式）．判定は A 丸めの上界，B 収束の次数，C 名前を付けた設定，– 数で判定しない．','','## 目次','');
 for(let c=0;c<CL.length;c++){const ns=nodes.filter(n=>CMAP[n]===c&&A.eqs.some(e=>e.node===n));if(!ns.length)continue;
  o.push('- **'+CL[c]+'**：'+ns.map(n=>n+'（'+A.eqs.filter(e=>e.node===n).map(e=>lk(e.id)).join(' ')+'）').join('，'))}
 o.push('- [仮定と切替](#仮定と切替)','- [量の一覧](#量の一覧)','');
 {const t=(files['assumptions.md']||'').split('\n').filter(l=>/^\|/.test(l));o.push('## 仮定と切替','','「決定」は全体で 1 つの値．「切替」は設定で選ぶ別の形（式の見出しの「切替」）．「新しい式の無い値」は，その値のときに新しい式を足さず，既にある式で表すもの．','',...t,'')}
 for(let c=0;c<CL.length;c++){const ns=nodes.filter(n=>CMAP[n]===c&&A.eqs.some(e=>e.node===n));if(!ns.length)continue;o.push('## '+CL[c],'');
  for(const n of ns){const es=A.eqs.filter(e=>e.node===n),f=D.F[es[0].file];o.push('### '+n,'');
   const head=files[es[0].file].replace(/^---\n[\s\S]*?\n---\n/,'').split(/^### /m)[0].replace(/^# .*$/m,'').trim();if(head)o.push(head,'');
   for(const e of es){const up=new Map(),dn=new Map();
    for(const q of e.uses)for(const s of (defs[q]||[]))if(s!==e.id){if(!up.has(s))up.set(s,[]);up.get(s).push(q)}
    for(const q of e.defines)for(const s of (uses[q]||[]))if(s!==e.id){if(!dn.has(s))dn.set(s,[]);dn.get(s).push(q)}
    o.push('<a id="'+e.id+'"></a>','','#### '+e.id+'：'+e.title,'');
    const tags=[e.variant&&('切替：'+e.variant),e.kind&&('**'+e.kind+'**（保存の検査の対象）'),e.assumes&&('前提：'+e.assumes)].filter(Boolean);if(tags.length)o.push(tags.join('　'),'');
    o.push('```math',math(e),'```','');
    o.push('- 定める量：'+e.defines.map(q=>qq(q)+' '+(A.qs[q]?A.qs[q].mean+'［'+A.qs[q].unit+'］':'')).join('，'));
    if(e.uses.length)o.push('- 使う量：'+e.uses.map(q=>qq(q)+((defs[q]||[]).filter(s=>s!==e.id).length?' ← '+(defs[q]||[]).filter(s=>s!==e.id).map(lk).join(' '):'（'+(A.qs[q]?A.qs[q].kind:'')+'）')).join('，'));
    o.push('- 上流：'+([...up.keys()].map(lk).join(' ')||'無い（設定と入力だけ）'));
    o.push('- 下流：'+([...dn.keys()].map(lk).join(' ')||'無い（出力）'));
    const ks=A.ks.filter(k=>k.target.includes(e.id));o.push('- 確かめること：'+(ks.length?ks.map(k=>k.id+'（'+k.type+'，判定 '+k.tol+'）').join('，'):'式との一致（自動）'));
    const rs=D.E.find(x=>x.id===e.id).r;if(rs.length)o.push('- もとの要求：'+rs.map(r=>r+' '+(R[r]?R[r].t.replace(/&amp;/g,'&').replace(/&lt;/g,'<').replace(/&gt;/g,'>'):'')).join('，'));
    o.push('','[目次へ](#目次)','')}}}
 o.push('## 量の一覧','','| 番号 | 記号 | 意味 | 単位 | 種類 | 定める式 | 使う式 |','| :--- | :--- | :--- | :--- | :--- | :--- | :--- |');
 for(const q of Object.values(A.qs))o.push('| `'+q.id+'` | '+q.tex+' | '+q.mean+' | '+q.unit+' | '+q.kind+' | '+((defs[q.id]||[]).map(lk).join(' ')||'–')+' | '+((uses[q.id]||[]).map(lk).join(' ')||'–')+' |');
 const txt=o.join('\n')+'\n';if(check){if(!fs.existsSync(out)||fs.readFileSync(out,'utf8')!==txt){console.log('[式の地図] '+path.relative(root,out)+' が古い（npm run graph -- --md で作り直す）');process.exit(1)}return}
 fs.writeFileSync(out,txt);console.log(out+' を書いた（'+Math.round(fs.statSync(out).size/1024)+' KB）')}
if(require.main===module&&process.argv[2]==='--md'){const a=process.argv.slice(3),ck=a.includes('--check'),f=a.filter(x=>x!=='--check')[0];markdown(f||path.join(root,'docs/model/MAP.md'),ck)}
module.exports.markdown=markdown;
