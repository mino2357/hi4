#!/usr/bin/env node
/* 照合：承認した仕様（docs/spec/S-nn.md）の「照合する式」「照合する確かめること」が，コードとテストにあるかを調べる（CLAUDE.md の実装の段階の決まり 4）．
   式は Rust のコードの中の印（`E-xx`．範囲 E-E04〜E-E07 も読む），確かめることはテストの関数の名前（`fn k20_…`，`fn k43_k44_…`）．
   使い方： node tools/dev/trace.js         足りないものがあれば終了コード 1 */
'use strict';
const fs=require('fs'),path=require('path'),D=require('./docs.js'),root=D.root;
const expand=s=>{const out=new Set();for(const m of s.matchAll(/([EK])-([A-Z]{0,2})(\d{2,3})(?:〜\1-\2(\d{2,3}))?/g)){const a=+m[3],b=m[4]?+m[4]:a;for(let k=a;k<=b;k++)out.add(m[1]+'-'+m[2]+String(k).padStart(2,'0'))}return out};
const rs=[];const walk=d=>{if(!fs.existsSync(d))return;for(const f of fs.readdirSync(d)){const p=path.join(d,f);if(f==='target')continue;const st=fs.statSync(p);if(st.isDirectory())walk(p);else if(f.endsWith('.rs'))rs.push(fs.readFileSync(p,'utf8'))}};
walk(path.join(root,'crates'));
const code=rs.join('\n'),eqIn=new Set(),kIn=new Set();
for(const l of code.split('\n'))if(/\/\/|\/\*|\*/.test(l))for(const x of expand(l))if(x[0]==='E')eqIn.add(x);
for(const m of code.matchAll(/fn ((?:k\d+_)+)/g))for(const n of m[1].match(/\d+/g))kIn.add('K-'+n);
const L=D.load();let bad=0,nE=0,nK=0;
for(const it of L.items.filter(i=>i.kind==='S'&&i.fm.status==='承認')){
 const eqs=expand(((/照合する式：(.*)$/m.exec(it.body)||[])[1]||'').split('照合する確かめること')[0]),ks=expand((/照合する確かめること：(.*)$/m.exec(it.body)||[])[1]||'');
 const me=[...eqs].filter(e=>!eqIn.has(e)),mk=[...ks].filter(k=>!kIn.has(k));nE+=eqs.size;nK+=ks.size;
 if(me.length||mk.length){bad++;console.log('[照合] '+it.id+'：'+(me.length?'コードに印の無い式 '+me.join(' '):'')+(mk.length?(me.length?'，':'')+'テストの無い確かめること '+mk.join(' '):''))}}
if(bad)process.exit(1);
console.log('照合 OK（承認した仕様の式 '+nE+' 本，確かめること '+nK+' 行）');
