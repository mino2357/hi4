#!/usr/bin/env node
/* 照合：承認した仕様（docs/spec/S-nn.md）の「照合する式」「照合する確かめること」が，コードとテストにあるかを調べる（CLAUDE.md の実装の段階の決まり 4）．
   式は物理のコア（crates/hi4-core/src）のコメントの印（`E-xx`．範囲 E-E04〜E-E07 も読む），確かめることは物理のコアのテストの関数の名前（`fn k20_…`，`fn k43_k44_…`．#[ignore] の付いたものは数えない）．
   使い方： node tools/dev/trace.js         足りないものがあれば終了コード 1 */
'use strict';
const fs=require('fs'),path=require('path'),D=require('./docs.js'),root=D.root;
const expand=s=>{const out=new Set();for(const m of s.matchAll(/([EK])-([A-Z]{0,2})(\d{2,3})(?:〜\1-\2(\d{2,3}))?/g)){const a=+m[3],b=m[4]?+m[4]:a;for(let k=a;k<=b;k++)out.add(m[1]+'-'+m[2]+String(k).padStart(2,'0'))}return out};
const readAll=(d,keep=()=>true)=>{const rs=[];const walk=d=>{if(!fs.existsSync(d))return;for(const f of fs.readdirSync(d)){const p=path.join(d,f);if(f==='target')continue;const st=fs.statSync(p);if(st.isDirectory())walk(p);else if(f.endsWith('.rs')&&keep(f))rs.push(fs.readFileSync(p,'utf8'))}};walk(d);return rs.join('\n')};
// 式の印は，物理のコアのコード（crates/hi4-core/src）のコメントだけを数える（速さの測定や窓口のコメントは数えない．外部のレビュー 3 の P2-7-3）
// 確かめることは，普段の verify で走るテストで満たす（長い試験 tests/long_*.rs は数えない．利用者の決定．2026-12-01）
const code=readAll(path.join(root,'crates/hi4-core/src')),tests=readAll(path.join(root,'crates/hi4-core/tests'),f=>!/^long_/.test(f)),eqIn=new Set(),kIn=new Set();
for(const l of code.split('\n'))if(/\/\/|\/\*|\*/.test(l))for(const x of expand(l))if(x[0]==='E')eqIn.add(x);
// 確かめることは，物理のコアの #[test] の関数の名前だけを数える．#[ignore] の付いたテスト（測るだけ）と，テストでない関数は数えない
const tl=tests.split('\n');for(let i=0;i<tl.length;i++){const m=/^\s*(?:pub\s+)?fn ((?:k\d+_)+)/.exec(tl[i]);if(!m)continue;let j=i-1,ign=false,isTest=false;while(j>=0&&/^\s*(#\[|\/\/\/)/.test(tl[j])){if(/#\[ignore/.test(tl[j]))ign=true;if(/#\[test\]/.test(tl[j]))isTest=true;j--}if(isTest&&!ign)for(const n of m[1].match(/\d+/g))kIn.add('K-'+n)}
const L=D.load();let bad=0,nE=0,nK=0;
for(const it of L.items.filter(i=>i.kind==='S'&&i.fm.status==='承認')){
 const eqs=expand(((/照合する式：(.*)$/m.exec(it.body)||[])[1]||'').split('照合する確かめること')[0]),ks=expand((/照合する確かめること：(.*)$/m.exec(it.body)||[])[1]||'');
 const me=[...eqs].filter(e=>!eqIn.has(e)),mk=[...ks].filter(k=>!kIn.has(k));nE+=eqs.size;nK+=ks.size;
 if(me.length||mk.length){bad++;console.log('[照合] '+it.id+'：'+(me.length?'コードに印の無い式 '+me.join(' '):'')+(mk.length?(me.length?'，':'')+'テストの無い確かめること '+mk.join(' '):''))}}
if(bad)process.exit(1);
console.log('照合 OK（承認した仕様の式 '+nE+' 本，確かめること '+nK+' 行）');
