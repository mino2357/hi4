#!/usr/bin/env node
// 実機の 2 L 級の直噴の過給機関の代表点と，標準の設定（S-31）の計算を並べる（Phase 3 の道具．2026-12-06）．
// 判定はしない（合わせ込まない．G-03 の C-7）．見るのは，桁と向きが実機の範囲に入っているか．
// 使い方：npm run realcheck -- [--jobs 2] [--cycles 60] [--part 160] [key=value ...（全部の点に足す．point の引数）]
//   --jobs   同時に走らせる本数（既定 2．開発機で普段使ってよいのは 2 コアまで）．点は 7 つ（全開 3，部分負荷 2，高い過給 2）
//   --cycles 全開の点のサイクルの数，--part 部分負荷の点のサイクルの数（スロットルを動かして BMEP を寄せるので長い）
// 参考の範囲の出典は docs/changes/2026-12-06-core-physics-sources.md．
'use strict';
const { spawn, spawnSync } = require('child_process');
const path = require('path');

const root = path.resolve(__dirname, '..', '..');
const args = process.argv.slice(2);
const opt = (name, def) => {
  const i = args.indexOf(name);
  return i >= 0 ? Number(args[i + 1]) : def;
};
const jobs = opt('--jobs', 2);
const cycles = opt('--cycles', 60);
const part = opt('--part', 160);
const extra = args.filter((a) => a.includes('='));

const points = [
  { name: '1500 全開', a: ['kind=turbo', 'rpm=1500', `cycles=${cycles}`] },
  { name: '3000 全開', a: ['kind=turbo', 'rpm=3000', `cycles=${cycles}`] },
  { name: '5500 全開', a: ['kind=turbo', 'rpm=5500', `cycles=${cycles}`] },
  // 部分負荷：過給圧の目標を大気圧より下げて，ウェイストゲートを開けさせる（軽い負荷の運転の仕方．S-31 の手順 9 の 4）
  { name: '2000，0.2 MPa', a: ['kind=turbo', 'rpm=2000', 'psi=0.016', 'bmep=0.2', 'p_target=95', `cycles=${part}`] },
  { name: '2000，0.8 MPa', a: ['kind=turbo', 'rpm=2000', 'psi=0.038', 'bmep=0.8', 'p_target=95', `cycles=${part}`] },
  // 高い過給（燃焼の期間が短くなりすぎないかを見る．利用者の指示．2026-12-06）
  { name: '3000，目標 200 kPa', a: ['kind=turbo', 'rpm=3000', 'p_target=200', `cycles=${cycles}`] },
  { name: '3000，目標 250 kPa', a: ['kind=turbo', 'rpm=3000', 'p_target=250', `cycles=${cycles}`] },
];

// 行：[見出し，point の出力の欄から値を作る関数，参考の範囲（文字）]
const num = (d, k) => Number(d[k]);
const rows = [
  ['BMEP [MPa]', (d) => num(d, 'bmep_MPa').toFixed(3), '全開：2.34（最大トルク），1.87（6000 rpm）．過給圧の目標が違う（下の行で比べる）'],
  ['サージタンクの圧力 [kPa]', (d) => num(d, 'p_surge_kPa').toFixed(1), '全開：220 まで（B サイクル版）'],
  ['過給圧（スロットルの前）[kPa]', (d) => num(d, 'p_boost_kPa').toFixed(1), '–'],
  ['BMEP ÷ 過給圧 [–]', (d) => (num(d, 'bmep_MPa') * 1e3 / num(d, 'p_surge_kPa')).toFixed(1), '9.2（320 N·m，220 kPa から）'],
  ['BSFC [g/kWh]', (d) => num(d, 'bsfc_g_kWh').toFixed(0), '最良 233．2000 rpm，0.2 MPa で 337'],
  ['正味熱効率 [%]', (d) => num(d, 'bte_pct').toFixed(1), '最良 35.8．2000 rpm，0.2 MPa で 24.7．全開 25〜29'],
  ['θ50 [°ATDC]', (d) => num(d, 'th50_deg').toFixed(1), 'MBT 6〜8．ノックの限界で +8 以上．安定の限界 30'],
  ['点火 [°ATDC]', (d) => num(d, 'ign_deg').toFixed(1), '–'],
  ['燃焼の期間（燃えた割合 10〜90 %）[°]', (d) => num(d, 'burn1090_deg').toFixed(1), '速い燃焼の機関で 20 前後（点火から 10／50／90 % が 15／25／35°）'],
  ['ノックの指標（区切りでの値）[–]', (d) => num(d, 'ik_max').toFixed(2), '（1 以上でノック）'],
  ['当量比 [–]', (d) => num(d, 'phi_cyl').toFixed(3), '増量の境目：タービンの前 1203 K'],
  ['タービンの前の温度 [K]', (d) => num(d, 't3_K').toFixed(0), '許容 1223（Audi），1323（Garrett）'],
  ['サージタンクの温度 [K]', (d) => num(d, 't_surge_K').toFixed(0), '313'],
  ['残留ガスの割合 [%]', (d) => (100 * num(d, 'xb_ivc')).toFixed(1), '吸気 93 kPa で 8〜9，40 kPa で 15〜16（圧縮比 8.5，1400 rpm）'],
  ['PMEP [kPa]', (d) => (1e3 * num(d, 'pmep_MPa')).toFixed(0), '（開けた資料に map が無い）'],
  ['FMEP [kPa]', (d) => (1e3 * num(d, 'fmep_MPa')).toFixed(0), 'モータリング（ポンプと補機を含む）：2000 rpm で 147，5500 rpm で 331'],
  ['筒内の壁への熱 [%]', (d) => num(d, 'q_cyl_pct').toFixed(1), '冷却の全部で 17〜27.5（全負荷．排気ポートの分を含む）'],
  ['排気の顕熱 ＋ 管の壁への熱 [%]', (d) => (num(d, 'dh_sens_pct') + num(d, 'q_pipe_pct')).toFixed(1), '排気 34〜45（全負荷）'],
  ['コンプレッサの圧力比 [–]', (d) => num(d, 'pr_comp').toFixed(2), '–'],
  ['コンプレッサの効率 [–]', (d) => num(d, 'eta_c_map').toFixed(2), '0.58（チョークの線）〜0.80（峰）'],
  ['コンプレッサの出口の温度 [K]', (d) => num(d, 't_comp_out_K').toFixed(0), '圧力比 1.5 で 347〜354，2.0 で 385〜398'],
  ['過給機の回転数 [krpm]', (d) => num(d, 'n_tc_krpm').toFixed(0), '–'],
  ['タービンの前の圧力 [kPa]', (d) => num(d, 'p3_kPa').toFixed(0), '–'],
  ['WGV の開度 [–]', (d) => num(d, 'wg').toFixed(2), '–'],
  ['スロットルの開口の比 [–]', (d) => num(d, 'psi').toFixed(4), '–'],
  ['最後の 5 サイクルの BMEP の動き [相対]', (d) => num(d, 'd_bmep_5cyc').toExponential(1), '（周期定常なら 0）'],
];

const build = spawnSync('cargo', ['build', '--release', '-q', '-p', 'hi4-bench', '--bin', 'point'], { cwd: root, stdio: 'inherit' });
if (build.status !== 0) process.exit(build.status || 1);
const bin = path.join(root, 'target', 'release', 'point');

const results = new Array(points.length);
let next = 0;
const run = () =>
  new Promise((resolve) => {
    const i = next++;
    if (i >= points.length) return resolve();
    const p = spawn(bin, [...points[i].a, ...extra], { cwd: root });
    let out = '';
    p.stdout.on('data', (b) => (out += b));
    p.stderr.on('data', (b) => process.stderr.write(b));
    p.on('close', () => {
      const d = {};
      for (const kv of out.trim().split(/\s+/)) {
        const j = kv.indexOf('=');
        if (j > 0) d[kv.slice(0, j)] = kv.slice(j + 1);
      }
      results[i] = d;
      process.stderr.write(`済み：${points[i].name}\n`);
      resolve(run());
    });
  });

Promise.all(Array.from({ length: Math.max(1, jobs) }, run)).then(() => {
  const bad = results.findIndex((d) => !d || d.error || !d.bmep_MPa);
  if (bad >= 0) {
    console.error(`求まらなかった点：${points[bad].name} ${results[bad] && results[bad].error ? results[bad].error : ''}`);
    process.exit(1);
  }
  console.log(`| 指標 | ${points.map((p) => p.name).join(' | ')} | 実機の参考の値 |`);
  console.log(`| :--- | ${points.map(() => '---:').join(' | ')} | :--- |`);
  for (const [label, f, ref] of rows) console.log(`| ${label} | ${results.map((d) => f(d)).join(' | ')} | ${ref} |`);
});
