# hi4

直列 4 気筒・直噴・ターボ過給のガソリン機関を，吸気口から排気口まで 1 次元の圧縮性流れ（1D CFD）で解き，吸排気の脈動を見えるようにするシミュレータ．前身は単気筒・0 次元の `ice_2026`．

承認済みの要件（R-01〜R-36）と仕様（S-01〜S-31）の数理モデルの実装がある（2026-12-06 の時点）．画面（`web/`）はまだ無い．

- 構成：
  - `crates/hi4-core`：数理モデルの実装（管，気筒，燃焼，合流部，過給機，制御，損失の内訳．ブラウザに依存しない）
  - `crates/hi4-wasm`：WebAssembly の薄い窓口
  - `crates/hi4-bench`：速さと指標を測る道具（`profile`，`steady`，`point`）
  - `docs/model/`：式，量，確かめることの正本．`docs/requirements/`，`docs/spec/`：要件と仕様
- 索引：[`docs/INDEX.md`](docs/INDEX.md)（現象の採否，設計の案，未決，企画，要件，仕様．自動生成）
- 目的：[`docs/plan/G-01.md`](docs/plan/G-01.md)，対象の機関：[`docs/plan/G-05.md`](docs/plan/G-05.md)
- 進め方と，文書の読み方：[`CLAUDE.md`](CLAUDE.md)．引継ぎ：`docs/changes/` のいちばん新しい `*-handover.md`

```
npm run scope -- P-23           # その番号の作業で読むファイル
npm run check                   # 文書の点検
npm run verify                  # 実装の完了の判定（点検，照合，clippy，テスト，WebAssembly の作成）
npm run profile -- turbo 3000   # 4 気筒（標準の設定）の 1 サイクルの時間の内訳
cargo run --release -p hi4-bench --bin point -- kind=turbo rpm=3000   # 運転点 1 つの指標
```

標準の設定（`Inline4::standard_na`，`standard_turbo`．S-31）は架空の 2 L の機関で，値は実機の結果に合わせ込んでいない．
