# NAGI の開発

静電 Vlasov–Poisson の並列シミュレーター。Fortran の本体（`src/`、`app/`）と Python の周辺（`python/nagi/`）からなる。
解いている式と解法は `docs/numerics.md`、入力は `docs/input.md`。

## 作り方と確かめ方

- build は `scripts/build.sh build`（`PROFILE=debug` で実行時検査つき）。実行ファイルは `build/PROFILE/bin/` に入る。
- テストは `sbatch scripts/verify.sbatch`（1 node で約 1 分）。`PROFILE=debug` も通す。pytest の引数を後ろに書ける。
  rank が 1 つのテストだけなら login node でも動く（`unset I_MPI_PMI_LIBRARY`、`pytest -m "not mpi" tests/test_X.py`）。
- 速さは `sbatch bench/scaling.sbatch`。移流（`nagi_advect`、`nagi_kinetic`）を変えたら前後を比べ、`docs/verification.md` の表を直す。
- Python は `ruff format` と `ruff check` を通す。

## 決まりごと

- **分布は `f(速度, 置き場)`。** 速度が連続し、v1 が最も速く変わる。解かない次元はセル 1 個・幅 1。持つのは物体の外のセルだけで、
  セルの番号からは `dom%slot`、置き場からは `dom%order` で引く。最後の置き場は物体のセルの代わりで、いつも 0。
- **総和は線ごとに順を決めて足す。** thread の数で結果が変わらないことをテストが確かめている。OpenMP の reduction で実数を足さない。
- **rank どうしが境界を共有する面の電荷は `sync_faces` で合わせる。**
- **入力の key を足すときは**、`nagi_config` の `only(...)` の一覧、`docs/input.md`、雛形、テストを一緒に直す。知らない key で止まるのは
  意図した動作である。
- **checkpoint の中身を変えたら版を上げる。** 2 つの置き場に交互に書き、`state.txt` を最後に書くのは、書く途中で止まっても前のものを残すため。
- **制限関数つきの移流（`LIMIT_MP`）は核が 2 つある。** AVX-512 の無い CPU と debug の build では `nagi_advect` の Fortran、ほかは
  `nagi_vector.c` が動く。式を変えるときは両方を変える。`test-advect` が、乱数の 3000 通りで両者を比べる。
- **`nagi_vector.c` の速さは計算ノードで測る。** 命令の並べ方で 1.5 倍変わり、CPU の世代でも違う（Ice Lake で速い並べ方が
  Sapphire Rapids では遅かった）。
- **計算の途中で rank 0 が書く file は `nagi_writer.c` の裏のスレッドに渡す。** 書く順は頼んだ順。checkpoint の `state.txt` を書く前と
  計算の終わりに `finish_writing` で待つ。裏のスレッドから MPI は呼ばない。
- `associate` に文字列の式を書かない（GCC 8 で壊れる）。`findloc` は使わず `first_true` を使う。

## モジュール

`nagi_base`（種別、エラー）→ `nagi_advect`（1 次元の移流。AVX-512 の核は `nagi_vector.c`）→ `nagi_config`（入力）→ `nagi_domain`（分割、物体、壁）→
`nagi_kinetic`（空間・速度の移流、放出、モーメント）、`nagi_multigrid`（電場の前処理）→ `nagi_poisson`（電場）→ `nagi_skin`（曲面の絶縁体の電荷の分け合い）→ `nagi_output`（裏で書くスレッドは `nagi_writer.c`）→ `nagi_simulation`（時間の進行、checkpoint）。
