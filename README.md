# NAGI

**Noise-free Advection Grid Integrator** — 静電 Vlasov–Poisson 方程式を格子で解く並列シミュレーターです。
粒子を使わないので統計雑音がなく、分布の薄い裾、ゆっくり育つ不安定、弱い電位の構造をそのまま追えます。
名前は凪（なぎ）から取りました。

- **次元:** 空間 1〜3 次元 × 速度 1〜3 次元を 1 つのプログラムで
- **移流:** 保存形の semi-Lagrangian 法（空間 5 次）。単調性と正値性を保ち、時間刻みに CFL の上限が無い
- **磁場:** 一様な静磁場。軸に沿うときは厳密な回転
- **境界:** 周期、プラズマの溜め（Maxwell 分布の流入）、吸収、反射。電位・電場の指定、浮遊する壁
- **物体:** 箱・球・円柱・マスクで置く絶縁体（電荷は落ちた面に残る）、電位を決めた導体、浮遊導体。光の向きと影を考えた電子放出
- **並列:** 空間は MPI、rank の中は OpenMP。checkpoint は別の rank 数でも再開できる
- **周辺:** `.npy` と CSV の出力、Python の読み込みと図、[runops](https://github.com/Nkzono99/runops) の adapter

衝突、電流が作る磁場、二次電子放出は入っていません。

![光の当たる浮遊導体の円柱に左からプラズマが流れる計算。左から電位、電子の密度、イオンの密度。](docs/assets/probe.png)

左からプラズマが流れ、同じ向きの光で電子を放つ導体の円柱（2D2V、雛形 `probe_2d2v` の出力）。長さの単位はデバイ長です。
円柱は電子温度の約 −1.06 倍の電位に落ち着き、下流にイオンの薄い後流ができます。

## インストール

MPI の Fortran コンパイラ（Intel `mpiifx` と GNU Fortran で確認）、C コンパイラ、[fpm](https://fpm.fortran-lang.org/) が要ります。

```bash
scripts/build.sh                                  # build/release/bin/nagi-sim
PREFIX=$HOME/.local scripts/build.sh install      # PREFIX/bin/nagi-sim
pip install .                                     # Python の nagi（読み込み、図、adapter）
```

最適化の設定は、コンパイラと build する機械の CPU に合わせて選びます。AVX-512 のある CPU では、移流を手書きの AVX-512 の核で解き、
無い CPU では Fortran の核で解きます。Intel の ifx があればそれを使います。GNU でも速さの差は 1 割以内です（[比較](docs/verification.md#コンパイラ)）。
コンパイラは `FC` と `CC`、CPU の種類は `ARCH`（Intel では `-x`、GNU では `-march` の値）で変えられます。
計算する機械の CPU が build する機械と違うときは、`ARCH` を計算する機械に合わせてください。

## 使い方

```bash
nagi init landau_1d1v            # 雛形を nagi.toml に書く（ほかに sheath_1d1v、probe_2d2v）
nagi-sim nagi.toml --check       # 入力を確かめ、必要なメモリを見る
nagi-sim nagi.toml               # 計算する
nagi info output                 # 状態と保存則
nagi plot output                 # 図
```

並列では `OMP_NUM_THREADS=8 mpiexec -n 4 nagi-sim nagi.toml` のように起動します。rank どうしが同じコアを共有すると
100 倍以上遅くなるので、コアの割り当てを確かめてください。Intel MPI では `I_MPI_PIN_DOMAIN` に rank あたりの論理 CPU の数を渡します。
ハイパースレッドが 2 本ある機械で 8 コアずつなら `I_MPI_PIN_DOMAIN=16:compact` です（`omp` と書くと 4 コアに 8 thread が載ります）。
1 コアに 2 thread を置く（この例では `OMP_NUM_THREADS=16 OMP_PLACES=threads`）と、Intel Xeon Max 9480 では 1 割速くなりました。
32 コアでは rank あたり 2〜8 コアが無難です。物体のある例題では、8 コアに比べて 16 コアで 2 割、32 コアで 4 割、1 コアで 1 割遅く、
周期の箱ではどの並べ方も 1 割以内の差でした。
途中で止まった計算は `nagi-sim nagi.toml --resume` で続きから進みます。

## 文書

- [入力ファイルの全項目](docs/input.md)
- [出力と Python での読み方](docs/output.md)
- [方程式と解法](docs/numerics.md)
- [検証と速さ](docs/verification.md)

## ライセンス

Apache-2.0
