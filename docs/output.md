# 出力

出力はすべて `output.directory` に入ります。配列は `.npy`、表は CSV、設定と状態は JSON です。

| ファイル | 中身 |
|---|---|
| `status.json` | `running`、`completed`、`stopped`（時間切れ。checkpoint あり）と、進んだ step、時間の内訳 |
| `run.json` | 格子、粒子種、単位、rank と thread の数、rank の境目（`borders`: 方向ごとに、0 から始まるセル番号）、版 |
| `input.toml` | 使った入力の写し |
| `history.csv` | 全体の量（下の表） |
| `surfaces.csv` | 物体と端ごとの、プラズマに接する面の平均の電位と、電荷。導体の電荷は表面の電場から求める。電位・電場を指定した端の電荷は数えず 0 |
| `fluxes.csv` | 物体と端ごと・粒子種ごとの、始めからの吸収数と放出数。`reservoir` の端では、出た数と入った数 |
| `fields/*.npy` | 場とモーメント。`fields/steps.csv` に step と時刻 |
| `phase/*.npy` | `[[output.phase]]` の分布。同じ名前の `.csv` に step と時刻 |
| `distribution/<粒子種>_<step>.npy` | 分布関数の全体 |
| `solid.npy` | 0 がプラズマ、b が b 番目の物体 |
| `checkpoint/a`、`b` | 2 つの置き場に交互に書く。`state.txt` がある方が完成している |

2 次元・1 次元では、数と電荷は解かない方向の単位長さ・単位面積あたりです。

表と、`fields/`、`phase/`、`status.json` は、rank 0 の裏のスレッドが頼んだ順に書きます。共有のファイルシステムが数秒返事をしなくても、
計算は先に進みます。書き終わるのを待つのは、checkpoint を完成させる前と、計算の終わりだけです。書くものが 256 MiB を超えてたまると、減るまで
計算が待ちます。書けなかったときは、file 名と理由を出して止まります。計算ノードが落ちたときは、直前の数行が残らないことがあります。
`distribution/` と `checkpoint/` は node ごとに 1 つの rank が書き、その間はほかの rank も待ちます。

## 表と場の名前

| `history.csv` の列 | 中身 |
|---|---|
| `field_energy`、`kinetic_energy` | 電場と粒子のエネルギー |
| `phi_min`、`phi_max` | 電位の範囲 |
| `poisson_iterations` | 反復の回数（1 次元は 0） |
| `number_<s>`、`p1_<s>`〜`p3_<s>`、`kinetic_<s>` | 粒子数、運動量、運動エネルギー |
| `l2_<s>` | f² の積分。減り方が数値拡散の目安になる |
| `lost_<s>` | 速度の格子の端から失われた数（始めの数 + 入った数 − 出た数 − いまの数） |

| `fields/` の名前 | 中身 |
|---|---|
| `phi`、`rho`、`e1`〜`e3` | 電位、電荷密度、セルの平均の電場（`external.e` は含まない） |
| `n_<s>`、`g1_<s>`〜、`w1_<s>`〜 | 密度、流束 ∫v₁f、∫v₁²f |

## Python で読む

```python
from nagi import Run

r = Run("output")
r.history["time"], r.history["field_energy"]
r.field("phi")[-1]                    # 最後の電位。[時刻, x1, x2, ...]
r.temperature("electron", axis=1)
t, f = r.phase("electron_x1_v1")      # [時刻, x1, v1]
r.surfaces["probe"].potential         # 物体の電位の時間変化
r.distribution("electron")            # [v1, v2, v3, x1, x2, x3]
```

配列はメモリに写さずに読むので、大きい出力や計算中の出力もそのまま開けます。ほかの道具からは `numpy.load(path, mmap_mode="r")` で
読めます。並びは Fortran 順で x1 が先頭、時刻が最後の軸です。

`nagi info DIR` は状態と保存則の要約、`nagi plot DIR` は標準の図を出します。
