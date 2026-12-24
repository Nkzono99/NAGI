# 入力ファイル

`nagi-sim INPUT.toml` が読む TOML の全項目です。知らない section や key があると、名前を示して止まります。
雛形は `nagi init landau_1d1v`、`sheath_1d1v`、`probe_2d2v` で書き出せます。

計算を始めずに入力を確かめ、必要なメモリと 1 step で進むセル数を見るには `nagi-sim INPUT.toml --check` を使います。

## 単位

| `run.units` | 長さ・時間・速度 | 温度 | 密度 | 電位・磁場 |
|---|---|---|---|---|
| `"normalized"`（既定） | e = mₑ = ε₀ = 1。密度 1、温度 1 の電子を基準に取ると、デバイ長、1/ω_pe、電子の熱速度 √(T/m) | 同じ単位のエネルギー | 無次元 | 無次元 |
| `"SI"` | m、s、m/s | eV | m⁻³ | V、T |

どちらでも、電荷は素電荷の倍数、質量は電子質量の倍数で書きます。

## `[run]`

| key | 型 | 既定 | 意味 |
|---|---|---|---|
| `dt` | 数 | 必須 | 時間刻み |
| `steps` / `end_time` | 整数 / 数 | どちらか 1 つ | 終わりの step または時刻。継続でも最初からの通算 |
| `title` | 文字列 | `""` | 題 |
| `units` | 文字列 | `"normalized"` | 上の表 |
| `limiter` | 文字列 | `"mp"` | `"mp"`: 単調性と正値性を保つ。`"positive"`: 正値性だけ。`"none"`: 制限なし（線形） |
| `walltime` | 数 | 0（なし） | この秒数を過ぎたら、次の step の終わりに checkpoint を書いて止まる（状態は `stopped`） |
| `resume_from` | 文字列 | なし | 別の run の出力 directory。その最新の checkpoint から始め、表は新しく作る |

## `[grid]`

| key | 型 | 既定 | 意味 |
|---|---|---|---|
| `cells` | 整数 1〜3 個 | 必須 | 空間のセル数。個数が空間の次元になる。各方向 6 以上 |
| `lower`、`upper` | 数（同じ個数） | 必須 | 領域の端 |
| `ranks` | 整数（同じ個数） | 自動 | 各方向の MPI の分割数。積が rank 数と同じでなければ止まる |
| `balance` | 真偽 | `true` | 物体の外のセルの数がそろうように rank の境目をずらす。`false` ならセル数で等分する（[詳細](numerics.md#並列化)） |

## `[boundary]`

方向ごとに `x1 = "periodic"` と書くか、両端を `x1_lower`、`x1_upper` の表で書きます。

```toml
x1_lower = { particles = "absorb", field = "floating" }
x1_upper = { particles = "reservoir", field = "potential", value = 0 }
```

| `particles` | 粒子 |
|---|---|
| `"reservoir"` | 外から、その粒子種の Maxwell 分布が入る。内からは出ていく |
| `"absorb"` | 入ってこない。放出（`[[emission]]`）は付けられる |
| `"reflect"` | 鏡面反射。その方向の速度の範囲は 0 について対称にする |

| `field` | 電場 |
|---|---|
| `"potential"` | 電位 `value`（既定 0） |
| `"field"` | 電場の軸の正の向きの成分 `value`（既定 0） |
| `"floating"` | 集めた電荷がその場に残る絶縁性の壁。壁の外の電場は 0。`particles = "absorb"` が要る |

どこにも電位の指定が無いとき（すべて周期など）は、全体の平均の電荷を一様な背景で打ち消し、電位の平均を 0 にします。

## `[[species]]`

| key | 型 | 既定 | 意味 |
|---|---|---|---|
| `name` | 文字列 | 必須 | 英数字、`_`、`-` |
| `charge`、`mass` | 数 | 必須 | 素電荷、電子質量の倍数 |
| `cells`、`lower`、`upper` | 1〜3 個 | 必須 | 速度の格子。個数が速度の次元で、空間の次元以上。全粒子種で同じ個数 |
| `empty` | 真偽 | `false` | 始めは空にする（放出で入る粒子種） |

`[[species.maxwellian]]` を並べると和になります。初期状態と `reservoir` の両方に使います。

| key | 意味 |
|---|---|
| `density` | 密度 |
| `temperature` | 温度。1 つ、または方向ごと |
| `drift` | 平均速度（既定 0） |

`[[species.perturbation]]` は初期の密度に 1 + `amplitude` cos(2π Σ `mode`ᵢ xᵢ/Lᵢ + `phase`) を掛けます。

速度の範囲は、加速された後の分布も入る広さにします。端から出た粒子は失われ、その数が `history.csv` の `lost_*` に出ます。

## `[external]`、`[background]`

| key | 意味 |
|---|---|
| `external.e` | 一様な電場（3 成分）。自分で作る電場に足す |
| `external.b` | 一様な静磁場（3 成分）。速度 2 次元では x3 方向だけ、3 次元では任意の向き |
| `background.charge_density` | 動かない一様な電荷密度（素電荷 × 数密度）。物体の中には置かない |

## `[[body]]`

格子のセルを単位にした物体です。表面はセルの境界になり、斜めの面は階段になります。後に書いた物体が前のものを上書きします。

| key | 意味 |
|---|---|
| `name` | 名前。出力と `[[emission]]` で使う |
| `shape` | `"box"`（`lower`、`upper`。省くと端まで）、`"sphere"`（`center`、`radius`。2 次元では円）、`"cylinder"`（`axis`、`center`、`radius` と、範囲を切る `lower`、`upper`）、`"mask"`（`file`） |
| `material` | `"insulator"`: 電荷が落ちた面に残る。`"conductor"`: 等電位 |
| `permittivity` | 絶縁体の比誘電率（既定 1） |
| `potential` | 導体の電位。省くと浮遊し、集めた電荷から電位が決まる |

`mask` の `file` は格子と同じ形の `.npy`（uint8、int8、bool）で、0 でないセルが物体になります。

浮遊導体を置くときは、端か別の導体のどこかに電位の指定が要ります。

## `[[emission]]`

| key | 意味 |
|---|---|
| `surface` | 物体の名前、または `particles = "absorb"` の端（`"x1_lower"` など） |
| `species` | 放出される粒子種 |
| `flux` | 面積・時間あたりの数 |
| `temperature` | 半 Maxwell 分布 exp(−mv²/2T) の温度 |
| `direction` | 光の進む向き（3 成分）。書くと、放出が面への入射角の余弦に比例し、物体の影では 0 になる。書かなければ全面から一様に出る。球と円柱の曲面では、階段の面ではなく滑らかな面の法線と面積を使う |

## `[poisson]`

| key | 既定 | 意味 |
|---|---|---|
| `tolerance` | 1e-8 | 2・3 次元の反復解法の相対残差。1 次元は直接解くので使わない |
| `max_iterations` | 5000 | これを超えると止まる |

## `[output]`

間隔はすべて step 数で、0 は出さないことを表します。最後の step は必ず出します。

| key | 既定 | 意味 |
|---|---|---|
| `directory` | `"output"` | 出力先。相対 path は入力ファイルから見る |
| `history_every` | 1 | 全体の量と、面ごとの電位・電荷・粒子数 |
| `fields_every` | 0 | 電位、電場、各粒子種のモーメント |
| `distribution_every` | 0 | 分布関数の全体（単精度） |
| `checkpoint_every` | 0 | 再開用の全状態 |

`[[output.phase]]` は、残す軸だけの分布を出します。残さない速度は積分し、残さない空間は平均します。

| key | 意味 |
|---|---|
| `species`、`every` | 粒子種と間隔 |
| `axes` | `["x1", "v1"]` のように、残す軸 |
| `name` | ファイル名（既定は `electron_x1_v1` の形） |

出力がある step では、空間の移流を半 step ずつに分け、場をもう 1 回解きます。長い計算では `history_every` を 5〜10 にすると、その分だけ速くなります。
