title: 計算中の表面を受け取る

# 計算中の表面を受け取る

長い計算の途中で帯電の様子を描きたいとき、またはファイルに書かずに別のプログラムで解析したいときに読むページです。
`beach.toml` に `[export]` を書くと、BEACH は batch ごとの表面の状態を、同じ MPI job で動く別のプログラム（受け手）へ
メモリのまま渡します。`output` の設定と計算結果は変わりません。
逆に、別のプログラムが計算した一様な電場と磁場を、計算に入れることもできます（[後の節](#外部電場と外部磁場を計算に入れる)）。

受け渡しは [CoToCoA](https://github.com/Nkzono99/cotocoa) が行います。計算が終わった後の図でよければ、
[後処理チュートリアル](PostprocessTutorial.md)の方が簡単です。

## 1. 準備する

- MPI でビルドした BEACH を使います（[インストール](../start/Installation.md)の camphor 向けビルド、または `make build-mpi`）。
  MPI なしの BEACH は、`[export]` のある入力を実行せずに停止します。検査（`beachx lint`）はできます。
- 受け手を Python で書くなら、CoToCoA の Python package を、BEACH と同じ MPI で、**BEACH が使うものと同じ commit** から入れます。
  `MPICC` には、その MPI の C の wrapper を書きます（Intel MPI では `mpiicc`）。

  ```bash
  MPICC=mpiicc python -m pip install \
    git+https://github.com/Nkzono99/cotocoa.git@0be901d6b282a5de0fdf3cd0b59fb4de983c0700
  ```

  commit を省くと最新の CoToCoA が入り、BEACH と版が合わないと、計算の始めに `different versions of CoToCoA` で停止します。
  受け手を C や Fortran で書くときも、同じ commit を使います。詳しくは
  [CoToCoA のインストール](https://github.com/Nkzono99/cotocoa/blob/main/docs/INSTALL.md)を参照してください。

## 2. 受け手と、送る量を書く

次は [`examples/live_view.toml`](https://github.com/Nkzono99/BEACH/blob/main/examples/live_view.toml) の `[export]` です。

```toml
[export]
timeout_seconds = 600

[export.programs.viewer]
command = "python live_view.py outputs/live_view"

[[export.connections]]
from = "surface"
to = "viewer.surface"
every = 10

[[export.connections]]
from = "potential"
to = "viewer.lowest"
reduce = "min"
```

`[[export.connections]]` 1 つが、1 つの量を受け手の 1 つの入口（port）へ送ります。この例は、10 batch ごとに全要素の表を、
毎 batch 電位の最小値を送ります。全キーは[入力パラメータの `[export]`](../reference/Parameters.md#export)にあります。

## 3. 受け手を書く

[`examples/live_view.py`](https://github.com/Nkzono99/BEACH/blob/main/examples/live_view.py) は、表が届くたびに電荷密度を描き、
最後に電位の最小値の推移を描きます。骨組みは次のとおりです。

```python
import cotocoa

app = cotocoa.App("viewer")          # [export.programs.viewer] と同じ名前


@app.each("surface")                 # to = "viewer.surface"
def draw(frame):
    x, density = frame.column("x"), frame.column("charge_density")
    ...                              # frame.step は batch、frame.time は時刻 [s]


app.run()
```

書き方の詳細は [CoToCoA の `App`](https://github.com/Nkzono99/cotocoa/blob/main/docs/APP.md) を参照してください。

## 4. 実行する

受け手の分だけ MPI rank を増やして起動します。`command` を書いた受け手には job の最後の rank が割り当てられ、
残りが BEACH を計算します。次は BEACH が 2 rank、受け手が 1 rank です。

```bash
beachx lint live_view.toml
mpirun -n 3 beach live_view.toml
```

launcher は、受け手の rank にも BEACH の rank と同じ CPU とメモリを割り当てます。受け手も thread で並列に動くときは、
BEACH を gfortran でビルドして `OMP_PROC_BIND` を設定すると、受け手が 1 コアしか使えないことがあります。

## 結果を確認する

`outputs/live_view` に、BEACH の出力と並んで `surface_00000.png`、`surface_00010.png`、…、`surface_00100.png` と
`lowest_potential.png` ができます。電子ビームの当たる板の中央が負に帯電し、電位の最小値が batch とともに下がります。

`[export]` の誤りは、計算を始める前に、何番目の接続のことかを添えて表示されます。次は量の名前を書き間違えたときの表示です。

```text
[export] connection 1 (chrage -> viewer.total): the simulation has no quantity chrage; it has surface, charge, charge_density, potential
```

計算の途中で BEACH か受け手がエラーで終わると、job 全体が止まります。

## 送れる量

| `from` | 形 | 内容 |
|---|---|---|
| `surface` | 1 要素を 1 行とする表 | 番号、形状、電荷、電荷密度、電位 |
| `charge` | 要素を並べた 1 次元の格子（軸 `element`） | 要素の電荷 [C] |
| `charge_density` | 同上 | 電荷密度 [C/m²]。電荷 ÷ 面積 |
| `potential` | 同上 | 要素重心の電位 [V] |

`surface` の列は次のとおりです。長さは m です。

| 列 | 内容 |
|---|---|
| `id` | 要素番号（1 始まり）。`charges.csv` の `elem_idx` と同じ |
| `mesh_id` | メッシュ番号。`mesh_triangles.csv` の `mesh_id` と同じ |
| `x`、`y`、`z`、`area` | 重心の座標と面積 [m²] |
| `x1`、`y1`、`z1`、…、`x3`、`y3`、`z3` | 3 つの頂点の座標 |
| `charge`、`charge_density`、`potential` | [C]、[C/m²]、[V] |

- **表**は、列と行を選んで送れます。頂点が行に入っているので、選んだ行だけで描けます。

  ```toml
  columns = ["id", "x", "y", "charge"]
  selection = "z > 0.05 and charge < 0"
  ```

- **格子**は、合計や最大値にまとめたり（`reduce`）、条件が成り立つ batch だけ送ったり（`trigger`）できます。
  `selection = { element = [0, 99] }` の番号は 0 始まりで、`id` より 1 小さくなります。

  ```toml
  trigger = "min(potential) < -10"
  ```

`potential` は `potential_history.csv` と同じ計算を、BEACH の全 rank で分担して求めます。送る接続がある batch でだけ計算するので、要素の多いケースでは
`every` を粗くすると計算時間を抑えられます。`columns` で `potential` を外した表では計算しません。

## 送られる時点

- `step` は accepted batch の番号、`time` は模擬した時刻 [s] です。電荷は、その batch を確定した後の値です。
- `step = 0` は、最初の batch の前の状態です。
- `every = 10` は 0、10、20、… を送ります。history（`stride_batches = 10` なら 1、11、21、…）とは番号が違います。
- 再開した run は、checkpoint の次の batch から送ります。checkpoint より後まで進んでいた run を再開すると、
  その間の batch はもう一度送られます。`step = 0` は送られないので、形を最初の 1 回だけ受け取る受け手は、再開した run では
  形を得られません。

## 外部電場と外部磁場を計算に入れる

時間変化する外部電場や、表面の電位を見て決まる電場を、BEACH を書き換えずに Python で試せます。
`[[export.inputs]]` に、値を与えるプログラムと、使う場を書きます。

```toml
[export.programs.model]
command = "python model.py"

[[export.inputs]]
from = "model.wave"
to = "e0"
```

`model.py` は次のとおりです。関数の戻り値 `[x, y, z]` が、その batch の電場になります。

```python
import math

import cotocoa

app = cotocoa.App("model")


@app.provide("wave")                 # from = "model.wave"
def wave(now):
    return [0.0, 0.0, 5.0 * math.sin(2.0e3 * now.time)]


app.run()
```

| `to` | 値 |
|---|---|
| `e0` | 一様な電場 `[x, y, z]` [V/m]。`fields.external` の電場に足す |
| `b0` | 一様な磁場 `[x, y, z]` [T]。`fields.external.magnetic_t` に足す |

- step n の値は batch n の計算に使い、**1 batch の間は一定**です。粒子は 1 batch の中で、吸収されるか箱を出るまで追跡されるので、
  粒子が箱を横切る時間より速い変化は表せません。
- `now.step` は batch の番号、`now.time` は n × `run.batch.duration_s`、つまりその batch を終える時刻 [s] です。
  batch の時間幅を書かない run では `now.time` は `None` になります。
  `run.batch.adaptive.max_nonzero_mode_potential_step_v` で batch の幅が半分になった run では、`now.time` は設定の幅で求めた目安です。
- 足した電場は、粒子の加速、導体の電荷、要素の電位に、`fields.external.electric_v_m` と同じように効きます。
  浮遊導体の電荷は batch の終わりに電場に合わせるので、電場が変わった batch の粒子は、前の batch の電場に合わせた導体の電荷を受けます。
- adaptive batch と浮遊導体を使う run で電場を大きく変えると、batch の幅を縮めても電位の変化が上限に収まらず、計算が停止することが
  あります。
- 外部シースと `e0` を一緒に使うと、上端で粒子を反射する障壁の判定に、原点を 0 V とした `e0` の電位も入ります。
- `b0` は、外部シース（`sheath.closure`）とは一緒に使えません。磁場の無いシースを解くモデルだからで、計算の前に停止します。
- `b0` を変えても、粒子の注入の速度分布は変わりません。プラズマの流れに伴う電場 $-\mathbf{v}\times\mathbf{B}$ が要るときは、
  `e0` として与えてください。

表面を見て決めるモデルでは、`[[export.connections]]` で送った量を使います。次は、電位の最小値に比例する電場を掛ける例です。

```toml
[[export.connections]]
from = "potential"
to = "model.lowest"
reduce = "min"

[[export.inputs]]
from = "model.control"
to = "e0"
```

```python
@app.register
class Control:
    def __init__(self):
        self.lowest = 0.0

    @app.on("lowest")
    def see(self, frame):
        self.lowest = frame.array[0]

    @app.provide("control")
    def field(self, now):
        return [0.0, 0.0, 0.5 * self.lowest]
```

batch n の値を決めるとき、モデルには batch n − 1 までの状態がすべて届いています（`ahead` を書くと、その分だけ前まで）。
`delivery = "latest"` の接続だけは例外です。

BEACH は batch ごとにモデルの答えを待ちます。`every = 10` は値を 10 batch ごとに変え、`ahead = 5` は 5 batch 先の値を先に尋ねます。
時刻だけで決まるモデルなら、batch の幅が変わらない限り、`ahead` を増やしても結果は丸めの範囲でしか変わりません。
`now.time` の最後の桁が変わることがあるので、再開した計算をビット単位でそろえたいときは、時刻を `now.step` から求めてください。計算が終わる前には、
最後の batch より先の値も尋ねます。

使った値の履歴は BEACH の出力に残りません。`summary.txt` の `field_reconstruction_e0_V_m` は、最後の batch の電場です。
`charge_history.csv` から途中の電位や電場を求め直す後処理（電位の動画など）も、この電場を使うので、途中の値は合いません。
途中の電位には `potential_history.csv` を使い、電場の履歴が要るときはモデルで保存してください。

再開した run ではモデルも初めから起動し、最初の値を尋ねられるときには、まだ何も届いていません。前の状態で決まるモデルは、
その状態を保存して読み直します。

## 計算が待つとき

受け手の処理が遅いと、既定では BEACH が待ちます。待たせずに、間に合わない batch を飛ばすには、接続に
`delivery = "latest"` を書きます。
受け手が止まったときに job を終わらせるには `timeout_seconds` を設定します。受け手も、前に受け取ってからこの時間が過ぎると
job を止めます。次のような間隔より長くしてください。

- 計算を始めてから最初に送るまで。`cached_kneq0` の operator cache を作る run では、その時間も入ります
- `every` で空く間隔と、`trigger` の条件が成り立たない間
- 最後に送ってから計算が終わるまで（`stop` を書いたとき）

受け渡しにかかった時間は、`BEACH_PROFILE=1` の `performance_profile.csv` の `data_export` 行で確認できます。
電位を送る batch では、次の batch の場の更新を先に済ませる時間も、`[[export.inputs]]` ではモデルの答えを待つ時間も含みます。計算の後で受け手の終了を待つ時間は含みません。

## 次に読むページ

- [入力パラメータの `[export]`](../reference/Parameters.md#export)
- [実行・再開する](Execution.md)
- [CoToCoA: 計算中のデータを取り出す](https://github.com/Nkzono99/cotocoa/blob/main/docs/EXPORT.md)
- [CoToCoA: 受け手の値を計算に入れる](https://github.com/Nkzono99/cotocoa/blob/main/docs/INPUTS.md)
