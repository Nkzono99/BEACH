title: 外部シースとの接続（固定入射モデル）

# 外部シースとの接続（固定入射モデル）

周期表面のセルの上端面（z-high 面）を、遠方の電子分布と密度を固定した外部シースへ接続したいときに読むページです。
[Zhao 定常シース](ZhaoStationaryClosure.md)は上流電子の密度を未知数として解きますが、固定入射モデル
（`sheath.closure="fixed_reservoir"`）は設定した電子の分布をそのまま遠方に置き、有限の箱または準中性の外側領域で
外部シースを閉じます。上流の電子分布を観測値などで決めたい場合に使います。

根から上端面の条件（粒子種ごとの電流、壁電位 $\phi_0$、法線電場、流入分布、流出障壁）を作り、外部根を観測流出で
更新する流れは Zhao モデルと共通です。このページは固定入射モデルで違う点だけを説明します。

同じ `sheath.closure="fixed_reservoir"` で、sheath-model の横流れモデル（`sheath.fixed_reservoir.closure` が
`crossflow` か `crossflow_linear`）も選べます。sheath-model v0.6.0 までの名前は定常接続モデル（閉じ方 `steady`・
`steady_linear`）で、BEACH の設定はこの古い名前を受け付けません。遠方の風の入力は固定入射モデルと同じで、外部シースを
有限箱や電子の置き換えで閉じる代わりに、表面から準中性域の端までの内層を解き、端に入る電子を外側の風へつなぎます。
固定入射モデルと違う点は[横流れモデル](#横流れモデル)にまとめます。

日没と日の出を含む場合は `diurnal`、太陽風が表面から遠ざかる条件だけを扱う場合は
`rarefaction` を使えます。どちらも光電子なしの計算ができます。

## 何を解くか

遠方（電位 0 V）の電子を、設定の電子種の密度 $n_e$・温度 $T_e$・内向き drift の Maxwell 分布 1 成分で固定します。
希薄波を使わない場合、イオンは Zhao モデルと同じ上流から連続する超音速の流体（圧力係数 1）です。外部シースは上端面を放出面とみなし、
上端面を上向きに横切る電子を放出電子として、上端面での正味電流が 0 になる上端面の電位 $\phi_0$ を解きます。
放出電子は、初期根では表面から解いた解で上端面を横切る電子（[初期根](#初期根)）、更新後は上端面で観測した
流出スペクトルです。横流れの Type B では、試行する電位障壁に応じて法線エネルギーの区間を分け、
障壁を越えて戻らない電子の数流束を求めます。接合の更新に使うのは上端面から準中性の端までの解です。
遠方までの高度分布は更新ごとに計算しません。

外部シースの閉じ方は `sheath.fixed_reservoir.closure` で選びます。

| 閉じ方 | 外部シースの形 | 枝 |
|---|---|---|
| `diurnal` | 日照と太陽風の法線速度で `crossflow` と `rarefaction` を選ぶ | `auto` で各モデルの枝を解く。明示指定は `C` のみ |
| `rarefaction` | 希薄波からシース端へ音速で入るイオンと熱電子 | `auto` で単調解 `C` または谷のある `A`。明示指定は `C` のみ |
| `finite_column` | 上端面から高さ `height_m` に 0 V の上端を置く有限箱。上端の電場は自由 | `A`（箱の中に谷）、`B`（単調・壁が正）、`C`（単調・壁が負） |
| `presheath` | 無衝突シースの外に、電子が置き換えられる準中性の外側領域 | `A`（シース内に谷）、`B_out`（外側領域に谷）、`B_nw`（谷なし・壁が正）、`C`（壁が負） |
| `crossflow` | 横流れモデル。内層の端に入る電子を、磁化された準中性の外側を通して未擾乱の風までたどる | `A`（内層に谷）、`B`（壁が最高で端へ単調に下がる）、`C`（壁が最低） |
| `crossflow_linear` | 横流れモデルで、外側の応答を風のまわりで線形化したもの | `A`、`C` |

枝と仮定の詳細は sheath-model の[固定入射モデル](https://github.com/Nkzono99/sheath-model/blob/v0.15.0/docs/model/fixed/index.md)、
[横流れモデル](https://github.com/Nkzono99/sheath-model/blob/v0.15.0/docs/model/steady/index.md)、
[希薄波モデル](https://github.com/Nkzono99/sheath-model/blob/v0.15.0/docs/model/rarefaction/index.md)にあります。
`sheath.fixed_reservoir.branch="auto"` では、`finite_column` は単調解を先に試し、`presheath` は sheath-model の
分岐判定の順に試します。`a`・`b` などを書くとその枝だけを、初期根でも外部根の更新でも解きます。横流れモデルは
放出源ごとに根を 1 つ解き、枝を書いた場合は根がその枝のときだけ受け取ります。

## BEACH での扱い

### 初期根

新規 run の初期根は、表面から解いた外部シースの解を上端面で見た状態から始めます。BEACH は sheath-model の
`initialize_from_wall` で次の順に解きます。

1. 設定の PE の表面放出（半 Maxwell 源）で、表面から零電流解を解く。
2. その解を表面から高さ $H$ の上端面で評価し、上端面を上向きに横切る電子を外部源にする。表面から上端面まで電位が
   単調に下がる場合、外部源は電位降下 $\phi_w-\phi(H)$ を越えた PE（同じ温度の半 Maxwell 分布、束は
   $\exp(-(\phi_w-\phi(H))/T_{pe})$ 倍）です。$\phi_w$ は表面の解の壁電位です。
3. その外部源で上端面の零電流根を解き、$\phi_0$ が $\phi(H)$ と 1 mV 以内で一致することを確かめる。一致しなければ
   実行を止めます（`fixed_reservoir surface-current root solve failed`）。

$H$ は mesh の最上点から z-high 面までの高さです。凹凸のある表面では最上点を表面の基準にします。セルの高さは外部シースの
長さ（PE の Debye 長、設定例で約 1.5 m）よりはるかに小さいので、$\phi(H)$ と $\phi_w$ の差は $E_z H$ 程度です。
[設定](#設定)の完全な例（セルの高さ 1 mm）では約 1.6 mV で、基準の取り方は根にほとんど影響しません。`finite_column` の
`height_m` は上端面から 0 V の上端までの高さのままで、表面からの解は高さ $H$ + `height_m` で解きます。

表面の放出源をそのまま上端面の外部源にすると、上端面を表面とみなした解（上端面の電位が壁電位、反射のしきい値が高い）から
始まります。$H$ が外部シースの長さと同程度のとき、この初期状態のあいだに箱の中に電子が閉じ込められ、零電流の反復が
誤った状態に留まることがあります。表面の解から始めると、$H$ によらず初期状態は表面から解いた解の上端面での状態と一致します。

`branch` を明示した場合は、表面からの解をその枝で解き、上端面の外部源でその枝だけを解き直します。上端面が別の枝を見る
場合（例えば `A` の谷が上端面より下にあり、上端面からは `C` に見える場合）は、根が得られず実行を止めます。

### 電子をそのまま入れる

Zhao モデルと違い、外部根は電子の密度を調整しません。上端面からの電子流入は設定の $n_e$ のまま、外部シースの
経路の最低電位（`A` と `B_out` の谷、それ以外は 0 V）に届く分だけを入れます。この流入束は外部根の電子流入束
（sheath-model の `plane_electron_inward_flux_m2_s`）と一致し、電子の吸収目標の倍率は統計誤差の範囲で 1 になります。
`presheath` は遠方の準中性を前提にするので、電子とイオンの数密度を等しくします（違えば設定エラー）。
`finite_column` の上端は非中性でもかまいません。

### 外向き電子の 3 区分

上端面を外向きに横切った電子（PE、SEE、セル内で反射した上流電子）は、横切った点の電位 $\phi_c$ と法線運動エネルギー
$K$ [eV] で 3 つに分けます。

| 法線エネルギー | 外部シースでの行き先 | BEACH の扱い |
|---|---|---|
| $K \le \phi_c - \phi_{refl}$ | 無衝突シースの中で折り返す | 同じ $K$ で上端面へ戻す（反射） |
| $\phi_c - \phi_{refl} < K < \phi_c - \min(\phi_c, \phi_{path})$ | 外側領域で折り返し、遠方の分布で置き換えられる | セルから除き、置き換えた電子を別に入れる |
| $K \ge \phi_c - \min(\phi_c, \phi_{path})$ | 遠方へ脱出する | セルから除く |

$\phi_{path}$ は経路の最低電位、$\phi_{refl}$ はそのまま戻る電子の最も低い折り返し電位です。置き換えが起きるのは
`B_out` と `B_nw` だけで（$\phi_{refl}$ は準中性接合点の帯の電位）、他の枝では $\phi_{refl}=\phi_{path}$ となり、
除く電子はすべて脱出です。

置き換えた電子は、外部根が返す遠方エネルギー $E$ の bin 表（bin ごとの数流束）に従って、上流電子の粒子種として
上端面から入れます。bin を数流束の割合で選び、bin の中では $E$ を一様に選び、上端面での法線運動エネルギーを
$E+\phi_f$（$\phi_f$ はバッチ開始時の上端面の平均電位）とします。接線速度は電子種の温度と drift の Maxwell 分布です。
1 バッチの粒子数は数流束 × 面積 × バッチ幅 / 重みで、端数はバッチ番号から決まる乱数で切り上げるか切り捨てます
（全 rank で同じ数になり、checkpoint に残差を持ちません）。

### 電流の目標

| 経路 | 目標 |
|---|---|
| 電子の吸収 | $-e(\Gamma_{e,in}+\Gamma_{repl})$。$\Gamma_{repl}$ は置き換えて戻す電子の数流束 |
| イオンの吸収 | $e\Gamma_i$ |
| 光電子の脱出 | $e\Gamma_{removed}$。$\Gamma_{removed}$ は外部源のうち反射で戻らない分（脱出と置き換え） |
| 光電子の帰還 | $e\Gamma_{removed}$ − PE の放出 |

零電流根では $\Gamma_{e,in}+\Gamma_{repl}-\Gamma_i-\Gamma_{removed}=0$ なので、表面の電流は Zhao モデルと同じく毎バッチ閉じます。
SEE と反射電子の配分は Zhao モデルと同じです（[外部根を更新する](ZhaoStationaryClosure.md#外部根を更新する)）。
「脱出」の目標と receipt には置き換えられる外向き電子も入ります。

### 外部根の更新と再開

外部根の更新（`sheath.coupling.outflow_refresh_batches`）は Zhao モデルと同じ窓の集計と放出源を使い、sheath-model の
`fixed_reservoir_matching_iteration` で解き直します。現在の枝を先に試し、`B_out` は前回の谷から続けます。
根が見つからなければ警告して直前の根を保ちます。`[particles.sun]` の日周では、遠方の電子の法線 drift とイオンの入口速度が
太陽とともに変わるので、更新のたびにその時点の値で根を初めから解き直します（現在の枝を先に試し、`B_out` も前回の谷から
続けません）。

再開では、`summary.txt` に保存した放出源（スペクトル）と枝（`matching_plane_branch`）から根を作り直します。
`A` と `B_out` はどちらも谷を持ち、壁電位の符号だけでは区別できないため、枝を保存します。保存した枝を先に試し、
`branch="auto"` なら残りの枝も試します。外部根を一度も更新していない checkpoint（スペクトルが全て 0）からは、
新規 run と同じ[初期根](#初期根)を解き直します。

### 横流れモデル

`crossflow` と `crossflow_linear` は、[初期根](#初期根)、[電流の目標](#電流の目標)、[外部根の更新と再開](#外部根の更新と再開)の
手順を固定入射モデルと共有します。違うのは次の点です。

| 項目 | 横流れモデルでの扱い |
|---|---|
| 遠方の風 | 電子とイオンの数密度と、z-high へ向かう法線 drift がそれぞれ等しい（中性で電流を運ばない）。sheath-model と同じ相対 $10^{-12}$ で確かめ、違えば設定エラー。イオンは密度と流束が一定の流体で、吸収目標は $e n u$ |
| 入ってくる電子 | 外部根が返す端の分布の表（遠方の風を 0 V とする全エネルギー $E$ の bin ごとの数流束）から入れる。電子種の Maxwell 分布からは入れない。上端面に届くのは $E \ge -\min(\phi_f, \phi_{path})$ の分で、0 V では切らない |
| 経路の最低電位 $\phi_{path}$ | 上端面と内層の端の間の最低電位。`A` は谷、`B` は端、`C` は上端面。`B` では 0 V より高い |
| 外向き電子 | 置き換えがなく、$K < \phi_c - \min(\phi_c, \phi_{path})$ は反射、それ以上は脱出の 2 区分。電流の目標は $\Gamma_{repl}=0$ の式 |
| 高さと幾何 | 上端面の条件は内層だけで決まり、`height_m` も天体の大きさも入力に取らない |

端の分布の表からの注入は、[置き換えた電子](#外向き電子の-3-区分)と同じ手順です。届く範囲の bin を数流束の割合で選び、
境界をまたぐ bin は $E$ について一様として按分し、上端面での法線運動エネルギーを $E+\phi_f$ とします。1 バッチの粒子数は
届く範囲の数流束 × 面積 × バッチ幅 / 重みで、上端面の平均電位が $\phi_0$ のとき外部根の電子流入束
（`plane_electron_inward_flux_m2_s`）に一致します。

`[particles.sun]` の日周では、`wind_species` に電子とイオンの両方を書きます。片方だけを動かすと法線 drift がずれて
電流を運ぶ風になるので、設定エラーにします。

根が解けない入力があります。`crossflow` の `B`（風が冷たいときの形）には冷たい側に下限があり、太陽風 20 cm⁻³・400 km/s、
PE 2.2 eV・36 µA/m² の例では、風の電子温度 3 eV は `B` で解け、2 eV は解けません。`crossflow_linear` には `B` がなく、
同じ例の 3 eV は解けません。初期根が解けなければ実行を止め（`fixed_reservoir surface-current root solve failed`）、
更新で解けなければ警告して直前の根を保ちます。

### 日没と日の出

[設定例](../../examples/fixed_reservoir_diurnal.toml) は太陽の一周を 12 batch に縮めて切り替えを確かめます。
`diurnal` は光電子源が有効で、内向きの法線風速が音速 $c_s=\sqrt{k_B(T_e+T_i)/m_i}$ 以上のときに横流れを選びます。
それ以外は希薄波を使います。ここで温度は K です。太陽が地平線以下では光電子を放出しません。
二つの解の電位は切り替え時に跳ぶことがあります。

希薄波では、上端面での流入束を外部解から受け取ります。初期の半 Maxwell 放出と観測した流出スペクトルのどちらでも、単調解が得られないとき
`auto` は上端面の外に電位の谷を持つ空間電荷制限解（`A`）も試します。谷で反射する流出電子は面に戻ります。
太陽風電子は谷を越えた熱流束から標本を取り、谷から上端面までの電位上昇分を法線エネルギーに加えます。
イオンの法線速度は音速の入口から上端面までの電位差で決めます。接線方向の風は保ちます。
`target_macro_particles_per_batch` が正の種は重みを変えて流入束を合わせます。`-1` は先頭の種の重みを共有します。
表面から求めた電位を上端面で再現する計算が数値的に失敗した場合、警告を出して許容差を 0.01 V に広げて一度だけ再試行します。

太陽を動かすときは、粒子を作る前にその batch の太陽で外部根を求めます。前の観測窓で上端面を抜けた電子のうち、
光電子の成分だけを日射量に比例させます。横流れの根は直前の batch の根から探し、届かなければ初めから探します。
`outflow_refresh_batches` ごとの更新では、いつも初めから探します。日の出・日没・モデル変更で観測窓を区切り、表面放出から解き直します。
前の流出分布で根が得られないときも、警告を出して今の表面放出を使います。
再開時は経過時間と表面電荷を引き継ぎます。保存した流出分布は成分を区別できないため、
移動する `diurnal`・`rarefaction` の外部根は表面放出から作り直します。連続計算と一致する保証はありません。

### 計算時間

1 回の零電流根の計算時間は閉じ方と枝で大きく違います。release ビルド・1 コア・sheath-model の既定の数値設定で、
設定例と同じ太陽風（8.7 cm⁻³、$T_e$ = 12 eV、PE 2.2 eV）では次のとおりでした。

| 閉じ方・枝 | 1 回の根 | 初期根 |
|---|---:|---:|
| `finite_column` の `B` / `A` | 0.01 s / 0.6 s | 0.01 s / 1.1 s |
| `presheath` の `A` | 約 1.5 s | 約 2 s |
| `presheath` の `B_nw` | 約 20 s（観測スペクトルでの更新は 1 回約 13 s） | 約 27 s |
| `crossflow`・`crossflow_linear` の `A` | 0.2〜4 s | 0.3〜4 s |

横流れモデルの値は、太陽風 5〜20 cm⁻³・10〜12 eV、太陽高度 5°〜90° の範囲を測ったものです。
`presheath` の `B_nw` の値は sheath-model v0.3.5 で測ったもので、ほかは v0.6.0 の値です。

初期根は表面からの解と上端面の根の 2 回を解きます（`branch` を明示すると上端面の根をもう 1 回）。新規の run は開始時に
初期根を 1 回、更新のたびに 1 回以上（枝が変わればその分）解きます。外部根を更新した後の checkpoint からの再開では、
summary 用の初期根と、保存した放出源からの根を解きます。
`presheath` では `outflow_refresh_batches` を、根の計算時間がバッチの時間に比べて小さくなるように選びます。

太陽を動かす `diurnal` では、外部根をバッチごとに解きます。昼側は直前のバッチの根から探すので、上の表より短く、
4 rank × 8 スレッドで 1 バッチ約 10 ms でした。夜側の希薄波の根は 1 回 3〜6 ms です。

## 設定

```toml
[sheath]
closure = "fixed_reservoir"

[sheath.fixed_reservoir]
closure = "finite_column"
height_m = 50.0
branch = "auto"

[sheath.species]
electron = "solar_wind_electron"
ion = "solar_wind_ion"
photoelectron = "photoelectron"

[sheath.photoelectrons]
solar_elevation_deg = 60.0
ref_density_m3 = 6.4e7

[sheath.coupling]
outflow_refresh_batches = 2
```

横流れモデルでは `[sheath.fixed_reservoir]` を次のように書き、`height_m` は書きません。電子種とイオン種の
数密度（`number_density_cm3` または `number_density_m3`）と `drift_velocity_m_s` を同じ値にします。

```toml
[sheath.fixed_reservoir]
closure = "crossflow"
branch = "auto"
```

- 粒子種の役割、流入と開放境界、周期セルと場の条件は Zhao モデルと同じです（[入力パラメータ](../reference/Parameters.md#sheath)）。
- `diurnal`・`rarefaction` 以外は PE が必須です。これら以外では、`source_scale=0.0` は設定エラーになります。
- `[sheath.zhao]` は書きません。イオンの圧力係数は 1（等温）です。
- 電子の drift はそのまま遠方の分布に入ります。Zhao モデルのような上流の帯の制約（`upstream_field_floor_v_m`）はありません。

完全な例は [`examples/fixed_reservoir_finite_column.toml`](../../examples/fixed_reservoir_finite_column.toml)、
[`examples/fixed_reservoir_presheath.toml`](../../examples/fixed_reservoir_presheath.toml)、
[`examples/fixed_reservoir_crossflow.toml`](../../examples/fixed_reservoir_crossflow.toml) です。

## 確認する出力

| 出力 | 見るもの |
|---|---|
| `summary.txt` | `surface_current_model_fixed_reservoir_closure`、`surface_current_model_fixed_reservoir_branch`、`surface_current_model_replaced_return_flux_m2_s`（初期根）。横流れモデルでは `surface_current_model_kinetic_contract` が `crossflow_edge_table_v1`、`surface_current_model_phi_m_V` が経路の最低電位。外部根の更新では `matching_plane_branch` と `matching_plane_*`（初期根の `matching_plane_photoelectron_outward_flux_m2_s` は表面の解から作った上端面の外部源の束） |
| 標準出力 | 更新ごとの `fixed_reservoir outflow refresh:` 行（枝、$\phi_0$、置き換えて戻す電子の数流束） |
| `fixed_current_history.csv` | 電子・イオン・PE の倍率が 1 の近く |
| `matching_plane_history.csv` | `photoelectron_barrier_potential_V` は外向き電子を反射させる電位（`B_out`・`B_nw` では帯）、`electron_access_potential_V` は流入の経路の最低電位 |

出力の列と receipt の定義は[出力形式](../reference/OutputReference.md#zhao_stationary)にあります。

## 適用範囲

- 外部シースの仮定（平面、無衝突、非磁化、定常、セルは厚さ 0 の壁）と、box 外の過渡を解かない点は
  [Zhao モデルの適用範囲](ZhaoStationaryClosure.md#適用範囲)と同じです。
- 遠方の電子は Maxwell 分布 1 成分です。κ 分布や複数成分は BEACH の設定から指定できません。
- 置き換えて戻す電子の bin 内の分布は一様とし、上端面の位置による電位の違いは面平均電位で代表させます。
- `presheath` の外側領域の長さ（電子置換長）はセルより十分長いと仮定し、外側領域での粒子の時間・横移動は扱いません。
- 横流れモデルは、外側の電子が磁化され、磁場が表面の法線に平行であることを仮定します。セルの中は法線方向の運動だけが
  外部解と対応するので、BEACH では他の外部シースと同じく `fields.external.magnetic_t` を 0 にします。風が中性で電流を
  運ばないこと、イオンが高マッハ数であること、`crossflow_linear` では端の電位が風の電子温度に比べて小さいことが前提です
  （sheath-model の[適用範囲](https://nkzono99.github.io/sheath-model/model/steady/#steady-limits)）。
- 横流れモデルの上端面は内層の中（表面と準中性域の端の間）に置きます。[初期根](#初期根)は表面から解いた内層を高さ $H$ で
  評価するので、$H$ が内層の計算範囲を超える設定では初期根が得られず、実行を止めます。
- 横流れモデルの根に残る正味電流は、太陽風 5 cm⁻³・10 eV・400 km/s、太陽高度 5°〜90° の例で、PE の放出電流の
  $1.5\times10^{-9}$ 以下でした。BEACH は正味電流が最大の経路の $1.5\times10^{-8}$ を超える根を受け取らず、初期根では
  実行を止め、更新では警告して直前の根を保ちます。
- 上端面が外部の谷のすぐ上（電子過剰の層）にあると、`presheath` の面での零電流解が求まらないことがあります
  （sheath-model の既知の制限）。更新の失敗時は前の外部根を保ちます。セルが光電子シースに比べて十分薄い通常の
  設定では、上端面は谷から離れており、この状況になりません。
