# 変更履歴

このファイルは、利用者から見える変更を版ごとにまとめる。設計の経緯と理由は
[`docs/design/api-redesign.md`](docs/design/api-redesign.md) にある。

## 0.6.0(2026-11-29)

モデルが完了できないステップを例外で知らせる `StepFailure` と、損傷の連成の共有部分(損傷則 `CriticalDamage`・
`LemaitreDamage`、有効応力 `EffectiveStress`)を足した。損傷モデルの損傷は、限界損傷 `D_c` で止まる。
Yoshida-Uemori の停留の判定と、UMAT の `Δλ < 0` の扱いを直した。組み込みの 27 モデルの、目安の値での ±1 % の
繰返しの応力は、損傷モデルと `YUKinematicPS` を除く 17 モデルが 0.5.0 とビット単位で同じで、損傷の 9 モデルは
丸め誤差の範囲(4.8e-16 以下)、`YUKinematicPS` は 2.2e-10 の差である(最大値に対する比)。Yoshida-Uemori は、`β` が停留曲面をまたぐステップを
含む履歴と、増分の細かい履歴で結果が変わる(「修正」の表)。

**移行**

| 対象 | 0.5.0 | 0.6.0 |
|---|---|---|
| `YUKinematic` の μ の反復の非収束を `ValueError` で受けていたコード | `except ValueError` | `except StepFailure`(または `RuntimeError`)。`raise_on_nonconverged=False` の integrator では、例外にならず `converged=False` になる |
| 損傷モデル(`J2IsotropicDamage*`、`J2IsotropicDamageCrackClosure*`、`J2IsotropicDamageUnilateral*`)の構築 | `S`、`s`、`p_D` | 限界損傷 `D_c` を足す(`p_D` の次。`param_names` の並びは `…, S, s, p_D, D_c[, h]`)。これまでの結果を保つには、`D` が届かない値(`D_c=0.99` など)を渡す |
| `J2IsotropicDamage*`、`J2IsotropicDamageCrackClosure*` の `effective_stress` | `model.effective_stress(state)` | `model.effective_stress(state["stress"], state["D"])`(`EffectiveStress` のメソッド。応力と損傷を配列で受け取る) |
| `YUKinematic*` の結果 | 停留の判定が増分の大きさに依る | `β` が停留曲面をまたぐステップを含む履歴で変わる(標準の多軸の履歴で、応力が 3D で 1.8e-7、平面応力で 5.8e-4)。増分を細かくしても、限界曲面の半径 `R` の進みが遅くならない |
| Yoshida-Uemori の UMAT(`yu_kinematic_3d`、`yu_kinematic_ps`)が `Δλ < 0` の根に収束する増分 | 収束を報告し、`STRESS` と `STATEV` を更新する | 非収束を返す(`PNEWDT` を下げ、`STRESS` と `STATEV` を変えない) |
| 雛形(`examples/model_family/`)が依存する returnmap | `v0.5.0` | `v0.6.0` |

**追加**

- **モデルが、完了できないステップを例外で知らせる(`returnmap.core.StepFailure`)。** フックが答えを持たない点
  (フック自身の内側の反復の非収束、式の定義域の外)に達したとき、`StepFailure` を送出する。integrator は、
  そのステップを非収束として扱う: 既定では例外をそのまま送出し(`RuntimeError` の派生クラスなので、
  `SubSteppingIntegrator`、`fit_params`、`compare_models`、`check_range` は、これまでの非収束と同じに受ける)、
  `raise_on_nonconverged=False` では `converged=False` の結果を返す(`run_simulation` は、途中までの履歴と
  `failed_step` を返す)。自動微分の解法は、
  反復値を拒まれた試行を失敗した試行として扱い、解き直す(`nr_restart`)。送出できるのは、`Increment` を
  受け取るフックの中である。「モデルのフック」の 10 節、「非収束の扱い」の 1 節、設計メモ 4.29。

- **損傷則を、ファミリの外のクラスにした(`returnmap.models.LemaitreDamage`)。** Lemaitre の発展則、しきい値 `p_D`、
  限界損傷 `D_c` と、4 つのパラメータ(`S`、`s`、`p_D`、`D_c`)の宣言を持つ mix-in である。塑性の式に依らない
  部分で、損傷を連成させるモデルが継承し、エネルギー解放率 `Y` と相当塑性ひずみ `p` を `damage_update` に渡す。
  組み込みの 3 つの損傷モデルは、これを継承する(これまでは、同じ式を 2 か所に持っていた)。別の塑性の
  モデルに損傷を連成させても、パラメータの名前・意味・範囲と、限界損傷の扱いが同じになる。「組み込みモデルと
  次元選択」の 1 節、設計メモ 4.30。

- **損傷則の基底(`returnmap.models.CriticalDamage`)。** 限界損傷 `D_c` の宣言と、打ち切り
  `hold(D_n, dD) = min(D_n + dD, D_c)` を持つ。`LemaitreDamage` はその派生で、`damage_update` は、打ち切る
  前の増分 `damage_increment(Y, p_new, p_n)` を `hold` に渡したものである。Lemaitre ではない損傷則も、
  `CriticalDamage` の派生として書けば、`D_c` の名前・意味・範囲と打ち切りが同じになる。設計メモ 4.31。

- **有効応力と公称応力の対応を、ファミリの外のクラスにした(`returnmap.models.EffectiveStress`)。** スカラーの
  損傷の、応力への効き方 `σ = (1 − D) σ̃` を、配列の式として持つ mix-in である: `effective_stress`、
  `nominal_stress`、`damaged_stiffness`、`nominal_tangent`、`undamaged_stiffness` と、エネルギー解放率
  `energy_release_rate`(`Y = ½ σ̃ : C0⁻¹ : σ̃`)。残差の行を持たないので、公称応力を未知数にするモデルも、
  有効応力の空間で書いた手書きの解法の前後に損傷を足すモデルも使える(後者が足すのは、試行応力、応力、
  整合接線の 3 式)。`J2IsotropicDamage*` と `J2IsotropicDamageCrackClosure*` は、これを継承する(結果は、
  丸め誤差の範囲で変わらない: 応力で 7.7e-16、接線で 2.0e-14)。`J2IsotropicDamageUnilateral*` は、対応が
  別の形なので使わない。「組み込みモデルと次元選択」の 1 節、設計メモ 4.31。

**修正**

- **損傷モデルの損傷 `D` が、限界損傷 `D_c` で止まる(#158)。** 発展則に上限が無く、損傷の強さ `S` が小さい、
  またはひずみが大きいと、`D` が 1 を超えたまま(有効な剛性が負のまま)収束して計算が続いていた(範囲の端の
  `E=1000` で `D` の最大が 1610)。`D` が 1 に近づく途中で収束しなくなる組もあった。限界損傷 `D_c`
  (`0 <= D_c < 1`、目安の値 0.5)をパラメータに足し、`D_{n+1} = min(D_n + (Y/S)^s Δp_D, D_c)` にした。`D` は
  `D_c` で止まり、剛性が `(1 − D_c)` 倍のまま計算が続く(破壊の判定ではない。要素の削除もステップの
  打ち切りも無い)。`D_c` より下の結果は、`D_c` の値に依らない(`min` は滑らかにしていない)。目安の値での
  標準の載荷履歴の結果は、丸め誤差の範囲で変わらない(`D` の最大は 0.057。0.5.0 との差は、応力で 4.6e-15 以下)。範囲の検査の不合格は、9 モデルの 35 組から 17 組に
  なった: `J2IsotropicDamage` と `CrackClosure` の 3D と平面応力は全部の組が合格し、残りは、接線の差分の
  参照の精度(#157)と、`Unilateral` の `σ̃ → σ` の逆算(#159)である。
- **`YUKinematic` の μ の反復が収束しないとき、非収束として扱う(#129)。** 停留曲面の更新の内側の反復が
  収束しないと、モデルは残差の評価の中から `ValueError` を送出していた。`ValueError` は呼び出しの誤りとして
  扱われるので、`compare_models` と `run_simulation` は例外で止まり、`SubSteppingIntegrator` は増分を
  分割せず、`returnmap check --range` は乱数の載荷履歴の途中でコマンドごと止まることがあった(止まるかどうかは
  丸め誤差で変わる)。`StepFailure` を送出するようにした。`YUKinematic1D` の粗い載荷(±5 % を 1 区間
  2 ステップ、±10 % を 1 区間 2〜5 ステップ)は、解き直しで収束する。±2 % を 1 区間 4 ステップは、9 番目の
  ステップが非収束になり、`SubSteppingIntegrator` がそれを 2 分割して解く。UMAT は、もとから同じ条件で
  非収束を返す。

- **Yoshida-Uemori の 2 つの UMAT が、`Δλ < 0` の解を収束として返さない。** 手書きの NR の残差には
  `Δλ < 0` の根があり、降伏ひずみの数十倍の増分でそこへ収束することがある。Python の積分器はこの解を
  非収束として扱うが、UMAT の中核 (`yu_kinematic_3d`、`yu_kinematic_ps`) は残差の大きさだけで収束を決めて
  いたので、3D の UMAT は収束を報告し、入口が `STRESS` と `STATEV` を更新していた (例: 単軸ひずみを
  2.5 % 与えた状態から、降伏ひずみの 60 倍の増分で `Δλ = −0.060`)。中核は、収束の判定の後に `Δλ` の符号を
  確かめ、負なら非収束を返す (平面応力の中核の `fail_code` は 5)。入口は、ほかの非収束と同じく `PNEWDT` を
  下げ、`STRESS` と `STATEV` を変えずに戻る。`C_1` または `C_2` が大きい組 (範囲の端の 1e5) では、3D でも
  平面応力でも、標準の載荷履歴の増分でこの解に収束する。目安の値の平面応力では、この解に収束する増分は
  見つかっていない。収束するステップの結果は変わらない。
- **Yoshida-Uemori の停留の判定が、増分の大きさに依らない。** 判定のゲート `H(g)` の引数 `g`(ステップ開始時の
  停留曲面から測った `β` の位置)は応力の単位を持ち、遷移の幅(±0.01 MPa 程度)が固定だった。`β` が曲面を外へ
  押すステップでは `g` はそのステップで `β` が進んだ長さなので、増分が小さいと `g` が幅の中に入り、ゲートが 1 に
  ならない(増分を 0 に近づけると 1/2)。限界曲面の半径 `R` と停留曲面が、増分を細かくするほど遅く進んでいた。
  引数を、そのステップで `β` が進む長さ `ℓ = k |Δλ| ‖(b/Y) ξ − β‖` に対する比 `g / ℓ` にした(`ℓ` は発展則から
  計算する。解では `‖β_{n+1} − β_n‖`)。遷移の幅は進む長さの ±1 % 程度で、増分の大きさにも応力の単位にも依らない。
  3 つのクラスと 2 つの UMAT(`yu_kinematic_3d`、`yu_kinematic_ps`)を変えた。UMAT の引数は変わらない。

  | 3D、単軸応力、軸ひずみ 0 → 0.1 の分割数 | 100 | 1000 | 10000 | 100000 |
  |---|---|---|---|---|
  | 最終の応力(MPa)、0.5.0 | 721.588 | 722.339 | 717.396 | 686.891 |
  | 最終の応力(MPa)、変更後 | 721.588 | 722.340 | 722.415 | 722.423 |

  ゲートが 0 か 1 のステップの結果は、ビット単位で変わらない(標準の単軸の履歴、2 % と 3 % の反転繰返し)。`β` が
  停留曲面をまたぐステップ(ゲートが中間の値のステップ)を含む履歴では変わる: 標準の多軸の履歴で、応力は 3D で
  1.8e-7、平面応力で 5.8e-4(相対値)。ゲートは `σ`、`θ`、`β`、`Δλ` の関数になったので、平面応力の手導出の
  ブロック `[theta][stress]`、`[theta][theta]` にも、ゲートを定数として扱う近似を宣言した
  (`approx_when="stagnation_gate_in_transition"`。`[theta][beta]`、`[theta][dlambda]`、手書きの接線は宣言済み)。
  `b = 0`(`β` が動かない)では判定に使う量が無く、ゲートが丸め誤差で決まる(README の「制約」)。
  文書の「応答を計算する」の非収束の例(`YUKinematic1D`、±2 % を 1 区間 5 ステップ)は、直す前のゲートが原因で
  収束しなかったもので、直した後は収束する。例を、`YUKinematic3D` の手書きの解法が `Δλ < 0` の根に収束する
  増分に替えた。

**文書**

- **組み込みモデルの範囲の検査の結果を、ファミリの README に記録した。** 0.5.0 の `returnmap check --range` を組み込みの
  30 モデルに実行すると、20 モデルに不合格の組がある(Chaboche の背応力 3 つ、OW、J2 損傷、YU)。不合格の組と
  分かっている原因を、各ファミリの README の「検証」に書き、Issue(#157〜#160、#129)に記録した。モデルと検査は
  変えていない。YU の README の「制約」に、パラメータどうしの関係(`B > Y`、`C_1 > C_2`、`E > Ea`)を書いた。

## 0.5.0(2026-11-23)

モデルの仕様書(ファミリの `README.md`)から実装し、検査で確かめる進め方に要るものを足した: パラメータの
範囲の端と乱数の載荷での検査、ABAQUS の入口の検査、検査のコマンド、仕様書と指示文の雛形。Ohno-Wang 型の 3D に
手書きの解法と UMAT を足した。組み込みモデルの収束したステップの結果は、`OWKinematic3D` の既定の経路
(手書きの解法になる。自動微分との差は 1e-9 以下)を除いて 0.4.1 から変わらない。

**移行**

| 対象 | 0.4.1 | 0.5.0 |
|---|---|---|
| 入口 `umat` を持たない f2py モジュールを宣言した `Umat` | `check_model` は合格 | `Umat(..., entry=None)` と宣言する。宣言しなければ不合格 |
| `STATEV` の並びが状態変数の宣言の順と異なる UMAT | — | `Umat(..., statev=[...])` で並びを宣言する |
| 手書きの解法を持つモデルの UMAT | Python と `stress_tol`(既定 `1e-6`)で比べる | `1e-10`(接線 `1e-9`)で比べる |
| `PythonIntegrator(OWKinematic3D(...))` | 自動微分で解く | 手書きの解法で解く(差は 1e-9 以下)。自動微分は `PythonNumericalIntegrator` |
| `returnmap build --family`(UMAT の宣言が無いパッケージ) | 終了コード 1 | 終了コード 0 |
| 雛形(`examples/model_family/`)が依存する returnmap | `v0.4.1` | `v0.5.0` |

**追加**

- **`check_range(model)`: パラメータの範囲の端と、乱数で作った載荷履歴での検査。** `check_model` は 1 組の
  パラメータと、降伏ひずみに合わせた載荷履歴で検査する。`check_range` は同じ比較を、パラメータを 1 つずつ
  `param_meta` の範囲の端に置いたモデル(`parameter_variants`)と、全成分を動かす 3 つの大きさの乱数の
  履歴(`random_histories`)で行う。乱数の履歴では、誤った答えだけを不合格にし、解けなかった増分は件数を
  報告する(解法が例外を送出する増分を含む)。手書きの経路と自動微分の経路は、応力・状態・接線を、ともに
  収束した全ステップで比べる。どの履歴も比較できるところまで解けなかった場合は、不合格になる。UMAT が
  宣言されビルドしてあれば、すべての組で比較する。パラメータどうしに制約があるモデルは、検査する組を
  ファミリの `verification.py` に `variants(model)` として宣言する(文書の「検査の一覧」8 節)。

- **`check_model` の `UMAT entry` の行: ABAQUS が呼ぶ入口の検査。** UMAT の比較の対象は、今までは中核の
  サブルーチンだけで、`PROPS` と `STATEV` を展開する入口(`umat`)は、共通の検査では一度も呼ばれなかった。
  新しい行は、中核が進めた各ステップと同じ状態・増分を、ABAQUS の引数の形で入口に与え、中核と比較する。
  `check_range` も、乱数の履歴で同じ比較を行い、解けなかった増分では入口が `PNEWDT` を下げて `STRESS` と
  `STATEV` を変更しないことを確かめる。`Umat` に `entry`(入口の名前。既定は `umat`、無ければ `None`)と
  `statev`(`STATEV` の並び。既定は状態変数の宣言の順)を足した。`Umat.entry_integrator(model)` は、入口を
  integrator として返す(文書の「UMAT を確かめる」4 節)。入口と中核の比較の許容値は `1e-12` である
  (入口は中核の値を受け渡すだけなので、差は 0 になる)。

- **Ohno-Wang 型のモデルの 3D に、手書きの解法と UMAT を足した(`OWKinematic3D`)。** 離散化した発展則は
  背応力について閉じた形で解けないが、`w = 1 / (1 + γ Δλ ᾱ)` と置くと未知数がスカラー 1 個になる。
  区間で保護した Newton 法で解き、整合接線は閉じた式で与える(`γ > 0` で非対称)。UMAT は
  `fortran/ow_kinematic_3d.f90` で、`returnmap build --family returnmap.models.ow_kinematic` がビルドする。
  `PythonIntegrator(OWKinematic3D(...))` は、今までの自動微分ではなく、手書きの解法を使うようになる
  (結果の差は 1e-9 以下。自動微分で解く場合は `PythonNumericalIntegrator`)。README を仕様書の形にし、
  性質 P1〜P12 を 1 つずつテストにした(`tests/test_properties.py`)。検査にかけるモデルに、動的回復の
  弱い組(`gamma = 1`)を足した。仕様書から LLM に実装させる試行で作られ、導出も含めて検査で確かめたもの
  である。
- **`returnmap check --family <パッケージ>`: 宣言したモデルの検査をコマンドで実行する。** パッケージが
  `verification.py` の `MODELS` に宣言したモデルのすべてに `check_model` を実行し、報告を表示する。
  不合格の行には、元の検査の報告を続けて表示する。全モデルが合格すれば終了コード 0、それ以外は 1 である。
  `--range` は `check_range` も実行する。`--require-built` は、宣言されているがビルドしていない UMAT を
  不合格に数える(指定しなければ、今までどおり `not built` として合格に数える)。

**文書と例**

- **「仕様書から実装する」のページを足した。** ファミリの `README.md` を仕様書として書き、それをもとに実装を
  依頼し、結果を確認する手順である。仕様書は「完成時の文書に空欄がある状態」として書く(書いてある節には
  従い、`(未記入)` の節は実装した者が書く)。雛形、節ごとの書き方の規則、指示文、確認の項目を示す。
- **雛形(`examples/model_family/`)に、仕様書と指示文の雛形(`templates/`)、`Makefile`、`Dockerfile`、
  `.gitignore` を足した。** `make docker-check` は、コンテナの中で UMAT をビルドし、テストと
  `returnmap check --require-built` を実行する。`.gitignore` は、ビルド先の `fortran/` だけを無視する
  (`fortran/` と書くと、ファミリの UMAT のソースのディレクトリも無視される)。
- **「仕様書から実装する」に、既存のファミリに次元を足す場合の書き方を足した。** 節を次元ごとに並べること、
  新しい次元の性質に検証済みの次元との一致を入れること、既存の次元のコードを変更しないことである。
- **雛形の Voce のファミリを、仕様書の形にした。** README に、出典、量の種別、性質(P1〜P8)、近似、UMAT の
  インターフェース、検証(対象、報告、範囲)を書いた。性質を 1 つずつテストにした
  (`tests/test_properties.py`)。README の「報告」は `returnmap check` の出力で、テストが照合する。

**変更**

- **`returnmap build --family` は、UMAT を 1 つも宣言していないパッケージに対して、何もビルドせずに
  終了コード 0 で終わる。** 今まではエラー(終了コード 1)だった。UMAT を足す前のファミリでも、ビルドと検査を
  続けて行うコマンドがそのまま使える。
- **収束しなかったステップの結果は、弾性接線を持つ(`raise_on_nonconverged=False` の場合)。** 今までは、
  手書きの接線(`user_defined_tangent`)が非収束の反復値で呼ばれ、接線が例外を出すと、値で返るはずの非収束が
  例外になっていた。自動微分の経路では、反復値での接線が遅延して計算されていた。
- **`check_tangent` は、差分が分解できない大きさの接線を、差分の丸め誤差に対して測る。** 中心差分の接線は、
  弾性剛性の 1e-12 倍程度の丸め誤差を持つ。弾性剛性の 1e-8〜1e-7 倍の接線(ほぼ飽和した硬化)では、この
  丸め誤差だけで相対誤差が許容値 `1e-5` を超え、正しい接線が不合格になっていた(`check_range` の乱数の載荷で
  現れた)。報告は差分の丸め誤差(`TangentReport.resolution`)を持ち、接線がそれを許容値で割った値より
  小さい場合は、差が丸め誤差の範囲内であれば合格とする。それより大きい接線と、0 の接線の扱いは変わらない。
- **`crosscheck` は、0 の接線を、その履歴の最大の接線に対して測る。** 1 次元の完全塑性では接線が 0 で、
  自動微分の接線は、環境によって厳密な 0 にも 1e-11 にもなる。後者の場合、0 を返す手書きの接線との差が
  100 % の誤差として数えられ、`check_model` の「手書きと自動微分の一致」の行が不合格になっていた
  (`J2Isotropic1D` の `H=0`。Linux のコンテナで現れ、macOS では現れなかった)。参照の接線が、その履歴の
  それまでの最大の接線(弾性接線を含む)より 8 桁以上小さい場合は、その最大の接線に対して測る。
  `check_tangent` の 0 の接線の扱いと同じ基準である。
- **手書きの解法を持つモデルの UMAT は、Python との比較の許容値が `1e-10` になる(接線は `1e-9`)。** 今までは
  `stress_tol`(既定 `1e-6`)だった。UMAT は手書きの解法の移植で、これまでの UMAT はどれも 1e-13 以下で
  一致している。6 桁の一致では、Fortran のソースに単精度で書いた定数(Python との差は 1e-7 程度)が検出され
  なかった。自動微分だけで解くモデルの UMAT は、今までどおり `stress_tol` で比べる(別の解法どうしの比較に
  なるため)。`check_range` の UMAT の比較も同じである。
- **ビルドした UMAT のモジュールに入口 `umat` が無い場合、`check_model` は不合格になる。** 入口を持たない
  モジュールは、`Umat(..., entry=None)` と宣言する。
- **`check_model` の接線の差分検査の刻みが、ひずみの小さいモデルで小さくなる。** 今までは固定の `1e-7` で、
  降伏ひずみが小さいパラメータ(たとえば降伏応力 1 MPa、ヤング率 210 GPa)では、差分の打ち切り誤差だけで
  許容値を超えていた。刻みは、`1e-7` と、ステップの応力が弾性で対応するひずみ(`max|σ| / max|C|`)の
  1 万分の 1 のうち、小さいほうである。`max|C|` はヤング率の 1.3 倍程度なので、降伏ひずみが 1e-3 程度の
  モデルでも、応力が小さいステップでは刻みが小さくなる。組み込みの 21 モデルの標準の検査では、接線を
  差分と比べる 227 点のうち 37 点で `1e-7` より小さくなり(最小 4.7e-8)、数値は変わるが合否は変わらない。
  `check_tangent` を直接呼ぶ場合の既定(`eps=1e-7`)は変わらない。

## 0.4.1(2026-11-22)

文書を、利用者がすることの順に組み直した。不具合を 1 つ直した。組み込みモデルの計算の結果は 0.4.0 から変わらない。

**文書と例**

- **文書を、利用者がすることの順に組み直した。** 「既存のモデルを使う」(応答を計算する、試験データに合わせる、
  モデルを比べる)、「自分のモデルを UMAT にする」(新しいモデルを足す、モデルを書く、手書きの解法を照合する、
  UMAT を確かめる)、「組み込む」(サービスに組み込む)は手順のページ、「解説」(組み込みモデルと次元選択、
  フィッティングの設定、モデルのフック、検査の一覧、構成と規約、非収束の扱い)は仕様を引くページである。
  「Fortran UMAT クロス検証」は「UMAT を確かめる」に統合し、「概念」は「構成と規約」と「非収束の扱い」に分けた。
- **ページのコードは、実行されるファイルから取り込む。** 手順のページは `examples/` のスクリプト、仕様のページは
  組み込みモデルのソースである。テストがスクリプトを実行し、ページに載せた出力と比べる。
- **`examples/` は、文書のページに対応するスクリプトだけにした。** `example_response.py`、
  `example_identification.py`、`example_compare_models.py`、`example_service.py`、`example_fitting.py`、
  `example_checks.py` と、`model_family/`(`report.py`、`umat_crosscheck.py` を足した)。
  `example_j2_uniaxial.py`、`example_fit_j2.py`、`example_custom_model_workflow.py`、
  `example_fortran_crosscheck.py` は削除した(内容は上のスクリプトと文書に移した)。
- **損傷モデルの図を、定式化のページに載せた。** 図を描くスクリプトは `docs/figures/` に移した
  (`make docs-figures`)。
- **雛形(`examples/model_family/`)が依存する returnmap の版を `v0.4.1` にした。** 今までは `v0.3.2` のままだった。

**修正**

- **`MixedDriver` が、ひずみを与える成分が 1 つのとき、1 次元の載荷履歴を受け取る。** 今までは形が
  `(N, 1)` の配列だけを受け取り、1 次元の配列は `ValueError` になっていた。試験の記録(1 次元の配列)から
  `FitTarget.stress_strain(strain, stress)` で作ったターゲットを、3D のモデルと
  `driver_factory=lambda i: MixedDriver(i, prescribed_strain_idx=[0])` で使うと、この誤りになっていた。
  `StrainDriver` は以前から 1 次元の配列を受け取る。

**配布**

- **sdist の中身を絞った** — パッケージ本体(`src/`)と README、変更履歴、ライセンスだけにした。今までは
  リポジトリのほぼ全部(文書、例、開発用のファイル)が入っていた。wheel の中身は変わらない。
- **パッケージの情報** — 分類(classifiers)、キーワード、変更履歴と Issue へのリンクを足した。
- **README の中のリポジトリ内への相対リンクを、絶対 URL に変えた。**

## 0.4.0(2026-11-21)

Chaboche モデルを 2 つ足し、文書を整えて公開した。既存のモデルの計算結果は 0.3.2 から変わらない。

**新しいモデル**

- **`ChabocheKinematic`(`3D` / `PS` / `1D`)** — Armstrong-Frederick の移動硬化に、飽和する等方硬化
  `dR = b (Q∞ − R) dp` を足したモデル。`Qinf = 0` で `AFKinematic` とビット単位で一致する。
- **`ChabocheKinematicMulti`(`3D` / `PS` / `1D`)** — 背応力 3 つと等方硬化 3 項を重ね合わせる。
  1 項ずつだけ残すと `ChabocheKinematic` と一致する。
- どちらも自動微分で解く(手書きの解法と UMAT は無い)。定式化は各ファミリの `README.md` にある。

**テスト**

- **載荷の種類と次元をまたいだ整合**を、全モデルで確かめるテストを足した。引張とせん断が同じ曲線
  (相当応力 対 累積塑性ひずみ)に乗ること、単軸応力の応答が 1D・3D・平面応力で一致すること。
  流れ方向の Voigt 規約の取り違えは、せん断成分にしか現れず、単軸の計算では見つからない。

**文書**

- **「新しいモデルを足す」** — Python のモデルから検証済みの UMAT までの手順のページと、その完成形の例
  (`examples/model_family/`: J2 + Voce 硬化の 1 ファミリを、独立したリポジトリの形で持つ)。
- **組み込みモデルの定式化** — 各ファミリのディレクトリに `README.md` を置いた(式、状態変数、パラメータ、
  飽和値などの性質、検証の範囲)。ガイドの「組み込みモデルと次元選択」から読める。
- **既存のページの抜けを埋めた** — 「シミュレーション実行」に載荷履歴の作り方と、解けなかったときの扱い。
  「モデルを作る」に、折れと切り替えを滑らかに書くための smooth 関数と、切り替えで有限の量を出し入れする形の
  注意。README と目次を、2 つの使い道(既存のモデルを使う / 自分のモデルを UMAT にする)で分けた。
- **文書の公開** — <https://toruinaba.github.io/returnmap/>。`main` に入るたびに GitHub Actions が文書をビルドして GitHub Pages に公開する。
  プルリクエストでは、文書のビルド(警告はエラー)だけを行う。
- **ファミリの範囲を決めた** — 1 つのディレクトリに入れるのは、1 つのモデルと、それを継承した変種。
  互いに独立なモデルは、系統が同じでも別のディレクトリにする(「新しいモデルを足す」に書いた)。
**そのほか**

- **`OWKinematic` の `gamma` に単位を付けた**(`param_meta` の `unit="1/MPa"`)。発展則が
  `γ·‖α‖·α` なので、Armstrong-Frederick の `gamma`(無次元)とは単位が違う。値と計算は変わらない。

## 0.3.2(2026-11-21)

自動微分のリターンマッピングが、失敗したステップを 1 回解き直すようになった。今まで解けていた計算の結果は
変わらない(ビット単位で同じ)。変わるのは、今まで非収束になっていたステップの一部が解けるようになることである。

- **失敗したステップの解き直し。** 自動微分の NR は試行点(σ_trial、Δλ = 0)から始める。増分が降伏ひずみの数倍に
  なると、この反復が Δλ < 0 の根に 2 次収束したり、発散したりするモデルがある。そのステップだけ、Δλ の初期値を
  塑性側の見積もり(試行点で σ と Δλ だけの Newton 1 歩を取ったときの Δλ)に変えて、もう 1 回解く。方程式は同じ
  なので、解ければ同じステップの根であり、増分の分割のような別の積分にはならない。
- **`nr_restart=False`** — 解き直しをしない integrator(0.3.1 までの解法)。解き直しの有無を同じ履歴で比べる
  ために残してある: `PythonIntegrator(model, nr_restart=False)`。`compare_models` は integrator をそのまま
  受け取るので、2 つを並べられる。
- **記録** — `StressUpdateResult.n_restarts` / `ReturnMappingResult.n_restarts`(0 か 1)、`ModelRun.n_restarts`
  (履歴での合計)。`compare_models` の表には、解き直しがあったときだけ `restarts` の列が出る。解き直した
  ステップの `n_iterations` と `residual_history` は 2 回分を持つ。
- **変わらないもの** — 手書きのリターンマッピング(`user_defined_return_mapping`)と UMAT は対象外で、今までどおり。
  2 回目も解けなければ今までどおり非収束(`raise_on_nonconverged` に従う)。
- **変わりうるもの** — 今まで途中で止まっていた履歴が最後まで進む。`fit_params` では、ペナルティになっていた評価の
  一部が成功するようになるので、探索の道筋が変わることがある。

確かめた範囲: 組み込みの 21 モデルの検査用の履歴は、解き直しの有無で結果が同じ(解き直しは 1 回も起きない)。
returnmap-internal の 23 モデルを合わせた 85 本の履歴では、完走が 78 本から 85 本になった。

## 0.3.1(2026-11-20)

returnmap-internal のモデルを共通の検査にかけて分かった、検査の側の抜けを埋めた。0.3.0 からの非互換は無い。

- **接線が 0 のステップで `check_tangent` が必ず不合格になっていた。** 降伏棚や 1 次元の完全塑性では、整合接線が
  厳密に 0 になる。中心差分は丸め誤差(弾性剛性の 1e-12 倍程度)を返すので、「0 と丸め誤差」を比べて誤差 1 と
  判定していた。差分の接線が弾性剛性より 8 桁以上小さいときは、弾性剛性に対して測るようにした
  (`TangentReport.elastic_scale`)。それ以外の接線の測り方は変わらない。
- **`Umat(props=[...])`** — UMAT が受け取るパラメータの名前を、その順で宣言する。`param_names` と順が違う UMAT や、
  一部しか受け取らない UMAT(Python 側だけで分岐を選ぶパラメータがあるもの)を宣言できる。省略すると
  `param_names` の順。
- **`standard_histories(model, eps_y=...)`** — 標準の載荷履歴を測る尺度のひずみを渡せる。弾性域の無いモデル
  (下負荷面モデルなど)は降伏ひずみが定まらないので、ファミリの `verification.py` で
  `histories = lambda model: standard_histories(model, eps_y=...)` と書く。標準と同じ名前で宣言した履歴は、
  標準のものを置き換える。

## 0.3.0(2026-11-20)

モデルの置き方と検証の仕方を整えた。公開の import パスと計算結果は 0.2.1 から変わらない。変わるのは、
リポジトリの中のファイルの場所、`returnmap build` の書き方、Makefile のターゲット名である。

**モデルを 1 ファミリ 1 ディレクトリにまとめた。** 1 つのモデルに属するものが 5 箇所に散っていた(モデル本体、
`tests/unit/models/`、`tests/integration/models/`、`tests/benchmarks/<model>/`、`fortran/`)のを、
`src/returnmap/models/<family>/` に集めた。計算結果は変わらない。

```
src/returnmap/models/yu_kinematic/
  __init__.py      # 公開するクラス
  model.py         # モデル本体
  fortran/         # UMAT のソース(持つモデルだけ)
  tests/           # そのモデルのテスト
```

- **import は変わらない。** `from returnmap.models import YUKinematic3D` のまま。
- **モデルのテストも配布物に入る。** pip で入れた先で `pytest --pyargs returnmap.models.yu_kinematic` を実行できる
  (UMAT との比較は、コンパイルしたモジュールが無ければ skip される)。UMAT のソースも入る。
- **UMAT のソースの場所**: `fortran/j2_isotropic_3d.f90` → `src/returnmap/models/j2_isotropic/fortran/`、
  `fortran/yu_kinematic_{3d,ps}.f90` → `src/returnmap/models/yu_kinematic/fortran/`。`fortran/` には全 UMAT が共有する
  `abaqus_stubs.f90` が残り、f2py モジュールのビルド先でもある(`make fortran-build-*` は従来どおり)。
- **Makefile**: `make test` は全モデルのテスト(slow と fortran を除く)を含む。`test-benchmarks` /
  `test-benchmarks-fortran` は `test-models` / `test-models-fortran` になった。`tests/benchmarks/` は無くなった。
- **`@verified_against_fortran(test=...)`** のパスは、モデルのモジュールがあるディレクトリから見た相対パスで書ける
  (`"tests/test_numerical_vs_fortran.py::..."`)。ファミリのディレクトリを動かしても切れない。リポジトリ直下からの
  パスも従来どおり使える。

**共通の検査 `check_model` を足した。** モデルが宣言しているものに応じて、当てはまる検査を全部走らせ、何を検査したかを
報告する。Python のモデルだけ(自動微分で解くだけ)なら「収束」と「接線」で合格し、`@hand_block` や手書きの
リターンマッピングを足すと、その検査が加わる。

```python
report = check_model(YUKinematic1D.at_defaults())
assert report.passed, report.summary()
```

- **`MaterialModel.at_defaults()`** — `param_meta` の目安の値でモデルを作る(`Model.at_defaults(gamma=50.0)` のように
  一部を置き換えられる)。コンストラクタが全パラメータを要求するのは変わらない。
- **検証の宣言 `verification.py`** — 各ファミリのディレクトリに置く。`MODELS`(検査にかけるモデル)と、必要なら
  `histories(model)`(標準の載荷履歴に足すもの)。`check_model` が名前で見つける。
- **`tests/test_verification.py`** — 各ファミリで `check_model` を回す。全参照モデル 21 個が対象。
- **`standard_histories(model)`** — 検査に使う標準の載荷履歴(単軸と、直応力・せん断を同時に動かす多軸)。
- `estimate_yield_strain` は、降伏関数が応力以外の状態を見るモデル(準片側損傷)でも降伏ひずみを返す。これまでは
  単位を持つ値(剛性の逆数)に落ちていて、`generate_strain_history` の履歴が降伏に届かなかった。

**意図した近似を、近似になるステップだけ宣言できるようにした。**

- `@hand_block(row, col, approx_when="メソッド名", note=...)` — そのメソッドが真を返すステップだけ近似と宣言する。
  該当するステップは比較から外して数え、ほかのステップは厳密な許容値のまま検査する(`approx=` も付けると、
  外さずにその値で判定する)。これまでの `approx=` だけの宣言(全ステップに効く)はそのまま使える。
- `@hand_tangent(approx=..., approx_when=..., note=...)` — 手書きの接線(`user_defined_tangent`)の近似を
  同じ形で宣言する。`check_model` が読む。これまで接線には近似を宣言する手段が無かった。
- `HandBlockCheck` に `n_approx_points` / `approx_err` / `approx_tol`、`ModelReport` に `approximations`
  (モデルが宣言している近似の理由)を足した。

**YU の 3D と平面応力の手導出に、近似の宣言を付けた。** `check_model` を全参照モデルに回して分かったこと:
手導出のヤコビアンと手書きの接線が、停留曲面のゲート(`smooth_heaviside(g_stag)`)を定数として扱っている。
ゲートが 0 か 1 のステップでは厳密だが、収束点の `g_stag` が平滑化の幅に入ったステップ(ゲートが中間の値)では、
接線が最大 4 % ずれ、平面応力の `[theta][beta]` ブロックが自動微分と合わない。応力と状態はそのステップでも
自動微分と一致する。導出は変えず、そのステップだけ近似であること(`stagnation_gate_in_transition`)を宣言した。
標準の履歴では 80 ステップ中 1〜3 ステップが該当する。

**UMAT のビルドとテストに要るものを、パッケージが配るようにした。** returnmap を入れてあれば、モデルを置く
リポジトリに要るのは UMAT のソースとテストだけになる。

- **`abaqus_stubs.f90` がパッケージに入った**(`fortran/abaqus_stubs.f90` → `src/returnmap/fortran/`)。
  `returnmap build --abaqus-stubs <source.f90> --name <module>` が一緒にコンパイルする。`returnmap stubs` は
  そのパスを出す(f2py やコンパイラを直接呼ぶとき用)。
- **`returnmap build --link <lib>`** — リンクするライブラリを渡す(`--link lapack --link blas`)。これまでは
  渡せなかったので、LAPACK を呼ぶ UMAT(YU)は Makefile から f2py を直接呼んでいた。`make fortran-build-*` は
  すべて `returnmap build` を使うようになった。
- **pytest のプラグイン**(`returnmap.pytest_plugin`)— returnmap を入れてあれば自動で効く。`fortran` / `slow`
  マーカーを登録し、プロジェクト直下の `fortran/`(ビルド先)を `sys.path` に足す。`conftest.py` と
  `pyproject.toml` に同じことを書かなくてよい。pip で入れた先で `pytest --pyargs returnmap.models` を実行しても、
  未登録マーカーの警告が出なくなった。

| これまで | これから |
|---|---|
| `returnmap build fortran/abaqus_stubs.f90 <source.f90> --name <module>` | `returnmap build --abaqus-stubs <source.f90> --name <module>` |
| `python -m numpy.f2py -c abaqus_stubs.f90 <source.f90> -m <module> -llapack -lblas` | `returnmap build --abaqus-stubs <source.f90> --name <module> --link lapack --link blas` |

**UMAT を宣言する。** UMAT まで行ったモデルは、ファミリの `verification.py` に `UMATS` を書く。

- **`Umat(model, module=, sources=, libraries=, ...)`**(`returnmap.verification`)— モデルのクラスと、その UMAT の
  ソース・リンクするライブラリの対応。
- **`returnmap build --family <package>`** — 宣言された UMAT を全部ビルドする(`--family returnmap.models` で
  全ファミリ)。`make fortran-build-umat` / `fortran-build-yu` はこれを呼ぶ。`fortran-build-yu-ps` は
  `fortran-build-yu` に含めた。`fortran-build-all` を足した。
- **`check_model` に `UMAT` の行** — ビルド済みの UMAT を、Python のモデルと同じ載荷履歴で走らせて全ステップで
  比べる。未ビルドなら `not built` で、不合格にはしない。


## 0.2.1(2026-11-20)

既存のモデルを使う人のための入口を整えた。0.2.0 からの非互換は無い。

- **チュートリアル「試験データにモデルを合わせる」**(`docs/guide/tutorial.md`)。CSV の読み込みから、手での調整、
  フィット、全点での仕上げ、パラメータを振るところまで。通しのスクリプトは `examples/example_identification.py`、
  スライダーで調整する marimo のノートブックは `examples/notebook_tuning.py`(`uv sync --extra notebook`)。
- **README のクイックスタートを引張・圧縮試験にした。** これまでは 3D モデルに ε11 だけを与える単軸ひずみだった。
- **`fit_params(..., progress=...)`** — 評価のたびに `progress(回数, その残差, 最良の残差)` を呼ぶ。`progress=print`
  で長いフィットの進み具合が見える。
- **`SlowFitWarning`** — 目的関数の 1 回の評価に 0.5 秒(`SLOW_EVALUATION_SECONDS`)以上かかるとき、`fit_params` が
  探索の前に 1 度だけ警告する。実測の時間、手書きのリターンマッピングを持たないモデルならその旨、短くする手段を
  知らせる。フィットはそのまま進む。
- **`YUKinematic` の `param_meta`** — 12 個のパラメータに、説明・単位・目安の値・範囲を付けた。全参照モデルの
  `param_meta` が揃っていること、目安の値で計算が通ることをテストで確認している。

## 0.2.0(2026-11-20)

API を全面的に見直した。**0.1.0 との互換性は無い**(0.x の間は破壊的変更を行う。互換シムは置かない)。
既存モデルの計算結果は変わらない — 全参照モデルの応力・状態・接線の履歴が、0.1.0 と丸め誤差の範囲で一致する。

以下は 0.1.0 から移行するときの対応表である。

### パッケージ名

**`manforge` から `returnmap` に改名した。** 0.1.0 の名前は、何をする道具かが読み取れなかった。モデルを書いて比べる
ときも、手書きのアルゴリズムを検査するときも、UMAT と突き合わせるときも、中身はリターンマッピングを解いて結果を見る
ことなので、それを名前にした。機能は変わらない。

| 0.1.0 | 0.2.0 |
|---|---|
| `import manforge`、`from manforge.core import ...` | `import returnmap`、`from returnmap.core import ...` |
| `uv run manforge build ...`(CLI) | `uv run returnmap build ...` |
| 配布名 `manforge` | `returnmap` |
| Docker イメージ `manforge-fortran` | `returnmap-fortran`(`make docker-build` で作り直す) |

下の表の左の列は 0.1.0 の書き方なので、`manforge` のままにしてある。

### モデルの定義

**フックの署名。** 予測子以外のフックは、1 ステップの入力をまとめた `Increment`(`inc.state_n` /
`inc.strain_inc` / `inc.trial`)を受け取る。引数リストが違うモデルは、クラス定義時に `TypeError` になる。

| 0.1.0 | 0.2.0 |
|---|---|
| `elastic_stiffness(state=None)` | `elastic_stiffness(state)`(状態は必須) |
| `elastic_check(state_n, *, stress_trial, strain_inc=None)` | `elastic_check(inc)` |
| `elastic_update_state(state_n, *, stress_trial, strain_inc=None)` | `elastic_update_state(inc)` |
| `update_state(dlambda, state_new, state_n, *, stress_trial=None, strain_inc=None)` | `update_state(new, dlambda, inc)` |
| `state_residual(state_new, dlambda, state_n, *, stress_trial, strain_inc=None)` | `state_residual(new, dlambda, inc)` |
| `user_defined_return_mapping(stress_trial, C, state_n)` | `user_defined_return_mapping(inc)` |
| `user_defined_tangent(stress, state, dlambda, C, state_n, *, stress_trial=None, strain_inc=None)` | `user_defined_tangent(new, dlambda, inc)` |
| — | `elastic_tangent(inc)`(予測子を override したときの手書きの弾性接線) |
| λ、μ から剛性を手で組む | `self.isotropic_stiffness()`(`E` と `nu` から) |

- `stress_trial` は `inc.trial["stress"]`、ステップ開始時の状態は `inc.state_n`、Δε は `inc.strain_inc`。
- `default_stress_residual(new, dlambda, stress_trial)` は σ_trial を必ず受け取る(`None` は不可)。

**コンストラクタ。** モデルは `__init__` を書かない。`param_names` が唯一の宣言で、基底クラスが同名の
キーワード引数を受け取る。

| 0.1.0 | 0.2.0 |
|---|---|
| `def __init__(self, dimension=SOLID_3D, *, E, nu, ...)` と `self.E = E` の並び | 削除する(`param_names` だけ書く) |
| パラメータの既定値(`p_D=0.0`、`h=0.2` など) | 無し。全パラメータ必須 |
| `Model(PLANE_STRAIN, E=...)`(位置引数の次元) | `Model(dimension=PLANE_STRAIN, E=...)` |
| 次元別クラスの `__init__` | クラス本体に `dimension = SOLID_3D` と書く。固定したクラスに別の次元は渡せない |
| 定数を `__init__` で `self.ae = 0.5` | クラス属性 `ae = 0.5` |
| パラメータ以外の設定 | `__init__(self, *, c=..., **params)` で受け取り、`super().__init__(**params)` |

**手書きのリターンマッピング。** `user_defined_return_mapping` の結果は、自動微分経路と同じ条件で確かめられる。
Δλ < 0 や非有限の値は、`converged=True` と報告されていても非収束として扱われる。

`ReturnMappingResult` は全フィールドが必須になった。`converged`(0.1.0 の既定は `True`)、`n_iterations`、
`residual_history` を省略すると `TypeError`。閉形式解は `n_iterations=1, residual_history=[f_trial, 0.0],
converged=True` と書く。

### シミュレーション

| 0.1.0 | 0.2.0 |
|---|---|
| `driver.run(load, collect_state={"ep": FieldType.STRAIN})`、`result.fields["ep"].data` | `driver.run(load)`、`result.history("ep")` |
| `driver.iter_run(..., raise_on_nonconverged=...)` | 廃止。スイッチは integrator の `raise_on_nonconverged` だけ |
| 非収束のステップが結果の配列の最後に入る | 入らない。`result.converged` / `result.failed_step` で知らせる |
| `integrator.elastic_stiffness(...)` | `integrator.elastic_tangent(stress_n, state_n)` |
| `result._state_n` | `result.increment.state_n`(`result.stress_trial` はそのまま使える) |
| `StressDriver` に `(N,)` や `(N, 1)` の履歴(全成分に同じ値が入って走っていた) | `ValueError`。`(N, ntens)` で渡す |
| `FieldHistory(FieldType.STRAIN, "Strain", data)` | `FieldHistory(FieldType.STRAIN, data)`(ラベルは省略できる。付けるなら `name="..."`) |
| `FieldHistory.cyclic_strain(...).name == "Strain"` | `""`(付けるなら `name="..."`) |
| `step.i`(`iter_run` が返す `DriverStep`) | `step.index`(`CrosscheckStep.index` と同じ名前) |
| `SOLID_3D.name == "3D_SOLID"` | `"SOLID_3D"`(import する名前と同じ。エラーメッセージに出る) |

- `StressIntegrator` は `typing.Protocol` になった。自作の integrator は `dimension` / `ntens` /
  `raise_on_nonconverged` / `initial_state` / `increment` / `elastic_tangent` / `stress_update` を持つ。
- `nr_jacobian` の既定値は全層で `"exact"`。**`service.run_simulation` の既定は `"broyden"` から変わった**
  (速度を優先するなら明示する)。
- `result.history("strain")` が使える(`result.strain` と同じ。`"stress"` と同様)。そのため、状態量に `strain` という
  名前は付けられない(クラス定義時に `TypeError`)。

追加:

- `compare_models(models, load)`(`returnmap.simulation`)— 複数のモデルを同じ載荷履歴で走らせ、応答(各モデルの
  `DriverResult`)、計算コスト(塑性ステップあたりの NR 反復数、ステップあたりの時間)、`targets=` を渡せば
  フィットの良さを並べる。途中で解けなくなったモデルは例外にならず、表の 1 行になる。モデルの代わりに integrator を
  渡せば、解き方(自動微分と手書き、`"exact"` と `"broyden"`、Python と UMAT)を比べられる。
  ガイドは「モデルを比べる」。

### フィッティング

| 0.1.0 | 0.2.0 |
|---|---|
| `fit_params(model, driver_factory, exp_data, fit_config, fixed_params=...)` | `fit_params(model, targets, space, *, driver_factory=...)` |
| `exp_data={"strain": ..., "stress": ...}` | `[FitTarget.stress_strain(strain, stress)]` |
| `fit_config={...}` と `fixed_params={...}` | `ParameterSpace(free={...}, fixed={...})` |
| `build_objective(model, driver_factory, targets, space, failures)` | `build_objective(model, targets, space, *, driver_factory=..., failures=...)` |
| `Model(**{k: result.params[k] for k in Model.param_names})` | `result.model`(パラメータだけなら `result.model_params`) |
| `result.n_iter` | `result.n_evaluations`(中身は以前から目的関数の評価回数) |
| `Observation(field="Stress")`、`x_field="Strain"` | `field="stress"`、`x_field="strain"`(`result.history(...)` が受け取る名前と同じ) |

- `driver_factory` は省略できる。省略すると載荷履歴から決まる(ひずみ履歴 → `StrainDriver`、応力履歴 → `StressDriver`。
  `crosscheck` と同じ規則)。
- 各評価のモデルは `model.with_params(**params)` で作られる。次元と、パラメータ以外の設定が引き継がれる
  (0.1.0 では設定が既定値に戻っていた)。
- `FitResult.params` は探索空間のすべての名前を持つ(比で探索するときの補助変数も含む)。モデルのパラメータは
  `FitResult.model_params`、それを入れたモデルは `FitResult.model`。

修正:

- **`metric="pcm"` が、ノイズのある実測データで誤ったパラメータを良いと評価していた。** 2 本のカーブを弧長で対応づける
  ときに、ノイズで伸びた折れ線の長さをそのまま使っていたためで、点数の多い実測データほど大きくずれた(応力範囲の
  0.4 % のノイズがある 2000 点の繰返し試験で、降伏応力を真値の 1.8 倍にしたモデルのほうが真値より良い値になり、
  同定結果が上限に張り付いた)。実測カーブの弧長を、ノイズの大きさに合わせた物差しで測るようにした。ノイズの無い
  カーブの値は変わらない。
- **`fit_params` が、桁の大きいパラメータを動かさないまま収束と報告することがあった。** `"L-BFGS-B"` と
  `"Nelder-Mead"` は探索変数をそのままの値で扱っていたので、`C_k`(1e4 台)と `gamma`(1e2 台)のように桁の違う
  パラメータでは、大きいほうがほとんど動かなかった。探索変数を、それぞれの範囲(`ParameterSpace` の上下限)の幅で
  割って探索するようにした。結果・履歴・範囲の書き方は変わらない。同じ最適値に、これまでの 1/2〜1/3 の評価回数で
  着く(AF モデルの 3 パラメータの同定で 104〜184 回 → 48〜56 回)。自由変数には、ありうる範囲を表す有限の上下限を
  与えること。

### サービス

レジストリに登録するものと `run_simulation` が受け取るものは、モデルのクラスではなく**テンプレートのモデル**
(インスタンス)になった。クラスだけでは、次元を固定していないクラスの次元と、パラメータ以外の設定を選べなかった。

| 0.1.0 | 0.2.0 |
|---|---|
| `reg.register("j2", J2Isotropic1D)` | `reg.register("j2", J2Isotropic1D(E=..., nu=..., ...))` |
| `reg.get(name)` がクラスを返す | テンプレートのモデルを返す |
| `run_simulation(model_cls, params, load)` | `run_simulation(model, params, load)`(`model.with_params(**params)` で走る) |
| `ModelDescriptor.ntens` は登録したクラスの既定の次元のもの | 登録したモデルの次元のもの |
| 非公開パッケージの `MODELS: dict[str, type[MaterialModel]]` | `MODELS: dict[str, MaterialModel]` |

- `params` は従来どおり `param_names` の全部を過不足なく持つ(過不足は `ValueError`)。テンプレートが持つ
  パラメータの値は使われない。
- `default_registry()` のテンプレートは、各クラスの `param_meta` の `default` を持つ。

### 検証

検査はすべて関数で、報告オブジェクトを返す。報告は `.passed` と `.summary()` を持つので、どの検査も
`assert report.passed, report.summary()` と書ける。`JacobianChecker` と `TangentChecker` は無くなった。

| 0.1.0 | 0.2.0 |
|---|---|
| `JacobianChecker(model).compute(result, state_n, strain_inc=...)` | `integrator.jacobian(result)`(結果が自分の増分を持つ) |
| `JacobianChecker(model, rtol=...).compare(result_a, result_b, state_n, ...)` | `compare_jacobians(model, result_a, result_b, tol=...)` |
| テスト内の「メソッド ↔ ブロック」の対応表 | モデル上で `@hand_block(row, col)`、`check_hand_blocks(model, results)` |
| `TangentChecker(integrator).check(stress, state, strain_inc)`、`check_tangent(integrator, stress, state, strain_inc)` | `check_tangent(integrator, strain_inc, stress_n, state_n)`(`stress_update` と同じ引数順) |
| `TangentChecker(..., denom_offset=...)` | 廃止(下の「誤差の測り方」) |
| `result.ddsdde_ad` | `report.ddsdde`(手書きの接線や UMAT の接線も検査するので) |
| `CrosscheckStrainDriver(a, b).run(load)` / `CrosscheckStressDriver` | `crosscheck(a, b, load)`(driver は載荷履歴から決まる。それ以外は `driver_factory=`) |
| `cc.iter_run(load)` で最初の失敗を探す | `crosscheck(..., stop_on_failure=True)`、`report.first_failure` |
| `result.n_cases` / `result.cases` | `report.n_steps` / `report.steps` |
| `check_bindings(..., rtol=...)` が `{名前: (合否, 誤差)}` を返す | `check_bindings(..., tol=...)` が `BindingReport` を返す(`report.checks[名前].rel_err`) |
| `JacobianComparisonResult` / `TangentCheckResult` / `CrosscheckResult` | `JacobianComparisonReport` / `TangentReport` / `CrosscheckReport` |

**誤差の測り方。** 全検査で 1 つに揃えた: 配列(ブロック、接線、応力ベクトル)全体の最大差を、参照側の最大値で割る
— `max|候補 − 参照| / max|参照|`。合格は `誤差 <= tol`。0.1.0 では検査ごとに違い、分母に単位を持つ定数が入っていた
(`TangentChecker` は成分ごとに `|Δ| / (|fd| + 0.01)`、`check_bindings` は成分ごとに `|Δ| / (|f| + 1e-14)`)。
そのため同じ許容値でも、モデルを書いた単位によって合否が変わった。移行で変わりうる点:

- `check_tangent`: 0 に近い成分の誤差が、接線の最大成分に対する比になる。`denom_offset` で調整していた許容値は見直す。
- `check_bindings`: 厳密には 0 の成分に乗った丸め誤差では不合格にならない。
- `crosscheck` と `compare_jacobians` も、成分ごとではなく配列全体で測る。
- 参照側は、`check_tangent` では中心差分、`crosscheck` / `compare_jacobians` では 1 つ目の引数、`check_bindings` では Python 側。

追加:

- `check_solution(model, results)` — 手書きのリターンマッピングの解を、自動微分側の残差に代入して行ごとに検査する。
- `hand_jacobian(model, result)`(`returnmap.simulation`)— 宣言済みのブロックを手導出、残りを自動微分で埋めたヤコビアン。
- `crosscheck(..., lockstep=True)` — 各ステップで候補側に参照側の入力を渡して 1 ステップずつ比べる。
- `FortranIntegrator(parse_umat_failure=...)` — UMAT 自身の収束フラグを読む。
- `integrator.jacobian(result)` — 自動微分の残差ヤコビアン。

### import パス

公開の import 元は 7 つのパッケージで、どの名前も 1 つのパッケージにだけ属する。
サブモジュールのパス(`returnmap.core.state` など)は動くが、文書化されたインターフェースではない。

| 0.1.0 | 0.2.0 |
|---|---|
| `from manforge.core.material import MaterialModel, ParamMeta` | `from returnmap.core import MaterialModel, ParamMeta` |
| `from manforge.core.state import Implicit, Explicit, NTENS, SCALAR` | `from returnmap.core import ...` |
| `from manforge.core.dimension import SOLID_3D, ...` | `from returnmap.core import ...` |
| `from manforge.simulation.driver import StrainDriver` ほか | `from returnmap.simulation import ...` |
| `from manforge.verification import FortranModule, JacobianBlocks` | `from returnmap.simulation import FortranModule, JacobianBlocks` |
| `from manforge.verification import verified_against_fortran` | `from returnmap.core import verified_against_fortran` |
| `from manforge.service import ParamMeta` | `from returnmap.core import ParamMeta` |
| `from manforge.utils.smooth import smooth_sqrt` ほか | `from returnmap.utils import ...` |

削除: `manforge.autodiff`、`manforge.utils.tensor`、`manforge.utils.voigt`、`StressDimension.mandel_factors_jnp` /
`identity_jnp`、`Comparator` / `CaseResult` / `ComparisonResult` / `CrosscheckCaseResult`。

### ドキュメント

- ガイド(日本語)を `docs/` に、API リファレンス(英語)を docstring から生成する形にした。
  `make docs` で HTML を作る(`uv sync --extra docs` が必要)。
- README は概要・インストール・クイックスタートと、`docs/` への案内だけを持つ。

## 0.1.0

最初のタグ。
