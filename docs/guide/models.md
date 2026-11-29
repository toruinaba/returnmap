# 組み込みモデルと次元選択

`returnmap.models` の組み込みモデルと、次元の選び方を示す。モデルを選んで計算する手順は [応答を計算する](simulation.md) の 2 節にある。

## 1. モデルの一覧

各ファミリは、次元を固定しない親クラス (物理) と、次元を固定したクラスを持つ。

| ファミリ | クラス (`*` は `3D` / `PS` / `1D`) | 内容 | 解法 | 定式化 |
|---|---|---|---|---|
| J2 等方硬化 | `J2Isotropic*` | 線形の等方硬化 | `3D` と `1D` は閉形式の解を持つ。`3D` は UMAT を持つ | [式](models/j2_isotropic.md) |
| J2 + Lemaitre 損傷 | `J2IsotropicDamage*` | 延性損傷 (弱連成) | 自動微分 | [式](models/j2_damage.md) |
| 同上 + crack closure | `J2IsotropicDamageCrackClosure*` | 損傷を進める力 `Y` を、主値で引張と圧縮に分ける | 自動微分 | 同上 |
| 同上 + 準片側 | `J2IsotropicDamageUnilateral*` | 応力も分ける。圧縮で剛性が回復する | 自動微分 | 同上 |
| Armstrong-Frederick | `AFKinematic*` | 移動硬化 | 自動微分 | [式](models/af_kinematic.md) |
| Chaboche (背応力 1 つ) | `ChabocheKinematic*` | 移動硬化と、飽和する等方硬化 | 自動微分 | [式](models/chaboche_single.md) |
| Chaboche (背応力 3 つ) | `ChabocheKinematicMulti*` | 背応力と等方硬化を、3 項ずつ重ねる | 自動微分 | [式](models/chaboche_multi.md) |
| Ohno-Wang 型 | `OWKinematic*` | 移動硬化 (implicit の発展則) | `3D` は手書きの解法 (スカラー 1 個の反復) と UMAT を持つ。ほかは自動微分 | [式](models/ow_kinematic.md) |
| Yoshida-Uemori | `YUKinematic*` | 二曲面と停留曲面 | `3D` と `PS` は手書きの解法、手導出のヤコビアン、UMAT を持つ | [式](models/yu_kinematic.md) |

定式化のページは、式、状態変数、パラメータ、飽和値などの性質、検証の範囲を、ファミリごとに示す。本文は、各ファミリのディレクトリにある `README.md` である。

```{toctree}
:hidden:

models/j2_isotropic
models/j2_damage
models/af_kinematic
models/chaboche_single
models/chaboche_multi
models/ow_kinematic
models/yu_kinematic
```

### ファミリが共有する部品

塑性の式に依らない部分は、ファミリの外に置いたクラスにまとめてあり、それを連成させるモデルが継承する。損傷の連成では、損傷則 (損傷の進み方と上限) と、有効応力 (損傷の応力への効き方) の 2 つである。

| クラス | 内容 | 継承しているモデル |
|---|---|---|
| `CriticalDamage` | 損傷則の基底: 限界損傷 `D_c` の宣言と、打ち切り `hold(D_n, dD)` | (損傷則を通して継承する) |
| `LemaitreDamage` | Lemaitre の損傷則 (`CriticalDamage` の派生): 発展則、しきい値 `p_D` と、4 つのパラメータ (`S`、`s`、`p_D`、`D_c`) の宣言 | `J2IsotropicDamage*`、`J2IsotropicDamageCrackClosure*`、`J2IsotropicDamageUnilateral*` |
| `EffectiveStress` | 有効応力と公称応力の対応 $\boldsymbol\sigma = (1 - D)\,\tilde{\boldsymbol\sigma}$ と、エネルギー解放率 $Y$。配列の式で、残差の行を持たない | `J2IsotropicDamage*`、`J2IsotropicDamageCrackClosure*` |

次は、`J2IsotropicDamage` の残差である。応力の行は、有効応力の空間のリターンを `EffectiveStress` の式で書いたもので、損傷の行は、`damage_update` が返す値との差である。

```{literalinclude} ../../src/returnmap/models/j2_damage/damage.py
:language: python
:pyobject: J2IsotropicDamage.state_residual
:dedent: 4
```

#### 損傷則

| 項目 | 規定 |
|---|---|
| 継承 | `class Model(LemaitreDamage, MaterialModel)` |
| パラメータ | `LemaitreDamage.damage_param_names` を `param_names` の末尾に、`LemaitreDamage.damage_param_meta` を `param_meta` に加える。名前、意味、目安の値、範囲は、損傷を連成させるどのモデルでも同じになる |
| 状態 `D` | モデルが宣言する (`Implicit` か `Explicit` かは、モデルの式による) |
| `damage_update(D_n, Y, p_new, p_n)` | ステップ終了時の損傷 $\min(D_n + (Y/S)^s\,\Delta p_D,\ D_c)$ を返す。`hold(D_n, damage_increment(Y, p_new, p_n))` である |
| `damage_increment(Y, p_new, p_n)` | 打ち切る前の増分 $(Y/S)^s\,\Delta p_D$ を返す |
| モデルが与える量 | エネルギー解放率 `Y` と、相当塑性ひずみ `p`。どの応力から `Y` を求めるか、どの状態が `p` であるかは、塑性の式による |
| 限界損傷 | `D` は `D_c` で止まり、計算は続く。[J2 + Lemaitre 損傷](models/j2_damage.md) の「共通の考え方」を参照 |

Lemaitre 以外の損傷則は、`CriticalDamage` の派生クラスとして書く。

| 項目 | 規定 |
|---|---|
| 継承 | `class Law(CriticalDamage)` |
| パラメータ | `damage_param_names` と `damage_param_meta` を、損傷則のパラメータを前に、`CriticalDamage` のもの (`D_c`) を後ろに置いて定義し直す |
| `hold(D_n, dD)` | $\min(D_n + \Delta D,\ D_c)$ を返す。損傷則は、自分の増分 $\Delta D \ge 0$ を渡す |
| 打ち切り | $\min$ は滑らかにしていない。$D_c$ より下の結果は $D_c$ の値に依らず、$D_c$ に達した後の微分は 0 である |

#### 有効応力

| メソッド | 式 | 内容 |
|---|---|---|
| `undamaged_stiffness()` | $\mathbf{C}_0$ | 健全な材料の弾性剛性 (`E`、`nu` の等方剛性) |
| `effective_stress(stress, D)` | $\tilde{\boldsymbol\sigma} = \boldsymbol\sigma / (1 - D)$ | 公称応力から有効応力 |
| `nominal_stress(stress_eff, D)` | $\boldsymbol\sigma = (1 - D)\,\tilde{\boldsymbol\sigma}$ | 有効応力から公称応力 |
| `damaged_stiffness(D)` | $(1 - D)\,\mathbf{C}_0$ | 損傷した材料の弾性剛性 |
| `nominal_tangent(tangent_eff, stress_eff, D, dD_dstrain)` | $(1 - D)\,\dfrac{\mathrm{d}\tilde{\boldsymbol\sigma}}{\mathrm{d}\Delta\boldsymbol\varepsilon} - \tilde{\boldsymbol\sigma} \otimes \dfrac{\mathrm{d}D}{\mathrm{d}\Delta\boldsymbol\varepsilon}$ | 有効応力の整合接線から、公称応力の整合接線 |
| `energy_release_rate(stress_eff)` | $Y = \tfrac{1}{2}\,\tilde{\boldsymbol\sigma}:\mathbf{C}_0^{-1}:\tilde{\boldsymbol\sigma}$ | エネルギー解放率 |

| 項目 | 規定 |
|---|---|
| 継承 | `class Model(LemaitreDamage, EffectiveStress, MaterialModel)` |
| 持たないもの | 降伏関数、流れ則、状態の宣言、残差の行、`elastic_stiffness`。モデルが書く |
| 適用の範囲 | 損傷がスカラーで、引張と圧縮に同じに効くモデル。`J2IsotropicDamageUnilateral*` は、対応が陰な形なので使わない |
| 健全な剛性 | `E` と `nu` の等方剛性で、ステップの中で一定。別の剛性を持つモデルは、`undamaged_stiffness` と `energy_release_rate` を上書きする |

塑性が $D$ を見ないモデル (弱連成) では、損傷のあるモデルの 1 ステップは、損傷の無いモデルの有効応力の空間での 1 ステップに、次の 3 つの式を加えたものになる。有効応力の空間で書いた手書きの解法と接線は、この形で使う。

| 量 | 式 | メソッド |
|---|---|---|
| 試行応力 | $\tilde{\boldsymbol\sigma}^\mathrm{tr} = \boldsymbol\sigma^\mathrm{tr} / (1 - D_n)$ | `effective_stress` |
| 応力 | $\boldsymbol\sigma_{n+1} = (1 - D_{n+1})\,\tilde{\boldsymbol\sigma}_{n+1}$ | `nominal_stress` |
| 整合接線 | $\dfrac{\mathrm{d}\boldsymbol\sigma}{\mathrm{d}\Delta\boldsymbol\varepsilon} = (1 - D_{n+1})\,\dfrac{\mathrm{d}\tilde{\boldsymbol\sigma}}{\mathrm{d}\Delta\boldsymbol\varepsilon} - \tilde{\boldsymbol\sigma}_{n+1} \otimes \dfrac{\mathrm{d}D_{n+1}}{\mathrm{d}\Delta\boldsymbol\varepsilon}$ | `nominal_tangent` |

## 2. 次元

| クラス名の末尾 | 次元 | 成分数 | 想定する要素 |
|---|---|---|---|
| `3D` | `SOLID_3D` | 6 | C3D8 などの 3D ソリッド |
| (専用のクラスは無い) | `PLANE_STRAIN` | 4 | CPE4、CAX4 |
| `PS` | `PLANE_STRESS` | 3 | CPS4、シェル |
| `1D` | `UNIAXIAL_1D` | 1 | 1D のトラス、単軸試験のフィッティング |

| 項目 | 規定 |
|---|---|
| 次元を固定したクラス (`*3D`、`*PS`、`*1D`) | 別の `dimension=` を渡すと `TypeError` になる。閉形式の解のように、その次元でのみ成り立つ代数を持つためである |
| 親クラス (`J2Isotropic` など) | 構築時の `dimension=` で次元を選ぶ。省略時は 3D である |
| 平面ひずみ | 専用のクラスが無いため、親クラスに `dimension=PLANE_STRAIN` を渡す。例: `J2Isotropic(dimension=PLANE_STRAIN, E=..., nu=..., sigma_y0=..., H=...)` |
| 成分の順序とせん断の扱い | [構成と規約](../concepts.md) の 4 節 |

## 3. パラメータ

| 項目 | 規定 |
|---|---|
| 構築 | 全パラメータをキーワードで渡す。引数は `param_names` と同じである |
| 既定値 | 無い。UMAT の `PROPS` に既定値が無いことと同じ規則である。機能を無効にする値 (`p_D=0.0` など) も明示する |
| 名前の不足、誤り | その名前を示す `TypeError` になる |
| 意味、単位、目安の値、範囲 | 各クラスの `param_meta` と、定式化のページにある |
| 目安の値での構築 | `Model.at_defaults()` |

## 関連ページ

- モデルを選んで計算する手順: [応答を計算する](simulation.md)
- 自分のモデルを書く手順: [モデルを書く](model-python.md)
