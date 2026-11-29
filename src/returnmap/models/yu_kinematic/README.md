# Yoshida-Uemori モデル

降伏曲面と限界曲面の 2 つの曲面を持つ移動硬化モデルである。大ひずみの繰返し塑性で現れる 3 つの現象を表す: 反転直後の早い再降伏 (Bauschinger 効果)、反転後に加工硬化が一時的に止まる現象 (加工硬化の停留)、塑性ひずみによる除荷剛性の低下。板材成形のスプリングバック解析で使われる。

| クラス | 次元 | リターンマッピング | UMAT |
|---|---|---|---|
| `YUKinematic` | 構築時に `dimension=` で選ぶ | 自動微分 | — |
| `YUKinematic3D` | 3D ソリッド | 手書きの NR と手導出ヤコビアン | `fortran/yu_kinematic_3d.f90` |
| `YUKinematicPS` | 平面応力 | 手書きの NR と手導出ヤコビアン | `fortran/yu_kinematic_ps.f90` |
| `YUKinematic1D` | 単軸応力 | 自動微分 | — |

## 式

### 2 つの曲面

降伏曲面は半径 $Y$ で大きさを変えず、限界曲面の内側を移動する。限界曲面は中心 $\boldsymbol\beta$、半径 $B + R$ を持ち、移動しながら膨らむ。降伏曲面の中心 (背応力) を $\boldsymbol\alpha$ として、限界曲面の中心から測った相対的な背応力 $\boldsymbol\theta = \boldsymbol\alpha - \boldsymbol\beta$ を状態変数にする。

$$
f = \sqrt{\tfrac{3}{2}\,\boldsymbol\xi:\boldsymbol\xi} - Y,
\qquad
\boldsymbol\xi = \boldsymbol{s} - \boldsymbol\theta - \boldsymbol\beta
$$

流れ則は関連流れで、$\mathrm{d}p = \mathrm{d}\lambda$ である。

### 降伏曲面の移動

$\boldsymbol\theta$ は、2 つの曲面の半径の差 $a = B + R - Y$ まで進める。$\bar\theta = \sqrt{\tfrac{3}{2}\,\boldsymbol\theta:\boldsymbol\theta}$ として、

$$
\mathrm{d}\boldsymbol\theta = C\left[\frac{a}{Y}\,\boldsymbol\xi - \sqrt{\frac{a}{\bar\theta}}\;\boldsymbol\theta\right]\mathrm{d}p
$$

$\bar\theta = a$ で降伏曲面が限界曲面に接し、それ以上は近づかない。係数 $C$ は、$\bar\theta$ の履歴上の最大値 $\theta_\mathrm{max}$ が $B - Y$ に達するまで $C_1$、達した後は $C_2$ である。初期降伏の直後だけ硬化を速くするための切り替えである。

### 限界曲面の移動と膨張

$$
\mathrm{d}\boldsymbol\beta = k\left[\frac{b}{Y}\,\boldsymbol\xi - \boldsymbol\beta\right]\mathrm{d}p,
\qquad
\mathrm{d}R = k\,(R_\mathrm{sat} - R)\,\mathrm{d}p
$$

中心 $\boldsymbol\beta$ の大きさは $b$ に、半径の増分 $R$ は $R_\mathrm{sat}$ に飽和する。$R$ が増えるのは、次の停留曲面の条件が成り立つ間だけである。

### 加工硬化の停留

応力空間に、中心 $\boldsymbol{q}$、半径 $r$ の停留曲面を置く。

$$
g = \sqrt{\tfrac{3}{2}\,(\boldsymbol\beta - \boldsymbol{q}):(\boldsymbol\beta - \boldsymbol{q})} - r
$$

- 限界曲面の中心 $\boldsymbol\beta$ が停留曲面の内側にある間 ($g < 0$) は、$R$ が増えない。反転の直後はこの状態になり、限界曲面が膨らまないので硬化が止まって見える。
- $\boldsymbol\beta$ が停留曲面の上にあって外へ向かうときは、$R$ が増え、停留曲面も $\boldsymbol\beta$ に押されて移動し膨らむ。

$$
\mathrm{d}\boldsymbol{q} = \mu\,(\boldsymbol\beta - \boldsymbol{q}),
\qquad
\mathrm{d}r = h\,\frac{3\,(\boldsymbol\beta - \boldsymbol{q}):\mathrm{d}\boldsymbol\beta}{2r}
$$

$\mu$ は、$\boldsymbol\beta$ が曲面の上にとどまる条件から決まる。$h$ ($0$〜$1$) は、押された分のうち膨張に回る割合で、大きいほど停留が短い。

### 除荷剛性の低下

ヤング率は相当塑性ひずみとともに下がる。

$$
E(p) = E_0 - (E_0 - E_a)\left(1 - e^{-\xi p}\right)
$$

試行応力はステップ開始時の $p$ での剛性で作り、塑性補正の項はステップ終了時の $p$ での剛性を使う。$\xi = 0$ にすると一定になる。

## 離散化

1 ステップは後退 Euler で積分する。

- **未知数**: $[\boldsymbol\sigma, \Delta\lambda, \boldsymbol\theta, \boldsymbol\beta]$。$\boldsymbol\theta$ と $\boldsymbol\beta$ の発展則は残差として書く。
- **$R$、$\boldsymbol{q}$、$r$、$p$、$\theta_\mathrm{max}$**: 閉じた形で更新する (Explicit)。$R$ は $R_{n+1} = (R_n + k R_\mathrm{sat}\Delta\lambda)/(1 + k\,\Delta\lambda)$ である。
- **停留曲面**: 後退 Euler の式から $r_{n+1} = \tfrac{1}{2}\left(r_n + \sqrt{r_n^2 + 6hF/(1 + \mu)}\right)$、$\boldsymbol{q}_{n+1} = \boldsymbol{q}_n + \mu\,(\boldsymbol\beta_{n+1} - \boldsymbol{q}_n)/(1 + \mu)$ となる ($F = (\boldsymbol\beta_{n+1} - \boldsymbol{q}_n):\Delta\boldsymbol\beta$)。$\mu$ は、$\boldsymbol\beta_{n+1}$ が更新後の曲面の上にある条件を内側の Newton 反復で解いて求める。
- **切り替えの平滑化**: 停留の判定と $C_1 \to C_2$ の切り替えは、滑らかにした Heaviside 関数 $H(x) = \tfrac{1}{2}(1 + \tanh(250\,x))$ で行う。
  - $C$ の切り替えの引数は $\theta_\mathrm{max} - (B - Y)$ で、ステップ開始時の $\theta_\mathrm{max}$ を使う。引数は応力の単位を持ち、遷移の幅は ±0.01 MPa 程度である。
  - 停留の判定の引数は $g/\ell$ である。$g = \sqrt{\tfrac{3}{2}\,(\boldsymbol\beta_{n+1} - \boldsymbol{q}_n):(\boldsymbol\beta_{n+1} - \boldsymbol{q}_n)} - r_n$ は、ステップ開始時の曲面から測った $\boldsymbol\beta_{n+1}$ の位置である。$\ell = k\,\lvert\Delta\lambda\rvert\sqrt{\tfrac{3}{2}\,\boldsymbol{d}:\boldsymbol{d}}$ ($\boldsymbol{d} = \tfrac{b}{Y}\,\boldsymbol\xi_{n+1} - \boldsymbol\beta_{n+1}$) は、そのステップで $\boldsymbol\beta$ が進む長さで、発展則から計算する (解では $\boldsymbol\beta_{n+1} - \boldsymbol\beta_n$ の大きさに等しい)。引数は無次元で、遷移の幅は、進む長さの ±1 % 程度である。実装は、$\lvert\Delta\lambda\rvert$ を $\sqrt{\Delta\lambda^2 + 10^{-18}}$、引数を $g/(\ell + 10^{-12}) + 10^{-10}$ とする。

## 性質

- **飽和応力**: 単調載荷の単軸応力は $B + R_\mathrm{sat} + b$ に漸近する (目安の値では 435 + 255 + 66 = 756 MPa)。
- **除荷の傾き**: 除荷直後の単軸の傾きは $E(p)$ である。

どちらも 1D のモデルで確かめた (60 % までの単調載荷、5 % からの除荷)。

## 状態変数

| 名前 | 種別 | 意味 |
|---|---|---|
| `stress` | Implicit | Cauchy 応力 |
| `theta` | Implicit | 降伏曲面の相対背応力 $\boldsymbol\theta$ (偏差) |
| `beta` | Implicit | 限界曲面の中心 $\boldsymbol\beta$ (偏差) |
| `R` | Explicit | 限界曲面の半径の増分 |
| `q` | Explicit | 停留曲面の中心 |
| `r` | Explicit | 停留曲面の半径 |
| `eps_eq` | Explicit | 相当塑性ひずみ $p$ |
| `theta_max` | Explicit | $\bar\theta$ の履歴上の最大値 |

## パラメータ

| 名前 | 意味 | 単位 | 目安の値 |
|---|---|---|---|
| `E` | ヤング率 (初期) $E_0$ | MPa | 206000 |
| `nu` | ポアソン比 | — | 0.3 |
| `Y` | 降伏応力 (降伏曲面の半径) | MPa | 360 |
| `B` | 限界曲面の初期の大きさ ($B > Y$) | MPa | 435 |
| `C_1` | 降伏曲面の移動硬化の速さ ($\theta_\mathrm{max}$ が $B - Y$ に達するまで) | — | 2000 |
| `C_2` | 同上 (達した後) | — | 200 |
| `Rsat` | 限界曲面の等方硬化の飽和値 | MPa | 255 |
| `k` | 限界曲面の硬化の速さ (等方・移動の両方) | — | 26 |
| `b` | 限界曲面の背応力の飽和値 | MPa | 66 |
| `h` | 停留曲面の膨張の割合 ($0$〜$1$) | — | 0.4 |
| `Ea` | 大きな塑性ひずみでのヤング率 $E_a$ | MPa | 159000 |
| `xi` | ヤング率の低下の速さ ($0$ で一定) | — | 61 |

## 次元ごとの違い

- **3D**: 流れ方向を手導出の式 $\tfrac{3}{2}\,\boldsymbol\xi/\bar\xi$ で与える (手導出ヤコビアンと同じ式にするため)。
- **平面応力**: 応力系の量を面内 3 成分で持ち、偏差との縮約は平面応力の計量 $\mathbf{P}$ で行う (`PLANE_STRESS_P`)。降伏関数は 2 次形式 $f = \tfrac{1}{2}\,\boldsymbol\xi^\mathsf{T}\mathbf{P}\,\boldsymbol\xi - \tfrac{1}{3}Y^2$ で書く。このときの $\Delta\lambda$ は上の式の $\Delta\lambda$ の $1/(\tfrac{2}{3}Y)$ 倍になるので、発展則の係数にその分が入っている。解いている式は同じである。
- **単軸**: $\boldsymbol\theta$、$\boldsymbol\beta$ は偏差の 11 成分を持つ。応力の単位で見た値はその $\tfrac{3}{2}$ 倍である。

## 手導出の近似

3D と平面応力の手導出ヤコビアンと手書きの接線は、停留の判定のゲートを定数として微分している。ゲートは $\boldsymbol\sigma$、$\boldsymbol\theta$、$\boldsymbol\beta$、$\Delta\lambda$ の関数なので、落とす微分は、$R$ を通して $\boldsymbol\theta$ の行の全部のブロックに現れる。ゲートが 0 か 1 のステップでは厳密で、切り替わるステップ ($R$ が動き始める、または止まるステップ。$\boldsymbol\beta$ が、進んだ長さの数 % 以内で停留曲面をまたぐステップ) でだけ自動微分と合わない。応力と状態量は、そのステップでも一致する。

この近似はモデルに宣言してある (`approx_when="stagnation_gate_in_transition"`)。共通の検査は、宣言されたステップを数えたうえで、ほかのステップを厳密に照合する。

## 制約

- **$\mu$ の反復**: 粗い増分では、NR の途中の値で $\mu$ の内側の反復 (10 回まで) が収束しないことがある。そのときモデルは `StepFailure` を送出し、そのステップは非収束として扱われる。自動微分の解法は、解き直しでこの増分の多くを解く。手書きの解法 (3D、平面応力の既定の経路) は解き直さない。UMAT は、同じ条件で非収束を返す。
- **$C$ の切り替えの幅は応力の単位に依る**: 遷移の幅 (±0.01) は MPa を前提にした値である。停留の判定の幅は、単位に依らない。
- **$b = 0$**: $\boldsymbol\beta$ が動かないので、$g$ も $\ell$ も 0 で、停留の判定に使う量が無い。ゲートの値は丸め誤差で決まる (3D の単軸応力、軸ひずみ 0 → 0.05 を 50 ステップで、$R$ は最初の 3 つの塑性ステップで 12.444 MPa まで増え、その後は増えない)。$b$ を 0 に近づけたときの値 ($b$ = 1、1e-3、1e-6、1e-9 で 179.146、179.154、179.154、179.154 MPa) とは連続しない。
- **パラメータどうしの関係**: $B > Y$ (限界曲面が降伏曲面の外側にある)、$C_1 > C_2$、$E > E_a$ を想定している。`param_meta` の範囲はパラメータごとに与えてあり、この関係を除いていない。

## 検証

- 3D と平面応力は、手書きの解・手導出のブロック (平面応力の 16 個)・手書きの接線を自動微分と照合している。
- UMAT は 2 つとも、標準の載荷履歴 (多軸と、2 % の反転繰返しを含む) の全ステップで Python と一致する (応力・状態・接線とも 1e-15 程度)。
- 検査には、標準の履歴に加えて 2 % の反転繰返しを使う。標準の履歴は降伏ひずみの 5 倍までで、$C_1 \to C_2$ の切り替えと停留が現れないためである。
- 停留の判定が増分の大きさに依らないことを、`tests/test_gate.py` が確かめる (第 1 成分のひずみを 0 → 0.02 まで 20 ステップで与えた後、$10^{-8}$ の増分を 5 つ与え、$R$ の増分が、ゲートを 1 とした式の値に等しい。3 つのクラス)。3D の単軸応力で、軸ひずみ 0 → 0.1 を 100、1000、10000、100000 ステップに分けたときの最終の応力は、721.588、722.340、722.415、722.423 MPa である。

### 範囲の検査

パラメータを 1 つずつ `param_meta` の範囲の端に置いた検査と、乱数の載荷履歴での検査 (`returnmap check --family returnmap.models.yu_kinematic --require-built --range`) の結果は、次のとおりである。表に無い組は合格する。不合格の組は直しておらず、Issue に記録してある。停留の判定を、進む長さに対する比にした後の結果で、UMAT をビルドした環境 (Docker のイメージ `returnmap-fortran`: Linux aarch64、Python 3.12) で取った。手書きの経路の収束が丸め誤差で決まる組は、環境によって結果が異なる (表の `B=5000`)。

| 組 | クラス | 結果 | Issue |
|---|---|---|---|
| `Y=5000`、`B=1` | 3D、平面応力、1D | 不合格。$B > Y$ を外れる | [#160](https://github.com/toruinaba/returnmap/issues/160) |
| `C_2=100000` | 3D、平面応力、1D | 不合格。$C_1 > C_2$ を外れる | [#160](https://github.com/toruinaba/returnmap/issues/160) |
| `E=1000` | 3D、平面応力、1D | 不合格。$E > E_a$ を外れ、降伏ひずみが 36 % になる。3D と平面応力は収束せず、1D は 2 % の反転繰返しが降伏に達しない | [#160](https://github.com/toruinaba/returnmap/issues/160) |
| `C_1=100000` | 3D、平面応力 | 不合格。手書きの経路が、最初の塑性ステップで収束しない (NR が $\Delta\lambda < 0$ の根に収束し、Python の積分器と UMAT がそれを非収束とする)。自動微分の経路は収束する | [#160](https://github.com/toruinaba/returnmap/issues/160) |
| `nu=0.49`、`Y=1` | 3D | 不合格。手書きの経路が、多軸または 2 % の反転繰返しの途中で収束しない。自動微分の経路は収束する | [#160](https://github.com/toruinaba/returnmap/issues/160) |
| `C_1=0` | 平面応力 | 不合格 (`UMAT` の行)。$\boldsymbol\theta$ が 0 のまま動かない。`theta_max` は、Python では滑らかにした max の丸めで 4e-12 程度まで増え、UMAT では増えないので、相対の差が 8.7e-3 になる。応力と接線は一致する (3.8e-16、2.0e-15) | [#160](https://github.com/toruinaba/returnmap/issues/160) |
| `h=0` | 3D、平面応力、1D | 不合格。標準の載荷履歴の最初の数ステップで収束しない ($\mu$ の内側の反復が収束せず、モデルが `StepFailure` を送出する。手書きの経路も自動微分の経路も同じである)。`h=0.01` では合格する | [#160](https://github.com/toruinaba/returnmap/issues/160) |
| `B=5000` | 平面応力 | 環境によって不合格 (macOS で不合格、表の Linux の環境では合格)。2 % の反転繰返しの 1 ステップで、手書きの NR の残差が 1.09e-10 で下げ止まり、判定値 (絶対値の $10^{-10}$) に届かずに 50 回で打ち切る (応力は 4129 MPa)。自動微分の経路は 7 回で収束し、応力は一致する。残差が止まる理由は分かっていない | [#168](https://github.com/toruinaba/returnmap/issues/168) |
| `Rsat=0` | 3D | 不合格。手書きの経路と自動微分の経路の状態量の差が 1.1e-6 になる (許容値は 1e-6)。原因は調べていない | [#160](https://github.com/toruinaba/returnmap/issues/160) |
| `Rsat=5000` | 1D | 不合格。標準の単軸の履歴の 20 ステップ目で収束しない。原因は調べていない | [#160](https://github.com/toruinaba/returnmap/issues/160) |
| `k=0` | 1D | 不合格。接線と中心差分の差が 3.4e-4 になる (許容値は 1e-5)。接線は正しく、差分を取る応力が NR の許容値までしか解かれていないためである (許容値を 1e-13 にすると、差は 1.8e-6 になる) | [#157](https://github.com/toruinaba/returnmap/issues/157) |
| 乱数の載荷履歴 `random large` | 1D | 不合格。接線と中心差分の差が 1.2e-5 になる。原因は上の行と同じである | [#157](https://github.com/toruinaba/returnmap/issues/157) |
| 乱数の載荷履歴 `random large` | 3D | 不合格 (`UMAT`、`UMAT entry` の行)。24 増分のうち、手書きの経路が解くのは 10 である。解けなかった 14 増分のうち 1 つで、UMAT が収束を報告する。解けた増分では、UMAT は Python と 1.3e-14 で一致する。原因は調べていない | — |

## 文献

F. Yoshida, T. Uemori (2002), *A model of large-strain cyclic plasticity describing the Bauschinger effect and workhardening stagnation*, International Journal of Plasticity.
